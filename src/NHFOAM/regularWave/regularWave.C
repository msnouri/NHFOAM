/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | NHFOAM: non-hydrostatic free-surface wave solver
   \\    /   O peration     |
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of NHFOAM, built on OpenFOAM.

    NHFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

\*---------------------------------------------------------------------------*/

#include "regularWave.H"
#include "mathematicalConstants.H"
#include "Random.H"
#include "FixedList.H"
#include "unitConversion.H"
#include "error.H"
#include "TableBase.H"

using namespace Foam::constant::mathematical;

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::regularWave::regularWave
(
    const dictionary& dict,
    const scalar g,
    const scalar swl
)
:
    H_(0),
    T_(0),
    h_(dict.get<scalar>("depth")),
    rampTime_(dict.getOrDefault<scalar>("rampTime", 0)),
    swl_(swl),
    g_(g),
    direction_(dict.getOrDefault<vector>("direction", vector(1, 0, 0))),
    origin_(dict.getOrDefault<point>("origin", point::zero)),
    omega_(0),
    k_(0),
    current_(dict.getOrDefault<vector>("current", Zero)),
    currentRampTime_(0),
    currentZ0_(dict.getOrDefault<scalar>("currentRoughness", 0)),
    uReturn_(Zero),
    secondOrder_(false),
    oneDirection_(true),
    boundTime_(-GREAT),
    streamFunction_(false),
    uMean_(0),
    phase_(dict.getOrDefault<scalar>("phase", 0)),
    timeSeries_(false),
    paddle_(false),
    series_(nullptr),
    profileK_(0),
    profileC_(0),
    recordLevel_(1),
    linearRelation_(false),
    celerity_(0),
    timeShift_(0),
    scale_(1),
    dtDiff_(1e-3),
    verticalVelocity_(true)
{
    direction_.z() = 0;

    if (mag(direction_) < SMALL)
    {
        FatalIOErrorInFunction(dict)
            << "Wave direction must have a horizontal component"
            << exit(FatalIOError);
    }

    direction_ /= mag(direction_);

    current_.z() = 0;
    currentRampTime_ = dict.getOrDefault<scalar>("currentRampTime", rampTime_);

    const word theory(dict.getOrDefault<word>("theory", "linear"));

    // Periodic domain: transverse wave numbers must fit the width
    const scalar periodicWidth
    (
        dict.getOrDefault<scalar>("periodicWidth", 0)
    );
    vector periodicAxis
    (
        dict.getOrDefault<vector>("periodicAxis", vector(0, 1, 0))
    );
    periodicAxis.z() = 0;
    periodicAxis /= max(mag(periodicAxis), SMALL);
    const vector normalAxis(periodicAxis.y(), -periodicAxis.x(), 0);

    DynamicList<scalar> amp, omegas, ks, phases, sigmas;
    DynamicList<vector> dirs;

    // Linear component at an angle [rad] from the main direction
    auto addComponent = [&]
    (
        const scalar a,
        const scalar omega,
        const scalar angle,
        const scalar phase
    )
    {
        scalar k = waveNumber(omega, h_, g_);

        const scalar ca = Foam::cos(angle), sa = Foam::sin(angle);
        vector d
        (
            ca*direction_.x() - sa*direction_.y(),
            sa*direction_.x() + ca*direction_.y(),
            0
        );

        if (periodicWidth > 0)
        {
            const scalar dp = d & periodicAxis;
            const scalar dn = d & normalAxis;
            const scalar dk = twoPi/(k*periodicWidth);
            const scalar s =
                max(min(dk*std::round(dp/dk), 1 - SMALL), -1 + SMALL);

            d = s*periodicAxis
              + (dn < 0 ? -1 : 1)*Foam::sqrt(1 - sqr(s))*normalAxis;
        }

        // Doppler shift on the current
        const scalar Ud = current_ & d;
        if (mag(Ud) > 0)
        {
            const scalar kU = waveNumber(omega, h_, g_, Ud);
            if (kU > 0)
            {
                k = kU;
            }
            else if (a > 0)
            {
                FatalIOErrorInFunction(dict)
                    << "The component of period " << twoPi/omega
                    << " s is blocked by the current " << current_
                    << exit(FatalIOError);
            }
        }
        sigmas.append(omega - k*Ud);

        amp.append(a);
        omegas.append(omega);
        ks.append(k);
        phases.append(phase);
        dirs.append(d);
    };

    if (theory == "linear" || theory == "streamFunction")
    {
        H_ = dict.get<scalar>("waveHeight");
        T_ = dict.get<scalar>("wavePeriod");
        omega_ = twoPi/T_;
        k_ = waveNumber(omega_, h_, g_);
    }

    if (theory == "linear")
    {
        addComponent(0.5*H_, omega_, 0, phase_);
        k_ = ks[0];

        if (periodicWidth > 0)
        {
            Info<< "    linear wave direction for the periodic width "
                << periodicWidth << ": " << dirs[0] << endl;
        }
    }
    else if (theory == "irregular")
    {
        if (dict.found("components"))
        {
            const List<FixedList<scalar, 4>> comps
            (
                dict.get<List<FixedList<scalar, 4>>>("components")
            );

            forAll(comps, i)
            {
                addComponent
                (
                    comps[i][0],
                    twoPi/comps[i][1],
                    degToRad(comps[i][2]),
                    comps[i][3]
                );
            }
        }
        else
        {
            const scalar Hs = dict.get<scalar>("Hs");
            const scalar Tp = dict.get<scalar>("Tp");
            const scalar gamma = dict.getOrDefault<scalar>("gamma", 3.3);
            const label nF = dict.getOrDefault<label>("nFrequencies", 100);
            const scalar fMin = dict.getOrDefault<scalar>("fMin", 0.5/Tp);
            const scalar fMax = dict.getOrDefault<scalar>("fMax", 3/Tp);
            const label seed = dict.getOrDefault<label>("seed", 1);
            const label nD = dict.getOrDefault<label>("nDirections", 1);
            const scalar s = dict.getOrDefault<scalar>("spreading", 10);
            const scalar maxAngle =
                degToRad(dict.getOrDefault<scalar>("maxAngle", 60));

            if (nF < 1 || fMax <= fMin || fMin <= 0 || nD < 1)
            {
                FatalIOErrorInFunction(dict)
                    << "Irregular wave needs nFrequencies > 0,"
                    << " 0 < fMin < fMax and nDirections > 0"
                    << exit(FatalIOError);
            }

            // Frequencies: midpoints of nF equal bins
            const scalar df = (fMax - fMin)/nF;
            scalarField S(nF);
            scalar m0 = 0;
            forAll(S, i)
            {
                S[i] = jonswapShape(fMin + (i + 0.5)*df, Tp, gamma);
                m0 += S[i]*df;
            }

            // Directions: midpoints of nD equal bins in [-maxAngle, maxAngle]
            // with weights cos^{2s}(angle/2) summing to one
            scalarField angles(nD, Zero), D(nD, scalar(1));
            if (nD > 1)
            {
                const scalar dth = 2*maxAngle/nD;
                scalar sumD = 0;
                forAll(angles, j)
                {
                    angles[j] = -maxAngle + (j + 0.5)*dth;
                    D[j] = Foam::pow(Foam::cos(0.5*angles[j]), 2*s);
                    sumD += D[j];
                }
                D /= sumD;
            }

            // Scale to Hm0 = 4 sqrt(m0) = Hs, random phases
            const scalar scale = sqr(0.25*Hs)/max(m0, VSMALL);
            Random rng(seed);

            // single: every component has its own frequency (the bin of
            // a frequency is shared by the directions), so that no two
            // components are phase-locked and the wave height is the same
            // everywhere; double: all directions at every frequency
            const word summation
            (
                dict.getOrDefault<word>("summation", "single")
            );
            if (summation != "single" && summation != "double")
            {
                FatalIOErrorInFunction(dict)
                    << "summation " << summation
                    << " is not single or double" << exit(FatalIOError);
            }
            const bool single = (summation == "single" && nD > 1);

            forAll(S, i)
            {
                forAll(angles, j)
                {
                    const scalar f =
                        single
                      ? fMin + (i + (j + 0.5)/nD)*df
                      : fMin + (i + 0.5)*df;

                    const scalar Sf =
                        single ? jonswapShape(f, Tp, gamma) : S[i];

                    addComponent
                    (
                        Foam::sqrt(2*scale*Sf*df*D[j]),
                        twoPi*f,
                        angles[j],
                        twoPi*rng.sample01<scalar>()
                    );
                }
            }
        }

        if (amp.empty())
        {
            FatalIOErrorInFunction(dict)
                << "Irregular wave without components"
                << exit(FatalIOError);
        }

        // Representative height Hm0 and the period of the largest component
        scalar m0 = 0;
        label iMax = 0;
        forAll(amp, i)
        {
            m0 += 0.5*sqr(amp[i]);
            if (amp[i] > amp[iMax])
            {
                iMax = i;
            }
        }
        H_ = 4*Foam::sqrt(m0);
        omega_ = omegas[iMax];
        T_ = twoPi/omega_;
        k_ = ks[iMax];
    }
    else if (theory == "streamFunction")
    {
        streamFunction_ = true;
        k_ = dict.get<scalar>("waveNumber");
        uMean_ = dict.get<scalar>("uMean");
        E_ = dict.get<scalarList>("etaCoeffs");
        B_ = dict.get<scalarList>("psiCoeffs");

        if (E_.size() != B_.size() + 1)
        {
            FatalIOErrorInFunction(dict)
                << "etaCoeffs needs one entry (E_0) more than psiCoeffs"
                << exit(FatalIOError);
        }
    }
    else if (theory == "timeSeries")
    {
        timeSeries_ = true;

        const bool hasEta = dict.found("eta");
        paddle_ = dict.found("paddle");
        const bool hasStations = dict.found("stations");

        if (hasStations)
        {
            // Records of a larger model at stations along the boundary
            const PtrList<dictionary> sts(dict.lookup("stations"));
            const label n = sts.size();

            if (!n || hasEta || paddle_)
            {
                FatalIOErrorInFunction(dict)
                    << "stations needs at least one station and replaces"
                    << " eta and paddle" << exit(FatalIOError);
            }

            stEta_.setSize(n);
            stPos_.setSize(n);
            stS_.setSize(n);
            const bool hasU = sts[0].found("u");
            const bool hasV = sts[0].found("v");
            if (hasU)
            {
                stU_.setSize(n);
            }
            if (hasV)
            {
                stV_.setSize(n);
            }

            forAll(sts, i)
            {
                stPos_[i] = sts[i].get<point>("position");
                stPos_[i].z() = 0;
                stEta_.set(i, Function1<scalar>::New("eta", sts[i]));
                if (hasU)
                {
                    stU_.set(i, Function1<scalar>::New("u", sts[i]));
                }
                if (hasV)
                {
                    stV_.set(i, Function1<scalar>::New("v", sts[i]));
                }
            }

            stAxis_ = n > 1 ? stPos_[n-1] - stPos_[0] : vector(1, 0, 0);
            stAxis_ /= max(mag(stAxis_), SMALL);
            forAll(stS_, i)
            {
                stS_[i] = (stPos_[i] - stPos_[0]) & stAxis_;
                if (i && stS_[i] <= stS_[i-1])
                {
                    FatalIOErrorInFunction(dict)
                        << "stations must be ordered along their line"
                        << exit(FatalIOError);
                }
            }

            Info<< "    records at " << n << " station(s): elevation"
                << (hasU ? (hasV ? ", u and v" : " and u") : "") << endl;
        }
        else if (hasEta == paddle_)
        {
            FatalIOErrorInFunction(dict)
                << "timeSeries needs either eta (a record of the surface"
                << " elevation) or paddle (a record of the paddle"
                << " displacement)" << exit(FatalIOError);
        }

        if (!hasStations)
        {
            series_ = Function1<scalar>::New(paddle_ ? "paddle" : "eta", dict);
        }

        const word relation(dict.getOrDefault<word>("velocity", "longWave"));
        if (relation == "linear")
        {
            linearRelation_ = true;
        }
        else if (relation != "longWave")
        {
            FatalIOErrorInFunction(dict)
                << "velocity " << relation << " unknown; use longWave or"
                << " linear" << exit(FatalIOError);
        }

        celerity_ = dict.getOrDefault<scalar>("celerity", 0);
        if (dict.found("profilePeriod"))
        {
            const scalar Tp = dict.get<scalar>("profilePeriod");
            profileK_ = waveNumber(twoPi/Tp, h_, g_);
            profileC_ = twoPi/(Tp*profileK_);
            recordLevel_ = dict.getOrDefault<scalar>("recordLevel", 1);
            Info<< "    velocity profile of a wave of period " << Tp
                << " s (k h = " << profileK_*h_ << "), record "
                << (recordLevel_ > 0 ? "of the depth mean" : "at a level")
                << endl;
        }
        timeShift_ = dict.getOrDefault<scalar>("timeShift", 0);
        scale_ = dict.getOrDefault<scalar>("scale", 1);
        verticalVelocity_ = dict.getOrDefault<bool>("verticalVelocity", true);

        // Default step of the time derivatives: half the smallest sampling
        // interval of a table (the slope of its linear interpolation,
        // averaged over one interval), otherwise 1 ms
        const auto* tablePtr =
            dynamic_cast<const Function1Types::TableBase<scalar>*>
            (
                hasStations ? &stEta_[0] : series_.get()
            );

        scalar t0 = 0, t1 = 0;
        if (tablePtr)
        {
            const scalarField ts(tablePtr->x());
            scalar dtMin = GREAT;
            for (label i = 1; i < ts.size(); ++i)
            {
                if (ts[i] - ts[i-1] > SMALL)
                {
                    dtMin = min(dtMin, ts[i] - ts[i-1]);
                }
            }
            if (dtMin < GREAT)
            {
                dtDiff_ = 0.5*dtMin;
            }
            if (ts.size())
            {
                t0 = ts.first();
                t1 = ts.last();
            }
        }
        dtDiff_ = dict.getOrDefault<scalar>("differenceStep", dtDiff_);

        if (dtDiff_ <= 0 || (celerity_ < 0))
        {
            FatalIOErrorInFunction(dict)
                << "timeSeries needs differenceStep > 0 and celerity >= 0"
                << exit(FatalIOError);
        }

        Info<< "    time series of the "
            << (paddle_ ? "paddle displacement" : "surface elevation")
            << " (" << (hasStations ? stEta_[0].type() : series_->type())
            << ")";
        if (tablePtr)
        {
            Info<< ", record from " << t0 << " to " << t1 << " s";
        }
        Info<< ", time shift " << timeShift_ << " s, scale " << scale_
            << ", velocity " << relation << ", difference step " << dtDiff_
            << " s" << endl;
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "theory " << theory << " unknown; use linear, irregular,"
            << " streamFunction or timeSeries" << exit(FatalIOError);
    }

    amp_.transfer(amp);
    omegas_.transfer(omegas);
    ks_.transfer(ks);
    phases_.transfer(phases);
    dirs_.transfer(dirs);
    sigmas_.transfer(sigmas);

    if (mag(current_) > 0)
    {
        if (streamFunction_ || dict.getOrDefault<bool>("secondOrder", false))
        {
            FatalIOErrorInFunction(dict)
                << "current is available with theory linear, irregular and"
                << " timeSeries, and without secondOrder"
                << exit(FatalIOError);
        }
        Info<< "    current " << current_;
        if (currentZ0_ > 0)
        {
            Info<< ", logarithmic profile with roughness length "
                << currentZ0_;
        }
        if (amp_.size() == 1)
        {
            Info<< ", wavelength " << twoPi/ks_[0] << " (intrinsic period "
                << twoPi/sigmas_[0] << " s)";
        }
        Info<< endl;
    }

    // Return current: minus the Stokes transport g a^2/(2c) over the depth
    if (!streamFunction_ && dict.getOrDefault<bool>("returnCurrent", true))
    {
        forAll(amp_, i)
        {
            const scalar c = sigmas_[i]/ks_[i];
            uReturn_ -= g_*sqr(amp_[i])/(2*c*h_)*dirs_[i];
        }
    }

    if (theory == "irregular")
    {
        Info<< "    irregular wave: " << amp_.size() << " components, Hm0 "
            << H_ << ", period of the largest component " << T_ << endl;
    }
    if
    (
        !streamFunction_ && !timeSeries_
     && dict.getOrDefault<bool>("secondOrder", false)
    )
    {
        setSecondOrder(dict);
    }
    if (mag(uReturn_) > 0)
    {
        Info<< "    return current " << uReturn_ << endl;
    }
}


// * * * * * * * * * * * * * * * Static Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::regularWave::waveNumber
(
    const scalar omega,
    const scalar h,
    const scalar g
)
{
    const scalar omega2 = sqr(omega);

    // Eckart's approximation as the initial guess, then Newton
    scalar k = omega2/(g*Foam::sqrt(Foam::tanh(omega2*h/g)));

    for (label iter = 0; iter < 100; ++iter)
    {
        const scalar th = Foam::tanh(k*h);
        const scalar f = g*k*th - omega2;
        const scalar df = g*th + g*k*h*(1 - sqr(th));
        const scalar dk = f/df;

        k -= dk;

        if (mag(dk) < 1e-14*k)
        {
            break;
        }
    }

    return k;
}


Foam::scalar Foam::regularWave::waveNumber
(
    const scalar omega,
    const scalar h,
    const scalar g,
    const scalar U
)
{
    // F(k) = omega - k U - sqrt(g k tanh(k h)) = 0 by Newton iteration from
    // the wave number without current; F' = -(U + cg) must stay negative
    scalar k = waveNumber(omega, h, g);

    for (label iter = 0; iter < 200; ++iter)
    {
        const scalar th = Foam::tanh(k*h);
        const scalar sig = Foam::sqrt(g*k*th);
        const scalar cg = 0.5*g*(th + k*h*(1 - sqr(th)))/sig;
        const scalar dF = -(U + cg);

        if (dF >= 0)
        {
            return -1;
        }

        const scalar dk = -(omega - k*U - sig)/dF;
        k += dk;

        if (k <= 0 || k > 1e6)
        {
            return -1;
        }
        if (mag(dk) < 1e-12*k)
        {
            return k;
        }
    }

    return -1;
}


Foam::scalar Foam::regularWave::profileFactor(const scalar zb) const
{
    if (profileK_ <= 0)
    {
        return 1;
    }

    const scalar kh = profileK_*h_;
    const scalar ref =
        recordLevel_ > 0
      ? Foam::sinh(kh)/kh
      : Foam::cosh(kh*(1 + recordLevel_));

    return Foam::cosh(profileK_*min(zb, 1.5*h_))/ref;
}


Foam::scalar Foam::regularWave::profileIntegral(const scalar zb) const
{
    if (profileK_ <= 0)
    {
        return zb;
    }

    const scalar kh = profileK_*h_;
    const scalar ref =
        recordLevel_ > 0
      ? Foam::sinh(kh)/kh
      : Foam::cosh(kh*(1 + recordLevel_));

    return Foam::sinh(profileK_*min(zb, 1.5*h_))/(profileK_*ref);
}


Foam::scalar Foam::regularWave::currentProfile
(
    const scalar z1,
    const scalar z2
) const
{
    if (currentZ0_ <= 0)
    {
        return 1;
    }

    // u(z) = U ln(z/z0)/(ln(h/z0) - 1 + z0/h), zero below z0
    const scalar z0 = currentZ0_;
    const scalar norm = Foam::log(h_/z0) - 1 + z0/h_;
    const scalar a = max(min(z1, h_), z0), b = max(min(z2, h_), z0);

    if (b - a < 1e-9*h_)
    {
        return Foam::log(a/z0)/norm;
    }

    return
        ((b*Foam::log(b/z0) - b) - (a*Foam::log(a/z0) - a))
       /((max(z2, z1 + SMALL) - z1)*norm);
}


Foam::vector Foam::regularWave::current
(
    const scalar t,
    const scalar z1,
    const scalar z2
) const
{
    scalar r = 1;
    if (currentRampTime_ > 0 && t < currentRampTime_)
    {
        r = t <= 0 ? 0 : 0.5*(1 - Foam::cos(pi*t/currentRampTime_));
    }

    return r*currentProfile(z1, z2)*current_;
}


void Foam::regularWave::stationWeights
(
    const point& x,
    label& i0,
    label& i1,
    scalar& w1
) const
{
    const label n = stS_.size();
    const scalar s = (x - stPos_[0]) & stAxis_;

    i0 = 0;
    i1 = 0;
    w1 = 0;

    if (n == 1 || s <= stS_[0])
    {
        return;
    }
    if (s >= stS_[n-1])
    {
        i0 = i1 = n - 1;
        return;
    }

    label lo = 0, hi = n - 1;
    while (hi - lo > 1)
    {
        const label mid = (lo + hi)/2;
        (s >= stS_[mid] ? lo : hi) = mid;
    }
    i0 = lo;
    i1 = hi;
    w1 = (s - stS_[lo])/(stS_[hi] - stS_[lo]);
}


void Foam::regularWave::stationValues
(
    const point& x,
    const scalar t,
    scalar& eta,
    vector& u
) const
{
    label i0, i1;
    scalar w1;
    stationWeights(x, i0, i1, w1);

    // The records hold on the line of the stations; away from it they
    // arrive after the travel time of a long wave along the direction
    const point xs((1 - w1)*stPos_[i0] + w1*stPos_[i1]);
    const scalar c0 = celerity_ > 0 ? celerity_ : Foam::sqrt(g_*h_);
    vector dx(x - xs);
    dx.z() = 0;
    const scalar tau = t + timeShift_ - (dx & direction_)/c0;

    eta =
        scale_
       *((1 - w1)*stEta_[i0].value(tau) + w1*stEta_[i1].value(tau));

    if (stU_.size())
    {
        u.x() = scale_*((1 - w1)*stU_[i0].value(tau) + w1*stU_[i1].value(tau));
        u.y() = 0;
        if (stV_.size())
        {
            u.y() =
                scale_
               *((1 - w1)*stV_[i0].value(tau) + w1*stV_[i1].value(tau));
        }
        u.z() = 0;
    }
    else
    {
        u = velocityFromEta(eta)*direction_;
    }
}


Foam::scalar Foam::regularWave::jonswapShape
(
    const scalar f,
    const scalar Tp,
    const scalar gamma
)
{
    const scalar fp = 1/Tp;
    const scalar sigma = (f <= fp ? 0.07 : 0.09);
    const scalar r = Foam::exp(-sqr(f - fp)/(2*sqr(sigma*fp)));

    return
        Foam::pow(f, -5)*Foam::exp(-1.25*Foam::pow(fp/f, 4))
       *Foam::pow(gamma, r);
}


// * * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * //

void Foam::regularWave::setSecondOrder(const dictionary& dict)
{
    const scalar khMin = 0.4;
    const scalar cutoff =
        constant::mathematical::twoPi
       *dict.getOrDefault<scalar>("secondOrderCutoff", GREAT);

    const label n = amp_.size();

    scalar omegaMax = 0;
    forAll(omegas_, i)
    {
        omegaMax = max(omegaMax, omegas_[i]);
        if (mag(dirs_[i] - dirs_[0]) > 1e-10)
        {
            oneDirection_ = false;
        }
    }

    // Difference frequencies that agree to 1e-7 of the highest frequency
    // share a bin (components on a regular frequency grid: n - 1 bins)
    const scalar res = 1e-7*omegaMax;
    std::map<long long, label> bins;

    DynamicList<label> pBin;
    DynamicList<scalar> pEta, pPhase, bOmega;
    DynamicList<vector> pDk, pU;

    for (label i = 0; i < n; ++i)
    {
        for (label j = 0; j < n; ++j)
        {
            // i: the higher frequency of the pair
            const scalar o1 = omegas_[i];
            const scalar dOmega = o1 - omegas_[j];

            if
            (
                dOmega <= res || dOmega > cutoff
             || ks_[i]*h_ < khMin || ks_[j]*h_ < khMin
            )
            {
                continue;
            }

            const scalar k1 = ks_[i];
            const scalar k2 = ks_[j];
            const vector dk(k1*dirs_[i] - k2*dirs_[j]);
            const scalar k3 = mag(dk);

            if (k3 < SMALL)
            {
                continue;
            }

            // Hasselmann (1962), Eqs. (4.2)-(4.4), for the difference
            // interaction: the second frequency enters with a minus sign
            // and its direction turned by pi
            const scalar o2 = -omegas_[j];
            const scalar cosdt = -(dirs_[i] & dirs_[j]);

            const scalar Dp =
                (o1 + o2)*(sqr(o1*o2)/sqr(g_) - k1*k2*cosdt)
              - 0.5
               *(
                    o1*sqr(k2/Foam::cosh(k2*h_))
                  + o2*sqr(k1/Foam::cosh(k1*h_))
                );
            const scalar T1 =
                Dp*g_*(o1 + o2)/(o1*o2)
               /(g_*k3*Foam::tanh(k3*h_) - sqr(o1 + o2));
            const scalar T2 =
              - g_*k1*k2/(2*o1*o2)*cosdt
              + 0.5*(sqr(o1) + o1*o2 + sqr(o2))/g_;

            const scalar aa = amp_[i]*amp_[j];
            const scalar e2 = (T1 + T2)*aa;

            // Flux of the bound wave, cb eta2 along dk, less the flux
            // that the linear velocity carries between the still-water
            // level and the surface, eta1 u1(0), at this frequency
            const vector flux
            (
                (dOmega/k3)*e2*dk/k3
              - 0.5*aa
               *(
                    omegas_[i]/Foam::tanh(k1*h_)*dirs_[i]
                  + omegas_[j]/Foam::tanh(k2*h_)*dirs_[j]
                )
            );

            const long long key = llround(dOmega/res);
            auto iter = bins.find(key);
            label bin;
            if (iter == bins.end())
            {
                bin = bOmega.size();
                bins[key] = bin;
                bOmega.append(dOmega);
            }
            else
            {
                bin = iter->second;
            }

            pBin.append(bin);
            pEta.append(e2);
            pDk.append(dk);
            pPhase.append(phases_[i] - phases_[j]);
            pU.append(flux/h_);
        }
    }

    pairBin_.transfer(pBin);
    pairEta_.transfer(pEta);
    pairDk_.transfer(pDk);
    pairPhase_.transfer(pPhase);
    pairU_.transfer(pU);
    binOmega_.transfer(bOmega);
    binCos_.setSize(binOmega_.size());
    binSin_.setSize(binOmega_.size());

    secondOrder_ = (pairBin_.size() > 0);

    if (secondOrder_)
    {
        // Height of the bound long waves at the origin
        const label p = boundPosition(origin_);
        const scalar m0 = 0.5*(sumSqr(etaRe_[p]) + sumSqr(etaIm_[p]));

        Info<< "    second-order bound long waves: " << pairBin_.size()
            << " pairs at " << binOmega_.size()
            << " difference frequencies, Hm0 " << 4*Foam::sqrt(m0)
            << " at the origin" << endl;
    }
    else
    {
        Info<< "    second-order bound long waves: no pair of components"
            << " (k h >= " << khMin << ")" << endl;
    }
}


Foam::label Foam::regularWave::boundPosition(const point& x) const
{
    // Positions that agree to 0.1 micrometre share their amplitudes; with
    // one direction only the distance along it matters
    vector dx(x - origin_);
    dx.z() = 0;

    const scalar tol = 1e-7;
    std::pair<long long, long long> key;

    if (oneDirection_)
    {
        const scalar s = dx & dirs_[0];
        dx = s*dirs_[0];
        key = std::make_pair(llround(s/tol), 0LL);
    }
    else
    {
        key = std::make_pair(llround(dx.x()/tol), llround(dx.y()/tol));
    }

    const auto iter = boundPos_.find(key);
    if (iter != boundPos_.end())
    {
        return iter->second;
    }

    const label nBins = binOmega_.size();
    scalarField eRe(nBins, Zero), eIm(nBins, Zero);
    vectorField uRe(nBins, Zero), uIm(nBins, Zero);

    forAll(pairBin_, p)
    {
        const scalar ph = (pairDk_[p] & dx) + pairPhase_[p];
        const scalar c = Foam::cos(ph);
        const scalar s = Foam::sin(ph);
        const label b = pairBin_[p];

        eRe[b] += pairEta_[p]*c;
        eIm[b] += pairEta_[p]*s;
        uRe[b] += pairU_[p]*c;
        uIm[b] += pairU_[p]*s;
    }

    const label index = etaRe_.size();
    etaRe_.append(eRe);
    etaIm_.append(eIm);
    uRe_.append(uRe);
    uIm_.append(uIm);
    boundPos_[key] = index;

    return index;
}


void Foam::regularWave::bound
(
    const point& x,
    const scalar t,
    scalar& eta2,
    scalar& detadt,
    vector& u2
) const
{
    if (t != boundTime_)
    {
        forAll(binOmega_, b)
        {
            binCos_[b] = Foam::cos(binOmega_[b]*t);
            binSin_[b] = Foam::sin(binOmega_[b]*t);
        }
        boundTime_ = t;
    }

    const label p = boundPosition(x);
    const scalarField& eRe = etaRe_[p];
    const scalarField& eIm = etaIm_[p];
    const vectorField& uRe = uRe_[p];
    const vectorField& uIm = uIm_[p];

    // Re(Z exp(-i omega t)) per bin
    eta2 = 0;
    detadt = 0;
    u2 = Zero;

    forAll(binOmega_, b)
    {
        eta2 += eRe[b]*binCos_[b] + eIm[b]*binSin_[b];
        detadt += binOmega_[b]*(eIm[b]*binCos_[b] - eRe[b]*binSin_[b]);
        u2 += uRe[b]*binCos_[b] + uIm[b]*binSin_[b];
    }
}


Foam::scalar Foam::regularWave::theta(const point& x, const scalar t) const
{
    return k_*((x - origin_) & direction_) - omega_*t + phase_;
}


Foam::scalar Foam::regularWave::recordTime
(
    const point& x,
    const scalar t
) const
{
    // The record holds at the origin; elsewhere it arrives after the
    // travel time of a long wave along the direction
    const scalar c0 = celerity_ > 0 ? celerity_ : Foam::sqrt(g_*h_);

    return t + timeShift_ - ((x - origin_) & direction_)/c0;
}


Foam::scalar Foam::regularWave::velocityFromEta(const scalar eta) const
{
    if (linearRelation_)
    {
        return eta*Foam::sqrt(g_/h_);
    }

    // Flux c eta through the depth h + eta (kept positive)
    const scalar D = max(h_ + eta, 0.01*h_);
    const scalar c = celerity_ > 0 ? celerity_ : Foam::sqrt(g_*D);

    return c*eta/D;
}


Foam::scalar Foam::regularWave::etaFromVelocity(const scalar u) const
{
    if (linearRelation_)
    {
        return u*Foam::sqrt(h_/g_);
    }

    if (celerity_ > 0)
    {
        // u = c eta/(h + eta)
        return u*h_/max(celerity_ - u, 0.01*celerity_);
    }

    // u = eta sqrt(g/(h + eta)): g eta^2 - u^2 eta - u^2 h = 0, the root
    // with the sign of u
    const scalar u2 = sqr(u);
    const scalar root = Foam::sqrt(sqr(u2) + 4*g_*h_*u2);

    return (u2 + (u < 0 ? -root : root))/(2*g_);
}


Foam::scalar Foam::regularWave::seriesEta(const scalar tau) const
{
    if (paddle_)
    {
        return etaFromVelocity(seriesVelocity(tau));
    }

    return scale_*series_->value(tau);
}


Foam::scalar Foam::regularWave::seriesVelocity(const scalar tau) const
{
    if (paddle_)
    {
        // Paddle velocity: central difference of the displacement
        return
            scale_
           *(series_->value(tau + dtDiff_) - series_->value(tau - dtDiff_))
           /(2*dtDiff_);
    }

    return velocityFromEta(seriesEta(tau));
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::regularWave::ramp(const scalar t) const
{
    if (rampTime_ <= 0 || t >= rampTime_)
    {
        return 1;
    }
    if (t <= 0)
    {
        return 0;
    }

    return 0.5*(1 - Foam::cos(pi*t/rampTime_));
}


Foam::scalar Foam::regularWave::phaseSpeed() const
{
    if (timeSeries_ || k_ <= 0)
    {
        return celerity_ > 0 ? celerity_ : Foam::sqrt(g_*h_);
    }

    return omega_/k_;
}


Foam::scalar Foam::regularWave::eta(const point& x, const scalar t) const
{
    if (timeSeries_)
    {
        if (stEta_.size())
        {
            scalar e;
            vector u;
            stationValues(x, t, e, u);
            return ramp(t)*e;
        }

        return ramp(t)*seriesEta(recordTime(x, t));
    }

    if (streamFunction_)
    {
        const scalar th = theta(x, t);

        scalar e = 0;
        forAll(E_, j)
        {
            e += E_[j]*Foam::cos(j*th);
        }
        return ramp(t)*e;
    }

    const vector dx(x - origin_);

    scalar e = 0;
    forAll(amp_, i)
    {
        e += amp_[i]*Foam::cos(ks_[i]*(dx & dirs_[i]) - omegas_[i]*t + phases_[i]);
    }

    const scalar r = ramp(t);

    if (secondOrder_)
    {
        scalar e2, de2;
        vector u2;
        bound(x, t, e2, de2, u2);

        return r*e + sqr(r)*e2;
    }

    return r*e;
}


Foam::vector Foam::regularWave::velocity(const point& x, const scalar t) const
{
    // Height above the bottom, limited to the water column
    const scalar zb = max(x.z() - swl_ + h_, 0);
    const scalar r = ramp(t);

    if (timeSeries_ && stEta_.size())
    {
        // Records at stations: w from continuity with the velocity along
        // the direction, as below
        scalar e, e1, e2;
        vector u, u1, u2;
        stationValues(x, t, e, u);

        scalar w = 0;
        if (verticalVelocity_)
        {
            stationValues(x, t + dtDiff_, e2, u2);
            stationValues(x, t - dtDiff_, e1, u1);
            const scalar D = max(h_ + e, 0.01*h_);
            const scalar c =
                profileK_ > 0
              ? profileC_
              : (celerity_ > 0 ? celerity_ : Foam::sqrt(g_*D));

            w =
                profileIntegral(min(zb, D))
               *((u2 - u1) & direction_)/(2*dtDiff_*c);
        }

        return r*(profileFactor(zb)*u + vector(0, 0, w)) + current(t, zb, zb);
    }

    if (timeSeries_)
    {
        const scalar tau = recordTime(x, t);
        const scalar u = seriesVelocity(tau);

        // Continuity for a wave of permanent form travelling along the
        // direction at the celerity c: w = -z_b du/dx = (z_b/c) du/dt
        scalar w = 0;
        if (verticalVelocity_)
        {
            const scalar dudt =
                (seriesVelocity(tau + dtDiff_) - seriesVelocity(tau - dtDiff_))
               /(2*dtDiff_);
            const scalar D = max(h_ + seriesEta(tau), 0.01*h_);
            const scalar c = celerity_ > 0 ? celerity_ : Foam::sqrt(g_*D);

            w =
                profileIntegral(min(zb, D))*dudt
               /(profileK_ > 0 ? profileC_ : c);
        }

        return
            r*(profileFactor(zb)*u*direction_ + vector(0, 0, w))
          + current(t, zb, zb);
    }

    if (streamFunction_)
    {
        const scalar th = theta(x, t);

        scalar u = uMean_, w = 0;

        forAll(B_, i)
        {
            const label j = i + 1;
            const scalar jk = j*k_;
            const scalar ch = Foam::cosh(jk*h_);

            u += jk*B_[i]*Foam::cosh(jk*zb)/ch*Foam::cos(j*th);
            w += jk*B_[i]*Foam::sinh(jk*zb)/ch*Foam::sin(j*th);
        }

        return r*(u*direction_ + vector(0, 0, w));
    }

    const vector dx(x - origin_);

    vector uh(Zero);
    scalar w = 0;

    forAll(amp_, i)
    {
        const scalar k = ks_[i];
        const scalar th = k*(dx & dirs_[i]) - omegas_[i]*t + phases_[i];

        // cosh(k zb)/sinh(k h) and sinh(k zb)/sinh(k h) without overflow
        const scalar ep = Foam::exp(k*(zb - h_));
        const scalar em = Foam::exp(-k*(zb + h_));
        const scalar aw = amp_[i]*sigmas_[i]/(1 - Foam::exp(-2*k*h_));

        uh += aw*(ep + em)*Foam::cos(th)*dirs_[i];
        w += aw*(ep - em)*Foam::sin(th);
    }

    vector u(r*(uh + vector(0, 0, w)) + sqr(r)*uReturn_ + current(t, zb, zb));

    if (secondOrder_)
    {
        scalar e2, de2;
        vector u2;
        bound(x, t, e2, de2, u2);

        u += sqr(r)*(u2 + vector(0, 0, min(zb, h_)/h_*de2));
    }

    return u;
}


Foam::vector Foam::regularWave::velocity
(
    const point& x,
    const scalar t,
    const scalar zLow,
    const scalar zHigh
) const
{
    // Heights above the bottom, limited to the water column
    const scalar z1 = max(zLow - swl_ + h_, 0);
    const scalar z2 = max(zHigh - swl_ + h_, z1);
    const scalar dz = z2 - z1;

    // The record of a time series is uniform over the depth (and its
    // vertical velocity linear): the value at mid-height is the average
    if (timeSeries_ || dz < SMALL*max(h_, scalar(1)))
    {
        const scalar zm = 0.5*(z1 + z2);

        return
            velocity(point(x.x(), x.y(), 0.5*(zLow + zHigh)), t)
          + current(t, z1, z2) - current(t, zm, zm);
    }

    const scalar r = ramp(t);

    if (streamFunction_)
    {
        const scalar th = theta(x, t);

        scalar u = uMean_, w = 0;

        forAll(B_, i)
        {
            const label j = i + 1;
            const scalar jk = j*k_;
            const scalar ch = Foam::cosh(jk*h_);

            u +=
                B_[i]*(Foam::sinh(jk*z2) - Foam::sinh(jk*z1))/(dz*ch)
               *Foam::cos(j*th);
            w +=
                B_[i]*(Foam::cosh(jk*z2) - Foam::cosh(jk*z1))/(dz*ch)
               *Foam::sin(j*th);
        }

        return r*(u*direction_ + vector(0, 0, w));
    }

    const vector dx(x - origin_);

    vector uh(Zero);
    scalar w = 0;

    forAll(amp_, i)
    {
        const scalar k = ks_[i];
        const scalar th = k*(dx & dirs_[i]) - omegas_[i]*t + phases_[i];
        const scalar aw = amp_[i]*sigmas_[i]/(1 - Foam::exp(-2*k*h_));

        // Averages of exp(k (zb - h)) and exp(-k (zb + h)) over z1..z2
        scalar ep, em;

        if (k*dz > 1e-4)
        {
            ep =
                (Foam::exp(k*(z2 - h_)) - Foam::exp(k*(z1 - h_)))/(k*dz);
            em =
                (Foam::exp(-k*(z1 + h_)) - Foam::exp(-k*(z2 + h_)))/(k*dz);
        }
        else
        {
            const scalar zm = 0.5*(z1 + z2);
            ep = Foam::exp(k*(zm - h_));
            em = Foam::exp(-k*(zm + h_));
        }

        uh += aw*(ep + em)*Foam::cos(th)*dirs_[i];
        w += aw*(ep - em)*Foam::sin(th);
    }

    vector u(r*(uh + vector(0, 0, w)) + sqr(r)*uReturn_ + current(t, z1, z2));

    if (secondOrder_)
    {
        scalar e2, de2;
        vector u2;
        bound(x, t, e2, de2, u2);

        u += sqr(r)*(u2 + vector(0, 0, min(0.5*(z1 + z2), h_)/h_*de2));
    }

    return u;
}


// ************************************************************************* //
