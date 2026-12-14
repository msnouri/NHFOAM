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

#include "bottomMotion.H"
#include "mathematicalConstants.H"
#include "error.H"
#include "DynamicList.H"
#include "OSspecific.H"

#include <fstream>
#include <sstream>
#include <string>
#include <algorithm>

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace
{

// Numbers of a plain text file (blanks, commas or line breaks between
// them; lines that start with # are skipped)
Foam::scalarField readNumbers(const Foam::fileName& file)
{
    using namespace Foam;

    std::ifstream is(file.c_str());

    if (!is.good())
    {
        FatalErrorInFunction
            << "Cannot open " << file << exit(FatalError);
    }

    DynamicList<scalar> values;
    std::string line;

    while (std::getline(is, line))
    {
        const std::size_t first = line.find_first_not_of(" \t\r");

        if (first == std::string::npos || line[first] == '#')
        {
            continue;
        }

        std::replace(line.begin(), line.end(), ',', ' ');

        std::istringstream ls(line);
        double v;

        while (ls >> v)
        {
            values.append(scalar(v));
        }

        if (!ls.eof())
        {
            FatalErrorInFunction
                << "Cannot read a number in " << file << " on the line"
                << nl << "    " << line.c_str() << exit(FatalError);
        }
    }

    return scalarField(values);
}


// Index i of the interval [v[i], v[i+1]] that holds x (clamped)
Foam::label interval(const Foam::scalarField& v, const Foam::scalar x)
{
    const Foam::label i =
        Foam::label(std::upper_bound(v.cbegin(), v.cend(), x) - v.cbegin()) - 1;

    return Foam::max(Foam::label(0), Foam::min(i, v.size() - 2));
}


Foam::scalar signOf(const Foam::scalar a)
{
    return (a > 0) ? 1 : ((a < 0) ? -1 : 0);
}


// Slope of pchip at an interior node, between the intervals (h0, d0) on
// its left and (h1, d1) on its right (Fritsch & Butland weighted harmonic
// mean, zero at an extremum)
Foam::scalar pchipInner
(
    const Foam::scalar h0,
    const Foam::scalar h1,
    const Foam::scalar d0,
    const Foam::scalar d1
)
{
    if (signOf(d0) != signOf(d1) || d0 == 0 || d1 == 0)
    {
        return 0;
    }

    const Foam::scalar w1 = 2*h1 + h0;
    const Foam::scalar w2 = h1 + 2*h0;

    return (w1 + w2)/(w1/d0 + w2/d1);
}


// Slope of pchip at an end node: (h0, d0) is the interval at the end,
// (h1, d1) the next one (the three-point formula, limited)
Foam::scalar pchipEnd
(
    const Foam::scalar h0,
    const Foam::scalar h1,
    const Foam::scalar d0,
    const Foam::scalar d1
)
{
    Foam::scalar m = ((2*h0 + h1)*d0 - h0*d1)/(h0 + h1);

    if (signOf(m) != signOf(d0))
    {
        m = 0;
    }
    else if (signOf(d0) != signOf(d1) && Foam::mag(m) > 3*Foam::mag(d0))
    {
        m = 3*d0;
    }

    return m;
}

} // End anonymous namespace


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::bottomMotion::bottomMotion
(
    const dictionary& nhDict,
    const fileName& caseDir
)
:
    type_(NONE),
    min_(Zero),
    max_(Zero),
    edgeWidth_(0),
    amplitude_(0),
    history_("exponential"),
    riseTime_(1),
    centre0_(Zero),
    dir_(1, 0, 0),
    theta_(0),
    T_(0),
    b_(1),
    w_(0),
    eps_(0.717),
    ut_(1),
    a0_(1),
    stopDistance_(GREAT),
    stopLength_(0.1),
    dataDir_(),
    pchip_(true),
    fx_(),
    fy_(),
    ft_(),
    records_(),
    edgeWarned_(false)
{
    if (!nhDict.found("bottomMotion"))
    {
        return;
    }

    const dictionary& dict = nhDict.subDict("bottomMotion");
    const word type(dict.get<word>("type"));

    if (type == "none")
    {
        type_ = NONE;
    }
    else if (type == "uplift")
    {
        type_ = UPLIFT;
        min_ = dict.get<point>("min");
        max_ = dict.get<point>("max");
        edgeWidth_ = dict.getOrDefault<scalar>("edgeWidth", 0);
        amplitude_ = dict.get<scalar>("amplitude");
        history_ = dict.getOrDefault<word>("history", "exponential");
        riseTime_ = dict.get<scalar>("riseTime");

        if
        (
            history_ != "exponential"
         && history_ != "halfCosine"
         && history_ != "linear"
        )
        {
            FatalIOErrorInFunction(dict)
                << "Unknown history " << history_
                << ". Valid: exponential halfCosine linear"
                << exit(FatalIOError);
        }

        Info<< "Bottom motion: uplift of " << amplitude_ << " m, "
            << history_ << " history, rise time " << riseTime_ << " s"
            << nl << endl;
    }
    else if (type == "slide")
    {
        type_ = SLIDE;
        centre0_ = dict.get<point>("centre");
        centre0_.z() = 0;
        dir_ = dict.getOrDefault<vector>("direction", vector(1, 0, 0));
        dir_.z() = 0;
        dir_ /= mag(dir_);
        theta_ =
            dict.get<scalar>("slopeAngle")*constant::mathematical::pi/180;
        T_ = dict.get<scalar>("thickness");
        b_ = dict.get<scalar>("length");
        w_ = dict.getOrDefault<scalar>("width", 0);
        eps_ = dict.getOrDefault<scalar>("epsilon", 0.717);
        ut_ = dict.get<scalar>("terminalVelocity");
        a0_ = dict.get<scalar>("initialAcceleration");
        stopDistance_ = dict.getOrDefault<scalar>("stopDistance", GREAT);
        stopLength_ = dict.getOrDefault<scalar>("stopLength", 0.1);

        Info<< "Bottom motion: solid slide T = " << T_ << " m, b = " << b_
            << " m, w = " << w_ << " m, slope " << dict.get<scalar>("slopeAngle")
            << " deg, ut = " << ut_ << " m/s, a0 = " << a0_ << " m/s2"
            << nl << endl;
    }
    else if (type == "file")
    {
        type_ = FILE;
        dataDir_ = dict.getOrDefault<fileName>
        (
            "directory",
            fileName("constant/bottomMotion")
        );
        dataDir_.expand();
        if (!dataDir_.isAbsolute() && !caseDir.empty())
        {
            dataDir_ = caseDir/dataDir_;
        }

        const word interp
        (
            dict.getOrDefault<word>("timeInterpolation", "pchip")
        );
        if (interp == "pchip")
        {
            pchip_ = true;
        }
        else if (interp == "linear")
        {
            pchip_ = false;
        }
        else
        {
            FatalIOErrorInFunction(dict)
                << "Unknown timeInterpolation " << interp
                << ". Valid: pchip linear" << exit(FatalIOError);
        }

        fx_ = readNumbers(dataDir_/"x");
        if (isFile(dataDir_/"y"))
        {
            fy_ = readNumbers(dataDir_/"y");
        }
        if (fy_.size() <= 1)
        {
            fy_.clear();
        }
        ft_ = readNumbers(dataDir_/"times");

        if (fx_.size() < 2)
        {
            FatalIOErrorInFunction(dict)
                << dataDir_/"x" << " needs at least two values"
                << exit(FatalIOError);
        }
        if (ft_.empty())
        {
            FatalIOErrorInFunction(dict)
                << dataDir_/"times" << " is empty" << exit(FatalIOError);
        }

        const scalarField* lists[3] = {&fx_, &fy_, &ft_};
        const char* names[3] = {"x", "y", "times"};
        for (label l = 0; l < 3; ++l)
        {
            const scalarField& v = *lists[l];
            for (label i = 1; i < v.size(); ++i)
            {
                if (!(v[i] > v[i-1]))
                {
                    FatalIOErrorInFunction(dict)
                        << "The values of " << dataDir_/names[l]
                        << " must increase (value " << i << ")"
                        << exit(FatalIOError);
                }
            }
        }

        records_.setSize(ft_.size());

        // Read the first record now, to check its size
        record(0);

        Info<< "Bottom motion: displacement from " << dataDir_ << ", "
            << fx_.size() << " x " << max(fy_.size(), label(1))
            << " points over x " << fx_.first() << " to " << fx_.last();
        if (fy_.size())
        {
            Info<< ", y " << fy_.first() << " to " << fy_.last();
        }
        Info<< ", " << ft_.size() << " records from t = " << ft_.first()
            << " to " << ft_.last() << " s, "
            << (pchip_ ? "pchip" : "linear") << " in time"
            << nl << endl;
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Unknown bottomMotion type " << type
            << ". Valid: none uplift slide file" << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::bottomMotion::upliftHistory(const scalar t) const
{
    if (t <= 0)
    {
        return 0;
    }

    if (history_ == "exponential")
    {
        // Hammack (1973): alpha = 1.11/tc, tc = time of 2/3 of the motion
        return 1 - Foam::exp(-1.11*t/riseTime_);
    }

    if (t >= riseTime_)
    {
        return 1;
    }

    if (history_ == "halfCosine")
    {
        return 0.5*(1 - Foam::cos(constant::mathematical::pi*t/riseTime_));
    }

    return t/riseTime_;
}


Foam::scalar Foam::bottomMotion::upliftShape(const point& x) const
{
    scalar f = 1;

    for (direction cmpt = 0; cmpt < 2; ++cmpt)
    {
        const scalar lo = min_[cmpt];
        const scalar hi = max_[cmpt];
        const scalar xi = x[cmpt];

        if (edgeWidth_ <= 0)
        {
            if (xi < lo || xi > hi)
            {
                return 0;
            }
        }
        else
        {
            // Cosine taper of width edgeWidth inside the box edges
            const scalar d = min(xi - lo, hi - xi);

            if (d <= 0)
            {
                return 0;
            }
            if (d < edgeWidth_)
            {
                f *= 0.5*(1 - Foam::cos(constant::mathematical::pi*d/edgeWidth_));
            }
        }
    }

    return f;
}


Foam::scalar Foam::bottomMotion::slideDistance(const scalar t) const
{
    if (t <= 0)
    {
        return 0;
    }

    const scalar s0 = sqr(ut_)/a0_;
    const scalar t0 = ut_/a0_;

    const scalar s = s0*Foam::log(Foam::cosh(t/t0));

    // The slide is brought to rest at stopDistance, over stopLength
    const scalar s1 = stopDistance_ - stopLength_;
    if (s <= s1)
    {
        return s;
    }

    return stopDistance_ - stopLength_*Foam::exp(-(s - s1)/stopLength_);
}


const Foam::scalarField& Foam::bottomMotion::record(const label k) const
{
    if (!records_.set(k))
    {
        const fileName file(dataDir_/Foam::name(k));

        records_.set(k, new scalarField(readNumbers(file)));

        const scalarField& f = records_[k];
        const label nx = fx_.size();
        const label ny = max(fy_.size(), label(1));

        if (f.size() != nx*ny)
        {
            FatalErrorInFunction
                << file << " has " << f.size() << " values, the grid "
                << nx*ny << " (" << nx << " x " << ny << ")"
                << exit(FatalError);
        }

        // Outside the grid the displacement is zero: warn once if a record
        // does not go to zero at the edge of the grid
        if (!edgeWarned_)
        {
            scalar edge = 0;
            for (label j = 0; j < ny; ++j)
            {
                for (label i = 0; i < nx; ++i)
                {
                    if (i == 0 || i == nx - 1 || ((j == 0 || j == ny - 1) && ny > 1))
                    {
                        edge = max(edge, mag(f[j*nx + i]));
                    }
                }
            }

            if (edge > 1e-3*max(max(mag(f)()), VSMALL))
            {
                edgeWarned_ = true;
                WarningInFunction
                    << "Record " << k << " (t = " << ft_[k] << " s) has a"
                    << " displacement of " << edge << " m on the edge of"
                    << " its grid; outside the grid the displacement is"
                    << " zero" << nl << endl;
            }
        }
    }

    return records_[k];
}


void Foam::bottomMotion::releaseRecords(const label lo, const label hi) const
{
    forAll(records_, k)
    {
        if ((k < lo || k > hi) && records_.set(k))
        {
            records_.set(k, static_cast<scalarField*>(nullptr));
        }
    }
}


Foam::scalar Foam::bottomMotion::gridValue
(
    const scalarField& f,
    const point& x
) const
{
    const label nx = fx_.size();

    if (x.x() < fx_.first() || x.x() > fx_.last())
    {
        return 0;
    }

    const label i = interval(fx_, x.x());
    const scalar wx = (x.x() - fx_[i])/(fx_[i+1] - fx_[i]);

    if (fy_.empty())
    {
        return (1 - wx)*f[i] + wx*f[i+1];
    }

    if (x.y() < fy_.first() || x.y() > fy_.last())
    {
        return 0;
    }

    const label j = interval(fy_, x.y());
    const scalar wy = (x.y() - fy_[j])/(fy_[j+1] - fy_[j]);

    const label a = j*nx + i;
    const label b = a + nx;

    return
        (1 - wy)*((1 - wx)*f[a] + wx*f[a+1])
      + wy*((1 - wx)*f[b] + wx*f[b+1]);
}


Foam::scalar Foam::bottomMotion::fileDisplacement
(
    const point& x,
    const scalar t
) const
{
    const label nt = ft_.size();

    if (nt == 1 || t <= ft_.first())
    {
        return gridValue(record(0), x);
    }
    if (t >= ft_.last())
    {
        return gridValue(record(nt - 1), x);
    }

    const label k = interval(ft_, t);
    const scalar h = ft_[k+1] - ft_[k];
    const scalar s = (t - ft_[k])/h;

    const scalar f0 = gridValue(record(k), x);
    const scalar f1 = gridValue(record(k+1), x);

    if (!pchip_ || nt == 2)
    {
        return (1 - s)*f0 + s*f1;
    }

    // Slopes of pchip at the two ends of the interval
    const scalar d = (f1 - f0)/h;

    scalar m0, m1;

    if (k > 0)
    {
        const scalar hl = ft_[k] - ft_[k-1];
        const scalar dl = (f0 - gridValue(record(k-1), x))/hl;
        m0 = pchipInner(hl, h, dl, d);
    }
    else
    {
        const scalar hr = ft_[k+2] - ft_[k+1];
        const scalar dr = (gridValue(record(k+2), x) - f1)/hr;
        m0 = pchipEnd(h, hr, d, dr);
    }

    if (k + 2 < nt)
    {
        const scalar hr = ft_[k+2] - ft_[k+1];
        const scalar dr = (gridValue(record(k+2), x) - f1)/hr;
        m1 = pchipInner(h, hr, d, dr);
    }
    else
    {
        const scalar hl = ft_[k] - ft_[k-1];
        const scalar dl = (f0 - gridValue(record(k-1), x))/hl;
        m1 = pchipEnd(h, hl, d, dl);
    }

    const scalar s2 = s*s;
    const scalar s3 = s2*s;

    return
        (2*s3 - 3*s2 + 1)*f0 + (s3 - 2*s2 + s)*h*m0
      + (3*s2 - 2*s3)*f1 + (s3 - s2)*h*m1;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::bottomMotion::displacement
(
    const point& x,
    const scalar t
) const
{
    if (type_ == UPLIFT)
    {
        return amplitude_*upliftHistory(t)*upliftShape(x);
    }

    if (type_ == SLIDE)
    {
        const scalar cosTheta = Foam::cos(theta_);
        const scalar C = Foam::acosh(1/eps_);
        const scalar kb = 2*C/b_;

        // Horizontal position of the slide centre
        const point centre = centre0_ + slideDistance(t)*cosTheta*dir_;

        vector d = x - centre;
        d.z() = 0;

        // Along-slope and cross-slope coordinates
        const scalar xi = (d & dir_)/cosTheta;
        const scalar chi = mag(d - (d & dir_)*dir_);

        scalar shape = 1/Foam::cosh(kb*xi);

        if (w_ > 0)
        {
            const scalar kw = 2*C/w_;
            shape /= Foam::cosh(kw*chi);
        }

        const scalar thickness = T_*max(shape - eps_, 0)/(1 - eps_);

        // Thickness measured normal to the slope -> vertical
        return thickness/cosTheta;
    }

    if (type_ == FILE)
    {
        return fileDisplacement(x, t);
    }

    return 0;
}


Foam::tmp<Foam::scalarField> Foam::bottomMotion::displacement
(
    const vectorField& x,
    const scalar t
) const
{
    tmp<scalarField> tdz(new scalarField(x.size(), 0));
    scalarField& dz = tdz.ref();

    if (active())
    {
        forAll(x, i)
        {
            dz[i] = displacement(x[i], t);
        }
    }

    // Keep only the records around the present time
    if (type_ == FILE && ft_.size() > 4)
    {
        const label k = interval(ft_, t);
        releaseRecords(k - 1, k + 2);
    }

    return tdz;
}


// ************************************************************************* //
