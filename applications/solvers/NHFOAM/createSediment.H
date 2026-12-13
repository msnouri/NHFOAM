// Sediment transport and bed change (NHFOAMProperties: sediment)
//
// Suspended load: the volume concentration C is carried by the flow, settles
// at w_s and mixes with nu/Sc + nu_t/Sc_t,
//
//     dC/dt + div((u - w_s k) C) = div((nu/Sc + nu_t/Sc_t) grad C).
//
// No sediment passes the free surface. At the bed the pick-up E [m/s] enters
// the bottom cells and the deposition D = w_s C_b leaves them.
// Bedload: a transport rate q_b [m2/s] along the near-bed velocity.
// Bed: (1 - p) dz_b/dt = -div(q_b) + D - E, times morFac; the sigma mesh
// follows the bed (columns.setLineBottomZ).
//
//     sediment
//     {
//         d50         2e-4;        // grain diameter [m]
//         density     2650;        // of the grains [kg/m3] (rhoWater 1000)
//         porosity    0.4;
//         // settlingVelocity 0.02;   default: Soulsby (1997) from d50
//         // criticalShields  0.05;   default: Soulsby & Whitehouse (1997)
//         // ks          5e-4;        skin roughness, default 2.5 d50
//         // skinFriction depthAveraged;  van Rijn's u*' (default bottomCell),
//         //                  or efficiency (local stress, totalRoughness),
//         //                  or wave (the log law at the edge of the wave
//         //                  boundary layer; wavePeriod, waveAveraging 5,
//         //                  waveFrictionMax 0.3)
//         suspended   yes;
//         pickup      vanRijn;     // vanRijn (pick-up function, 1984,
//                                  // at pickupHeight) | reference (the
//                                  // flux w_s c_a of the reference
//                                  // concentration at referenceHeight,
//                                  // van Rijn 1984, 1986) | cohesive
//                                  // (erosionRate, tauCe, tauCd) | none
//         // beta        vanRijn;  mixing factor (default; betaMax), or 1
//         // mixingDamping none;   or vanRijn: damping by the suspension
//         // waveMixing  yes;      near-bed mixing of the waves (van Rijn
//         //                  2007) and the bottom cell with the load of
//         //                  its profile, for pickup reference
//         //                  (wavePeriod; waveMixingCoeff 0.018,
//         //                  waveMixingLayerMin 0.1, waveMixingLayerMax
//         //                  0.5 or waveMixingLayer, waveRoughness ks,
//         //                  waveMixingAmplitude rms or significant)
//         // referenceStress timeAveraged;  the reference concentration
//         //                  from the time-averaged effective stress of
//         //                  van Rijn (2007), with skinFriction wave
//         //                  (waveEfficiency 0.7/D*)
//         // settlingFlux exponential;  or scheme (div(phiC,C))
//         // nu          1e-6;     viscosity of the water (D*, w_s)
//         // shearStressDeviation 0;  [Pa] fluctuating skin stress
//         bedload     vanRijn;     // none | MPM | vanRijn | grass (A, m)
//         slopeFactor 1;           // q_b -= slopeFactor |q_b| grad z_b
//         bedloadScheme vanLeer;   // q_b on the faces (or upwind, Minmod)
//         bedChange   yes;
//         morFac      1;           // factor on the bed change
//         morStart    0;           // bed change from this time [s]
//         // reposeAngle 32;       avalanching above this slope [deg]
//         // erodibleRange (x0 x1); thickness 0.1;  loose bed in a range
//         // densityCoupling yes;  the suspension drives the flow
//     }

const bool sedimentOn(nhProperties.found("sediment"));
const dictionary sedDict(nhProperties.subOrEmptyDict("sediment"));

const scalar sedD50(sedDict.getOrDefault<scalar>("d50", 2e-4));
const scalar sedS
(
    sedDict.getOrDefault<scalar>("density", 2650)
   /sedDict.getOrDefault<scalar>("rhoWater", 1000)
);
const scalar sedRhoW(sedDict.getOrDefault<scalar>("rhoWater", 1000));
const scalar sedPor(sedDict.getOrDefault<scalar>("porosity", 0.4));
const scalar sedNu(sedDict.getOrDefault<scalar>("nu", 1e-6));
const scalar sedDstar
(
    sedD50*Foam::cbrt((sedS - 1)*gMag/sqr(sedNu))
);
const scalar sedWs
(
    sedDict.getOrDefault<scalar>
    (
        "settlingVelocity",
        sedNu/sedD50
       *(Foam::sqrt(sqr(10.36) + 1.049*pow3(sedDstar)) - 10.36)
    )
);
const scalar sedThetaCr
(
    sedDict.getOrDefault<scalar>
    (
        "criticalShields",
        0.30/(1 + 1.2*sedDstar) + 0.055*(1 - Foam::exp(-0.020*sedDstar))
    )
);
const scalar sedKs(sedDict.getOrDefault<scalar>("ks", 2.5*sedD50));
const scalar sedKsTotal
(
    sedDict.getOrDefault<scalar>
    (
        "totalRoughness",
        channelMixing ? chKs : (botKs > 0 ? botKs : sedKs)
    )
);

// Skin friction from the bottom cell (bottomCell: the log law at its
// centre with ks), from the depth-averaged velocity (depthAveraged:
// u*' = sqrt(g) u/C' with C' = 18 log10(12 D/ks), van Rijn 1984, which does
// not depend on the layers), or the local bed shear stress of the flow
// times the efficiency (C/C')^2 (efficiency: the log law at the bottom cell
// with the total roughness totalRoughness, C = 18 log10(12 D/k_tot); equal
// to depthAveraged in a uniform flow, it follows the near-bed velocity where
// the flow accelerates or slows down)
const word sedSkinName
(
    sedDict.getOrDefault<word>("skinFriction", "bottomCell")
);
const bool sedSkinDepthAveraged(sedSkinName == "depthAveraged");
const bool sedSkinEfficiency(sedSkinName == "efficiency");

// Skin friction under waves (wave). Under waves the boundary layer is
// millimetres thick, and the log law at the centre z1 of a bottom cell of
// centimetres has a third to a half of the skin friction. The option takes
// the log law at the edge of the wave boundary layer instead, the level
// z_d where it has the wave friction factor f_w,
//     2 [kappa/ln(30 z_d/ks)]^2 = f_w,   L_d = kappa sqrt(2/f_w),
// or at the cell centre where that is lower (L_d = min(L_1, L_d),
// L_1 = ln(30 z1/ks)), for the velocity at that level. The mean <u_b> of
// the velocity u_b of the bottom cell is brought down to it by the log law
// and the rest of u_b is kept, as in the flow above a wave boundary layer:
//     u_d = <u_b> L_d/L_1 + (u_b - <u_b>),   u*^2 = (kappa/L_d)^2 |u_d|^2,
// with the stress and the bedload along u_d. Without waves (u_b = <u_b>)
// this is the log law at the cell centre of bottomCell, without a mean it
// is f_w |u_b|^2/2, and a cell thinner than the boundary layer keeps the
// log law at its centre. f_w is the wave friction factor of Soulsby (1997)
// and Soulsby & Clarke (2005): the larger of the rough one
// 1.39 (A/z0)^-0.52 (z0 = ks/30) and the smooth one, 2 Re^-0.5 for
// Re = U_w A/nu up to 1.5e5 and 0.0521 Re^-0.187 above, at most
// waveFrictionMax, with A = U_w T/2 pi and T = wavePeriod. The mean <u_b>
// and the amplitude U_w = sqrt(2) times the rms of u_b - <u_b> are running
// values of each column over waveAveraging periods (from the start the mean
// over the time run so far), kept for restarts in the fields uBedMean and
// uBedVar and in sedWaveTime of the state. U_w is not taken below half of
// |u_b - <u_b>|, which a sinusoid never reaches, so that the first waves
// over still water do not meet the friction factor of a vanishing
// amplitude.
const bool sedSkinWave(sedSkinName == "wave");
const scalar sedWavePeriod(sedDict.getOrDefault<scalar>("wavePeriod", 0));
const scalar sedWaveAveraging
(
    sedDict.getOrDefault<scalar>("waveAveraging", 5)
);
const scalar sedWaveFwMax
(
    sedDict.getOrDefault<scalar>("waveFrictionMax", 0.3)
);
scalar sedWaveTime = nhState.getOrDefault<scalar>("sedWaveTime", 0);

// Wave friction factor for the amplitude Uw of the near-bed velocity
auto sedWaveFw = [&](const scalar Uw)
{
    if (Uw <= SMALL)
    {
        return scalar(0);
    }
    const scalar A = Uw*sedWavePeriod/constant::mathematical::twoPi;
    const scalar Re = Uw*A/sedNu;
    const scalar fRough = 1.39*Foam::pow(30*A/sedKs, -0.52);
    const scalar fSmooth =
        Re <= 1.5e5 ? 2/Foam::sqrt(Re) : 0.0521*Foam::pow(Re, -0.187);

    return min(max(fRough, fSmooth), sedWaveFwMax);
};

// Near-bed mixing of the waves (waveMixing). On a slip bed with layers of
// centimetres the turbulence of the bottom cell knows nothing of the wave
// boundary layer and of the vortices of ripples, which keep the sand in
// suspension in a layer above the bed. van Rijn (2007) describes that
// layer by a mixing coefficient that is constant over its thickness,
//     eps_w = 0.018 beta_w delta_s U_w,   z <= delta_s,
//     delta_s = 2 delta_w,   delta_w = 0.36 A (A/k_sw)^-0.25,
// with 0.1 m <= delta_s <= 0.5 m, beta_w = 1 + 2 (w_s/u*_w)^2 <= 1.5 and
// the combination sqrt(eps_c^2 + eps_w^2) with the mixing eps_c of the
// current, here the turbulent mixing of the model. U_w is the running
// amplitude of the velocity of the bottom cell (above), A = U_w T/2 pi,
// u*_w = sqrt(f_w/2) U_w and k_sw = waveRoughness (default ks). The limits
// are waveMixingLayerMin and waveMixingLayerMax, waveMixingLayer gives
// delta_s itself, and delta_s is not taken above half the depth. The
// factor of wave breaking and the mixing of the upper half of the depth
// of van Rijn's distribution are left to the turbulence of the model.
// van Rijn gives his coefficients for the peak orbital velocity of the
// significant wave height. waveMixingAmplitude significant takes twice
// the rms of the velocity of the bottom cell for U_w in the mixing, the
// amplitude that goes with the significant height of irregular waves;
// the default rms takes sqrt(2) rms, the amplitude of a regular wave.
//
// With waveMixing the bottom cell carries the load of the profile between
// the level a of the pick-up or of the reference concentration and its
// top (sediment.H), in place of the value of that profile at its centre:
// where the profile decays within the cell, the value at the centre times
// the height of the cell is not the load. In van Rijn's model the mixing
// acts above a reference level of 1 cm or more, with his reference
// concentration there (pickup reference with referenceHeight). The option
// needs the exponential fitting of the settling (settlingFlux
// exponential, the default).
const bool sedWaveMixing(sedDict.getOrDefault<Switch>("waveMixing", false));
const scalar sedWaveMixCoeff
(
    sedDict.getOrDefault<scalar>("waveMixingCoeff", 0.018)
);
const scalar sedWaveMixLayer
(
    sedDict.getOrDefault<scalar>("waveMixingLayer", 0)
);
const scalar sedWaveMixLayerMin
(
    sedDict.getOrDefault<scalar>("waveMixingLayerMin", 0.1)
);
const scalar sedWaveMixLayerMax
(
    sedDict.getOrDefault<scalar>("waveMixingLayerMax", 0.5)
);
const scalar sedWaveKs(sedDict.getOrDefault<scalar>("waveRoughness", sedKs));
const word sedWaveMixAmpName
(
    sedDict.getOrDefault<word>("waveMixingAmplitude", "rms")
);
const scalar sedWaveMixAmp
(
    sedWaveMixAmpName == "significant" ? Foam::sqrt(scalar(2)) : scalar(1)
);

// Reference concentration from the time-averaged effective bed shear stress
// (referenceStress timeAveraged, with skinFriction wave and pickup
// reference). The default takes T^1.5 of the skin friction of each time
// step. van Rijn (2007) takes the excess Shields number T of the
// time-averaged effective stress, the sum of a current part and the wave
// part mu_w tau_w. Here the current part is the log law of the running
// mean velocity of the bottom cell at its centre with ks (the skin friction
// of a steady flow), and the wave part is mu_w f_w U_w^2/4, the mean of
// f_w u^2/2 over a sinusoid of the running amplitude U_w (as in the
// near-bed mixing, sqrt(2) rms or 2 rms with waveMixingAmplitude
// significant), the 0.25 rho f_w U_w^2 of van Rijn's notes, with his
// friction factor
//     f_w = exp(-6 + 5.2 (A_w/k_sw)^-0.19),   A_w = U_w T/(2 pi),
// A_w the peak orbital excursion, k_sw = waveRoughness, at most
// waveFrictionMax, and the efficiency mu_w = waveEfficiency (default
// 0.7/D* between 0.14 and 0.35). His wave-current interaction factor of
// the current part is left out (1). T, and so T^1.5, is the same over the
// wave; the bedload keeps the skin friction of each time step.
const word sedRefStressName
(
    sedDict.getOrDefault<word>("referenceStress", "instantaneous")
);
const bool sedRefMean(sedRefStressName == "timeAveraged");
const scalar sedWaveEff
(
    sedDict.getOrDefault<scalar>
    (
        "waveEfficiency",
        min(max(0.7/sedDstar, scalar(0.14)), scalar(0.35))
    )
);

// Running mean and amplitude of the velocity of the bottom cells are kept
// for either option
const bool sedWaveStats(sedSkinWave || sedWaveMixing);

// Mixing coefficient of the sediment, eps_s = beta phi eps_f, from the
// turbulent part eps_f of the mixing (nu_t/Sc_t and the channel mixing).
// beta is vanRijn (default): 1 + 2 (w_s/u*)^2 up to betaMax with the
// friction velocity of the channel mixing (van Rijn 1984; 1 without the
// channel mixing), or a constant (van Rijn used 1 for his flume tests,
// 1986). phi is 1 or the damping by the suspension, mixingDamping
// vanRijn: 1 + (C/0.65)^0.8 - 2 (C/0.65)^0.4 (van Rijn 1984), at least 0.05
scalar sedBetaConst = 1;
bool sedBetaFormula = true;
if (sedDict.found("beta"))
{
    ITstream& betaIs = sedDict.lookup("beta");
    const token betaTok(betaIs);
    if (betaTok.isWord() && betaTok.wordToken() == "vanRijn")
    {
        sedBetaFormula = true;
    }
    else if (betaTok.isNumber() && betaTok.number() > 0)
    {
        sedBetaFormula = false;
        sedBetaConst = betaTok.number();
    }
    else
    {
        FatalIOErrorInFunction(sedDict)
            << "beta must be a positive number or vanRijn"
            << exit(FatalIOError);
    }
}
const bool sedBetaVanRijn(sedBetaFormula);
const scalar sedBetaMax(sedDict.getOrDefault<scalar>("betaMax", 1.5));
const word sedMixDampingName
(
    sedDict.getOrDefault<word>("mixingDamping", "none")
);
const bool sedMixDamping(sedMixDampingName == "vanRijn");

// Settling and mixing through the layer faces: exponential fitting
// (default; Allen & Southwell 1955, Il'in 1969), exact for the equilibrium
// profile between two cell centres whatever the layer thickness, or
// scheme: the settling interpolated with div(phiC,C) of fvSchemes
const word sedSettlingFlux
(
    sedDict.getOrDefault<word>("settlingFlux", "exponential")
);
const bool sedExpSettling(sedSettlingFlux == "exponential");
const bool sedSuspended(sedDict.getOrDefault<bool>("suspended", true));
const word sedPickup(sedDict.getOrDefault<word>("pickup", "vanRijn"));
const word sedBedload(sedDict.getOrDefault<word>("bedload", "none"));
const scalar sedRefHeight
(
    sedDict.getOrDefault<scalar>("referenceHeight", 0.01)
);
// Calibration factors on the pick-up (or reference concentration) and on
// the bedload
const scalar sedPickupFactor(sedDict.getOrDefault<scalar>("pickupFactor", 1));
const scalar sedBedloadFactor
(
    sedDict.getOrDefault<scalar>("bedloadFactor", 1)
);
const scalar sedPickupHeight
(
    sedDict.getOrDefault<scalar>("pickupHeight", 0)
);
const scalar sedCaMax(sedDict.getOrDefault<scalar>("maxReference", 0.05));

// Fluctuations of the skin shear stress (van Rijn 1986): the standard
// deviation [Pa] of a Gaussian about the mean stress, over which the
// pick-up and van Rijn's bedload are averaged (he took 0.4 times the mean
// stress of the approach flow, the same everywhere). 0: the mean alone
const scalar sedSigmaTau
(
    sedDict.getOrDefault<scalar>("shearStressDeviation", 0)
);

// Pick-up at high Shields numbers (van Rijn, Bisschop & van Rhee 2019): the
// pick-up function of van Rijn (1984) times f_D = 1/theta for theta > 1
const bool sedPickupDamping
(
    sedDict.getOrDefault<bool>("pickupDamping", false)
);

// Hindered settling (Richardson & Zaki 1954): w_s (1 - C)^n. The exponent
// follows from the particle Reynolds number unless hinderedExponent is given
const bool sedHindered(sedDict.getOrDefault<bool>("hinderedSettling", false));
const scalar sedHinderedExp
(
    sedDict.getOrDefault<scalar>
    (
        "hinderedExponent",
        [&]()
        {
            const scalar Rep = sedWs*sedD50/sedNu;
            return
                Rep < 0.2 ? 4.65
              : Rep < 1 ? 4.4*Foam::pow(Rep, -0.03)
              : Rep < 500 ? 4.4*Foam::pow(Rep, -0.1)
              : 2.4;
        }()
    )
);
const scalar sedErosionRate(sedDict.getOrDefault<scalar>("erosionRate", 0));
const scalar sedTauCe(sedDict.getOrDefault<scalar>("tauCe", 0.1));
const scalar sedTauCd(sedDict.getOrDefault<scalar>("tauCd", 0));
const scalar sedGrassA(sedDict.getOrDefault<scalar>("A", 0));
const scalar sedGrassM(sedDict.getOrDefault<scalar>("m", 3));
const string sedBedloadScheme
(
    sedDict.getOrDefault<string>("bedloadScheme", "vanLeer")
);
const scalar sedSlopeFactor(sedDict.getOrDefault<scalar>("slopeFactor", 1));
const bool sedBedChange(sedDict.getOrDefault<bool>("bedChange", true));
const scalar sedMorFac(sedDict.getOrDefault<scalar>("morFac", 1));
const scalar sedMorStart(sedDict.getOrDefault<scalar>("morStart", 0));
const scalar sedRepose
(
    Foam::tan(degToRad(sedDict.getOrDefault<scalar>("reposeAngle", 0)))
);
const scalar sedSc(sedDict.getOrDefault<scalar>("schmidt", 1));
const scalar sedSct(sedDict.getOrDefault<scalar>("turbulentSchmidt", 1));
const scalar sedDiffusivity
(
    sedDict.getOrDefault<scalar>("diffusivity", sedNu/sedSc)
);
const bool sedDensityCoupling
(
    sedDict.getOrDefault<bool>("densityCoupling", false)
);
const scalar sedThickness0(sedDict.getOrDefault<scalar>("thickness", GREAT));
const Pair<scalar> sedRangeX
(
    sedDict.getOrDefault<Pair<scalar>>
    (
        "erodibleRange",
        Pair<scalar>(-GREAT, GREAT)
    )
);

if (sedimentOn)
{
    if
    (
        sedPickup != "vanRijn" && sedPickup != "reference"
     && sedPickup != "cohesive" && sedPickup != "none"
    )
    {
        FatalIOErrorInFunction(sedDict)
            << "pickup " << sedPickup << " unknown; use vanRijn, reference,"
            << " cohesive or none" << exit(FatalIOError);
    }
    if
    (
        sedBedload != "none" && sedBedload != "MPM"
     && sedBedload != "vanRijn" && sedBedload != "grass"
    )
    {
        FatalIOErrorInFunction(sedDict)
            << "bedload " << sedBedload << " unknown; use none, MPM,"
            << " vanRijn or grass" << exit(FatalIOError);
    }
    if
    (
        sedSkinName != "bottomCell" && sedSkinName != "depthAveraged"
     && sedSkinName != "efficiency" && sedSkinName != "wave"
    )
    {
        FatalIOErrorInFunction(sedDict)
            << "skinFriction " << sedSkinName << " unknown; use bottomCell,"
            << " depthAveraged, efficiency or wave" << exit(FatalIOError);
    }
    if (sedWaveStats && (sedWavePeriod <= 0 || sedWaveAveraging <= 0))
    {
        FatalIOErrorInFunction(sedDict)
            << "skinFriction wave and waveMixing need wavePeriod [s] (the"
            << " period of the waves, the peak period of irregular ones)"
            << " and a positive waveAveraging" << exit(FatalIOError);
    }
    if
    (
        sedWaveMixing
     && (
            sedWaveMixCoeff < 0 || sedWaveMixLayer < 0 || sedWaveKs <= 0
         || sedWaveMixLayerMin < 0 || sedWaveMixLayerMax < sedWaveMixLayerMin
        )
    )
    {
        FatalIOErrorInFunction(sedDict)
            << "waveMixing needs waveMixingCoeff >= 0, waveRoughness > 0"
            << " and 0 <= waveMixingLayerMin <= waveMixingLayerMax (or a"
            << " waveMixingLayer >= 0)" << exit(FatalIOError);
    }
    if
    (
        sedWaveMixing
     && sedWaveMixAmpName != "rms" && sedWaveMixAmpName != "significant"
    )
    {
        FatalIOErrorInFunction(sedDict)
            << "waveMixingAmplitude " << sedWaveMixAmpName << " unknown; use"
            << " rms (sqrt(2) rms of the near-bed velocity, the amplitude"
            << " of a regular wave) or significant (2 rms, irregular waves)"
            << exit(FatalIOError);
    }
    if (sedRefStressName != "instantaneous" && !sedRefMean)
    {
        FatalIOErrorInFunction(sedDict)
            << "referenceStress " << sedRefStressName << " unknown; use"
            << " instantaneous (the skin friction of each time step) or"
            << " timeAveraged (van Rijn's time-averaged effective stress)"
            << exit(FatalIOError);
    }
    if (sedRefMean && (!sedSkinWave || sedPickup != "reference"))
    {
        FatalIOErrorInFunction(sedDict)
            << "referenceStress timeAveraged needs skinFriction wave (the"
            << " running mean and amplitude of the near-bed velocity) and"
            << " pickup reference" << exit(FatalIOError);
    }
    if (sedWaveMixing && !sedExpSettling)
    {
        FatalIOErrorInFunction(sedDict)
            << "waveMixing needs settlingFlux exponential (the default):"
            << " the load of the bottom cell and the flux to the cell"
            << " above rest on the profile between the two"
            << exit(FatalIOError);
    }
    if (sedWaveMixing && sedPickup == "vanRijn" && sedPickupHeight <= 0)
    {
        FatalIOErrorInFunction(sedDict)
            << "waveMixing needs the level of the pick-up function,"
            << " pickupHeight (for instance 2 d50): the bottom cell carries"
            << " the load of the profile above that level"
            << exit(FatalIOError);
    }
    if (sedMixDampingName != "none" && sedMixDampingName != "vanRijn")
    {
        FatalIOErrorInFunction(sedDict)
            << "mixingDamping " << sedMixDampingName << " unknown; use none"
            << " or vanRijn" << exit(FatalIOError);
    }
    if (sedSettlingFlux != "exponential" && sedSettlingFlux != "scheme")
    {
        FatalIOErrorInFunction(sedDict)
            << "settlingFlux " << sedSettlingFlux << " unknown; use"
            << " exponential or scheme" << exit(FatalIOError);
    }
    if (sedBetaVanRijn && !channelMixing && sedDict.found("beta"))
    {
        WarningInFunction
            << "beta vanRijn needs channelMixing for the friction velocity;"
            << " beta is 1" << endl;
    }
    if (sedBedChange && bedMotion.active())
    {
        FatalIOErrorInFunction(sedDict)
            << "bedChange cannot be combined with bottomMotion"
            << exit(FatalIOError);
    }
    if (sedBedChange && !moveMesh)
    {
        FatalIOErrorInFunction(sedDict)
            << "bedChange needs a moving mesh" << exit(FatalIOError);
    }

    Info<< "Sediment: d50 " << sedD50 << " m, s " << sedS << ", D* "
        << sedDstar << ", settling velocity " << sedWs
        << " m/s, critical Shields number " << sedThetaCr << nl
        << "    suspended load " << (sedSuspended ? sedPickup : word("off"))
        << ", bedload " << sedBedload << ", bed change "
        << (sedBedChange ? "on" : "off") << ", morFac " << sedMorFac
        << nl << "    mixing factor beta "
        << (sedBetaVanRijn ? word("vanRijn") : Foam::name(sedBetaConst))
        << ", damping " << sedMixDampingName << ", settling flux "
        << sedSettlingFlux << nl << "    skin friction " << sedSkinName
        << ", deviation of the skin stress " << sedSigmaTau << " Pa" << nl;
    if (sedSkinWave)
    {
        Info<< "    wave friction factor with the period " << sedWavePeriod
            << " s, running values over " << sedWaveAveraging
            << " periods, at most " << sedWaveFwMax << nl;
    }
    if (sedWaveMixing)
    {
        Info<< "    near-bed mixing of the waves, coefficient "
            << sedWaveMixCoeff << ", layer ";
        if (sedWaveMixLayer > 0)
        {
            Info<< sedWaveMixLayer << " m";
        }
        else
        {
            Info<< "of twice the wave boundary layer (roughness "
                << sedWaveKs << " m) within " << sedWaveMixLayerMin
                << " and " << sedWaveMixLayerMax << " m";
        }
        Info<< ", wave period " << sedWavePeriod << " s, amplitude "
            << (sedWaveMixAmp > 1 ? "2 rms (significant)" : "sqrt(2) rms")
            << nl;
    }
    if (sedRefMean)
    {
        Info<< "    reference concentration from the time-averaged"
            << " effective stress (van Rijn 2007), wave efficiency "
            << sedWaveEff << ", wave roughness " << sedWaveKs << " m"
            << nl;
        if (sedSuspended && sedPickup == "vanRijn")
        {
            WarningInFunction
                << "waveMixing with the pick-up function at pickupHeight:"
                << " the near-bed mixing of van Rijn (2007) acts above a"
                << " reference level of 1 cm or more, with his reference"
                << " concentration there (pickup reference), and a mixing"
                << " that stays constant down to a level of grains carries"
                << " several times that load" << endl;
        }
    }
    Info<< endl;
}

// Concentration (0/C is optional: zero with zero-gradient boundaries)
autoPtr<volScalarField> CPtr;

if (sedimentOn && sedSuspended)
{
    CPtr.reset
    (
        new volScalarField
        (
            IOobject
            (
                "C",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar(dimless, Zero),
            zeroGradientFvPatchScalarField::typeName
        )
    );
}

// Cumulative bed change of each column (in all its cells), for output and
// restarts
volScalarField bedChange
(
    IOobject
    (
        "bedChange",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        sedimentOn ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar(dimLength, Zero),
    zeroGradientFvPatchScalarField::typeName
);

// Bedload transport rate (bottom cells) and Shields number of the skin
// friction, for output
volVectorField qBed
(
    IOobject
    (
        "qBed",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        (sedimentOn && sedBedload != "none")
      ? IOobject::AUTO_WRITE
      : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector(sqr(dimLength)/dimTime, Zero),
    zeroGradientFvPatchVectorField::typeName
);

volScalarField shieldsNumber
(
    IOobject
    (
        "shields",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        sedimentOn ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar(dimless, Zero),
    zeroGradientFvPatchScalarField::typeName
);

// Running mean and variance of the velocity of the bottom cells, for the
// skin friction and the near-bed mixing under waves (skinFriction wave,
// waveMixing) and their restarts
volVectorField uBedMean
(
    IOobject
    (
        "uBedMean",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        (sedimentOn && sedWaveStats)
      ? IOobject::AUTO_WRITE
      : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector(dimVelocity, Zero),
    zeroGradientFvPatchVectorField::typeName
);

volScalarField uBedVar
(
    IOobject
    (
        "uBedVar",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        (sedimentOn && sedWaveStats)
      ? IOobject::AUTO_WRITE
      : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar(sqr(dimVelocity), Zero),
    zeroGradientFvPatchScalarField::typeName
);

// Plan width of the vertical faces (the columns are vertical prisms, so
// this does not change with the mesh motion), zero for the layer faces
surfaceScalarField sedPlanWidth
(
    IOobject("sedPlanWidth", runTime.timeName(), mesh),
    mesh,
    dimensionedScalar(dimLength, Zero)
);

// Bed elevation of the columns at the start, bed change per column and
// loose sediment left above the rigid floor
scalarField sedZb0(columns.nColumns(), 0);
scalarField sedThick(columns.nColumns(), GREAT);
scalar sedEroded = 0, sedDeposited = 0;

// The bed stays where it is in the columns at open boundaries (patches
// with a prescribed velocity, or those listed in fixedBedPatches)
boolList sedFixedCol(columns.nColumns(), false);

if (sedimentOn)
{
    const pointField& pts = mesh.points();
    const faceList& fcs = mesh.faces();
    const vectorField& Sf = mesh.faceAreas();

    auto planWidth = [&](const label facei)
    {
        if (mag(Sf[facei].z()) > 1e-6*mag(Sf[facei]))
        {
            return scalar(0);
        }
        const face& f = fcs[facei];
        scalar w2 = 0;
        forAll(f, i)
        {
            for (label j = i + 1; j < f.size(); ++j)
            {
                const vector d(pts[f[i]] - pts[f[j]]);
                w2 = max(w2, sqr(d.x()) + sqr(d.y()));
            }
        }
        return Foam::sqrt(w2);
    };

    forAll(sedPlanWidth, facei)
    {
        sedPlanWidth[facei] = planWidth(facei);
    }
    forAll(sedPlanWidth.boundaryField(), patchi)
    {
        fvsPatchScalarField& pw = sedPlanWidth.boundaryFieldRef()[patchi];
        const label start = mesh.boundary()[patchi].start();
        forAll(pw, i)
        {
            pw[i] = planWidth(start + i);
        }
    }

    const labelList& cellCol = columns.cellColumn();
    forAll(cellCol, celli)
    {
        sedZb0[cellCol[celli]] =
            columns.columnBottomZ()[cellCol[celli]] - bedChange[celli];
    }

    const wordRes fixedNames
    (
        sedDict.getOrDefault<wordRes>("fixedBedPatches", wordRes())
    );
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        if
        (
            patchi == columns.bottomPatchID()
         || patchi == columns.surfacePatchID()
        )
        {
            continue;
        }
        const bool fixedBed =
            sedDict.found("fixedBedPatches")
          ? fixedNames.match(p.name())
          : bool(isA<fixedValueFvPatchVectorField>(U.boundaryField()[patchi]));

        if (fixedBed)
        {
            for (const label c : p.faceCells())
            {
                sedFixedCol[cellCol[c]] = true;
            }
        }
    }

    const vectorField& cc = columns.columnCentre();
    forAll(sedThick, coli)
    {
        const bool loose =
            cc[coli].x() >= sedRangeX.first()
         && cc[coli].x() <= sedRangeX.second();
        const scalar thick0 = loose ? sedThickness0 : 0;
        sedThick[coli] =
            thick0 >= GREAT
          ? GREAT
          : max(thick0 + columns.columnBottomZ()[coli] - sedZb0[coli], 0);
    }
}
