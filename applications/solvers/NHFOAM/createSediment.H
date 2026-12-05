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
//         //                  or efficiency (local stress, totalRoughness)
//         suspended   yes;
//         pickup      vanRijn;     // vanRijn (pick-up function, 1984,
//                                  // at pickupHeight) | reference (the
//                                  // flux w_s c_a of the reference
//                                  // concentration at referenceHeight,
//                                  // van Rijn 1984, 1986) | cohesive
//                                  // (erosionRate, tauCe, tauCd) | none
//         // beta        vanRijn;  mixing factor (default; betaMax), or 1
//         // mixingDamping none;   or vanRijn: damping by the suspension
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
     && sedSkinName != "efficiency"
    )
    {
        FatalIOErrorInFunction(sedDict)
            << "skinFriction " << sedSkinName << " unknown; use bottomCell,"
            << " depthAveraged or efficiency" << exit(FatalIOError);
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
        << ", deviation of the skin stress " << sedSigmaTau << " Pa" << nl
        << endl;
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
