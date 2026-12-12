Info<< "Reading NHFOAMProperties\n" << endl;

IOdictionary nhProperties
(
    IOobject
    (
        "NHFOAMProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

#include "readGravitationalAcceleration.H"

const dimensionedScalar magg(mag(g));
const scalar gMag = magg.value();

if (gMag < SMALL || (g.value() & vector(0, 0, -1)) < 0.9999*gMag)
{
    FatalErrorInFunction
        << "Gravity must point in the -z direction, g = " << g.value()
        << exit(FatalError);
}

// Column structure of the sigma mesh
sigmaColumns columns(mesh, nhProperties);

const label surfaceID = columns.surfacePatchID();

// Wetting and drying (NHFOAMProperties/wettingDrying; off if absent)
wettingDrying wetDry(mesh, columns, nhProperties);

// Smallest water depth used to place the mesh points: the film of the dry
// columns with wetting and drying
const scalar minDepth
(
    wetDry.active()
  ? wetDry.minDepth()
  : nhProperties.getOrDefault<scalar>("minDepth", 1e-4)
);


Info<< "Reading field eta\n" << endl;

volScalarField eta
(
    IOobject
    (
        "eta",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

// Free-surface elevation per water column (the value of the surface cell);
// dry columns get the film
scalarField etaCol(columns.columnValues(eta.primitiveField()));
wetDry.initialise(etaCol);

// Time levels and coefficients of the free-surface time integration
scalarField etaN(etaCol);       // eta at time level n
scalarField etaNm1(etaCol);     // eta at time level n-1
scalarField etaHat(etaCol);     // history part of the time derivative
scalarField etaPred(etaCol);    // extrapolated eta used to place the mesh
scalar aEff = runTime.deltaTValue();   // dt/coefficient of eta^{n+1}
label nEtaLevels = 0;

columns.setCellValues(etaCol, eta.primitiveFieldRef());
eta.correctBoundaryConditions();

// Restart state, written with the fields (endTimeStep.H): the number of
// time levels of eta and the averaging time in uniform/NHFOAMState, eta of
// the previous level (etaOld), the face velocities of the last two levels
// (Uf, UfN), the surface pressure unknowns (pSurf), and the breaking flags
// and ages.  With it a restart continues as if the run had not stopped
// (bitwise with binary output); without it the run starts afresh: Euler
// first step, mesh placed on eta.
IOdictionary nhState
(
    IOobject
    (
        "NHFOAMState",
        runTime.timeName(),
        "uniform",
        runTime,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE,
        false
    )
);
const bool restartState(nhState.found("nEtaLevels"));

volScalarField etaOld
(
    IOobject
    (
        "etaOld",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    eta
);

if (restartState)
{
    nEtaLevels = nhState.get<label>("nEtaLevels");
    etaN = columns.columnValues(etaOld.primitiveField());

    Info<< "Restart with the saved state: " << nEtaLevels
        << " time levels, eta of the previous level and the face"
        << " velocities read; the mesh is kept\n" << endl;
}


// Move the mesh with the free surface (false: fixed mesh, for linear
// small-amplitude studies only)
const bool moveMesh(nhProperties.getOrDefault<bool>("moveMesh", true));

// Prescribed bottom motion (uplift, solid slide)
bottomMotion bedMotion(nhProperties);

if (bedMotion.active())
{
    if (!moveMesh)
    {
        FatalErrorInFunction
            << "bottomMotion needs a moving mesh (moveMesh true)"
            << exit(FatalError);
    }

    // On a restart the mesh holds the displaced bottom: recover the
    // reference bottom of the displacement
    if (restartState)
    {
        columns.setLineBottomZ0
        (
            columns.lineBottomZ0()
          - bedMotion.displacement(columns.lineCentre(), runTime.value())
        );
    }

    columns.setLineBottomZ
    (
        columns.lineBottomZ0()
      + bedMotion.displacement(columns.lineCentre(), runTime.value())
    );
}

// Place the mesh on the initial free surface (and bottom); a restart keeps
// the mesh it was written with
if (moveMesh && !restartState)
{
    tmp<pointField> tnewPoints(columns.newPoints(etaCol, minDepth));

    const scalar maxShift =
        gMax(mag(tnewPoints() - mesh.points())());

    if (maxShift > SMALL)
    {
        Info<< "Moving the sigma mesh onto the initial free surface"
            << " (largest point shift " << maxShift << " m)\n" << endl;

        mesh.movePoints(tnewPoints());
        columns.updateGeometry();
    }
}


// Free-surface time integration: follows the ddt scheme of U
//     backward         BDF2
//     nhCrankNicolson  d(eta)/dt^{n+1} = (1 + psi)(eta^{n+1} - eta^n)/dt
//                                      - psi d(eta)/dt^n   (psi = 1: the
//                      trapezoidal rule, which does not damp linear waves)
//     Euler
bool bdf2 = false;
bool crankNicolson = false;
scalar cnPsi = 1;
{
    ITstream& is = mesh.ddtScheme("ddt(U)");
    const word ddtName(is);

    if (ddtName == "CrankNicolson")
    {
        FatalIOErrorInFunction(mesh.schemesDict())
            << "Use nhCrankNicolson in place of CrankNicolson for ddt(U):"
            << " e.g. 'default nhCrankNicolson 1 1;'." << nl
            << "    OpenFOAM's scheme does not take the coefficient of the"
            << " ddt flux correction, and in v1912 it evaluates the rates of"
            << " the last time level again in every pressure corrector"
            << " (nhCrankNicolsonDdtScheme.H)."
            << exit(FatalIOError);
    }

    if (ddtName == "nhCrankNicolson")
    {
        crankNicolson = true;

        token t(is);
        if (!t.isNumber())
        {
            FatalIOErrorInFunction(mesh.schemesDict())
                << "The off-centring coefficient of " << ddtName
                << " for ddt(U) has to be a number (0 to 1)"
                << exit(FatalIOError);
        }
        cnPsi = t.number();
    }

    // Optional coefficient of the ddt flux correction (ddtPhiCoeff)
    scalar ddtPhiCoeff = -1;
    if (is.good() && !is.eof())
    {
        is >> ddtPhiCoeff;
    }

    if (ddtName == "backward")
    {
        bdf2 = true;
    }
    else if (!crankNicolson && ddtName != "Euler")
    {
        WarningInFunction
            << "ddt scheme " << ddtName << " is not supported for the free"
            << " surface: using Euler for eta (use Euler, backward or"
            << " nhCrankNicolson)" << endl;
    }

    if (ddtPhiCoeff < 0)
    {
        WarningInFunction
            << "No ddtPhiCoeff given for ddt(U): OpenFOAM then limits the"
            << " ddt flux correction, which damps waves noticeably." << nl
            << "    Use e.g. 'default backward 1;' or 'default"
            << " nhCrankNicolson 1 1;' in ddtSchemes." << endl;
    }

    Info<< "Free-surface time integration: ";
    if (crankNicolson)
    {
        Info<< "Crank-Nicolson, off-centring " << cnPsi;
    }
    else
    {
        Info<< (bdf2 ? "backward (BDF2)" : "Euler");
    }
    Info<< nl << endl;
}

// Second order in time (flux extrapolation, moveSigmaMesh.H)
const bool secondOrderTime(bdf2 || crankNicolson);

// d(eta)/dt at time level n (Crank-Nicolson), written with the fields for
// the restart
scalarField etaDot(columns.nColumns(), 0);
autoPtr<volScalarField> etaDotPtr;

if (crankNicolson)
{
    etaDotPtr.reset
    (
        new volScalarField
        (
            IOobject
            (
                "etaDot",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar(dimVelocity, Zero)
        )
    );

    if (restartState)
    {
        etaDot = columns.columnValues(etaDotPtr().primitiveField());
    }
}


Info<< "Reading field p_rgh\n" << endl;

volScalarField p_rgh
(
    IOobject
    (
        "p_rgh",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

if (!isA<mixedFvPatchScalarField>(p_rgh.boundaryField()[surfaceID]))
{
    FatalErrorInFunction
        << "p_rgh must use the 'mixed' condition on the free-surface patch "
        << mesh.boundaryMesh()[surfaceID].name() << " (its coefficients are"
        << " set by the solver)" << exit(FatalError);
}

mesh.setFluxRequired(p_rgh.name());


Info<< "Reading field U\n" << endl;

volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);


Info<< "Calculating face flux field phi\n" << endl;

surfaceScalarField phi
(
    IOobject
    (
        "phi",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    fvc::flux(U)
);

// Face velocity, used to rebuild the flux after the mesh has moved
surfaceVectorField Uf
(
    IOobject
    (
        "Uf",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    fvc::interpolate(U)()
);

// Face velocities of the last two time levels, n and n-1: the convecting
// flux of the first outer corrector is extrapolated from them
// (fluxExtrapolation)
surfaceVectorField UfN
(
    IOobject
    (
        "UfN",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    Uf
);
surfaceVectorField UfNm1("UfNm1", UfN);


singlePhaseTransportModel laminarTransport(U, phi);

autoPtr<incompressible::turbulenceModel> turbulence
(
    incompressible::turbulenceModel::New(U, phi, laminarTransport)
);

#include "createMRF.H"
#include "createFvOptions.H"


// Derived pressures (kinematic, m2/s2)
//   q: non-hydrostatic part, p: total pressure p/rho
volScalarField q
(
    IOobject
    (
        "q",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    p_rgh - magg*eta
);

volScalarField p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    p_rgh + (g & mesh.C())
);


// Sponge and wave-making zones
forcingZones zones(nhProperties, gMag);

volScalarField::Internal zoneSigma
(
    IOobject
    (
        "zoneSigma",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless/dimTime, 0)
);

volVectorField::Internal zoneSigmaU
(
    IOobject
    (
        "zoneSigmaU",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("zero", dimVelocity/dimTime, Zero)
);

scalarField colSigma(columns.nColumns(), 0);
scalarField colSigmaEta(columns.nColumns(), 0);

// Water volume at the start (changes only through relaxation zones)
const scalar volume0 =
    gSum(columns.columnArea()*(etaCol - columns.columnBottomZ()));


// Wave breaking (updateBreaking.H)
//     breaking
//     {
//         model       HFA;    // none | HFA | eddyViscosity | hybrid
//         onset       etaT;   // etaT | kinematic | slope (front steeper
//                             //   than slopeOn 0.3: steepness-limited
//                             //   breaking in deep water or on a current)
//         alpha       0.6;    // onset: d(eta)/dt > alpha sqrt(g D); default
//                             //   with persistence wave 0.6, 0.5 with two
//                             //   layers, 0.35 with one; otherwise 0.6,
//                             //   0.4 with one layer
//         Bkin        0.85;   // kinematic onset: u_s.n > Bkin C, crest
//         crestSlope  0.01;   //   speed C from the front faces steeper
//                             //   than crestSlope (updateBreaking.H)
//         currentFrame no;    //   yes: both in the frame of the depth-
//                             //   averaged velocity (waves on a current)
//         beta        0.3;    // persistence: d(eta)/dt > beta sqrt(g D)
//         viscosity   depth;  // eddy viscosity of the models
//                             //   eddyViscosity and hybrid: depth
//                             //   (default; nu_b = nufac D^2 |S_h|, the
//                             //   mixing length of SWASH's BREAK command)
//                             //   or kennedy (nu_b = B delta^2 D d(eta)/dt)
//         nufac       1;      // depth: factor
//         nuLimit     1;      // cap of nu_b (either viscosity), in units
//                             //   of the stability limit of an explicit
//                             //   scheme, 1/(2 dt sum(1/dx_i^2)), which
//                             //   SWASH applies: 1 is SWASH's cap (default
//                             //   with depth), 0 none (default with kennedy)
//         explicitLimit no;   //   yes: the same as nuLimit 1
//         nuMax       0;      // cap of nu_b [m2/s]; 0 none
//         persistence wave;   // (default) threshold: a breaking column stops
//                             //   below beta sqrt(g D); crest: it stops
//                             //   when the surface no longer rises (the
//                             //   crest has passed), and beta only lets
//                             //   neighbours join; wave: it stays
//                             //   breaking through the whole wave and
//                             //   stops at the crest of a wave whose front
//                             //   stayed below beta sqrt(g D)
//         betaFinal   0.15;   // optional: persistence threshold falling
//         Tstar       5;      //   from beta to betaFinal over the breaking
//                             //   age T* = Tstar sqrt(D/g)
//         delta       1.2;    // eddy viscosity mixing length
//         verticalMixing 0;   // eddy viscosity between the layers: a
//                             // fraction of nu_b, or yes (1) / no (0)
//         verticalViscosity 0;// eddy viscosity between the layers of the
//                             // breaking columns, nu_v = M D sqrt(g D)
//                             // with M this value (surf-zone turbulence;
//                             // 0.01 in models of the undertow,
//                             // Svendsen & Putrevu 1990), grown over the
//                             // age of the breaking front (below)
//         rollerStress 0;     // R: the momentum a breaking front loses is
//                             // given to the water above the trough (the
//                             // roller) and taken from the column,
//                             // tau/rho = R 3/4 g a^2 d(eta)/dt/(D c)
//                             // during the rise, a the rise since the
//                             // trough (R = 1 the bore's loss
//                             // g H^3/(4 D c); README 6.32)
//         rollerFlux  0;      // A: the mass flux of the roller, which the
//                             // hydrostatic front does not carry. A
//                             // rising breaking front lets A H^2 of
//                             // roller pass per wave (0.9, Svendsen
//                             // 1984a); its running mean is carried by
//                             // the surface layer and the column
//                             // returns it (README 6.34)
//         rollerTime  50;     // running mean of the roller flux over
//                             // rollerTime sqrt(D/g)
//         rollerMomentum 0;   // with rollerFlux: the momentum flux of
//                             // the roller relative to the water under
//                             // it, delta (c - u)^2 (Schaffer et al.
//                             // 1993), times rollerMomentum
//         rollerMomentumForm front;  // front: u under the rising fronts;
//                             // mean: Q (c - Ubar), the roller term
//                             // rho c^2 A/L of Svendsen (1984a)
// verticalViscosity, rollerStress and rollerFlux grow with the age a_f of
// the breaking front, the time since the wave over the column started to
// break, as min(a_f/T*, 1) with T* = Tstar sqrt(D/g): the turbulence that
// breaking leaves below the trough builds up over the transition region
//         hydrostaticFactor 1000;
//     }
// A column starts breaking at the onset criterion and keeps breaking while
// d(eta)/dt stays above the persistence threshold; a neighbouring column
// joins (with the breaker's age) while d(eta)/dt > beta sqrt(g D).
//   HFA            hydrostatic front approximation (Smit et al. 2013): in
//                  breaking columns the non-hydrostatic pressure is
//                  suppressed by coupling the cells of the column (and the
//                  surface face) with a large vertical mobility in the
//                  pressure equation, so p_rgh stays uniform in the vertical
//                  and the fluxes through the layer faces follow from
//                  continuity.
//   eddyViscosity  breaking eddy viscosity after Kennedy et al. (2000),
//                  nu_b = B delta^2 D d(eta)/dt in the breaking columns,
//                  B = min(max(d(eta)/dt/eta_t* - 1, 0), 1) with eta_t* the
//                  persistence threshold, as momentum diffusion through the
//                  side faces (and the layer faces with verticalMixing); the
//                  non-hydrostatic pressure is kept.
//   hybrid         both.
const dictionary breakingDict(nhProperties.subOrEmptyDict("breaking"));
const word breakingModel
(
    breakingDict.getOrDefault<word>("model", "none")
);

if
(
    breakingModel != "none" && breakingModel != "HFA"
 && breakingModel != "eddyViscosity" && breakingModel != "hybrid"
)
{
    FatalIOErrorInFunction(nhProperties)
        << "Unknown breaking model " << breakingModel
        << ". Valid: none HFA eddyViscosity hybrid" << exit(FatalIOError);
}

const bool breakingOn(breakingModel != "none");
const bool hfa(breakingModel == "HFA" || breakingModel == "hybrid");
const bool breakingVisc
(
    breakingModel == "eddyViscosity" || breakingModel == "hybrid"
);

const word breakingOnset
(
    breakingDict.getOrDefault<word>("onset", "etaT")
);

if
(
    breakingOnset != "etaT" && breakingOnset != "kinematic"
 && breakingOnset != "slope"
)
{
    FatalIOErrorInFunction(nhProperties)
        << "Unknown breaking onset " << breakingOnset
        << ". Valid: etaT kinematic slope" << exit(FatalIOError);
}

const bool kinematicOnset(breakingOnset == "kinematic");
const bool slopeOnset(breakingOnset == "slope");
const scalar brkSlopeOn(breakingDict.getOrDefault<scalar>("slopeOn", 0.3));
// Onset: 0.6 (Smit et al. 2013) with persistence threshold or crest, 0.4
// with a single layer (README 6.17).  With persistence wave a wave starts
// breaking where its own front meets the onset (newWave): 0.6 with three
// layers and 0.5 with two put the breaking point of Ting & Kirby's
// (on the measured bed) and of Hansen & Svendsen's spilling breakers where
// it was measured.  With one layer those need 0.5, the irregular waves of
// the three flume tests 0.35, which is kept (README 6.27, 6.31)
label brkLayers = 0;
forAll(columns.columnCells(), coli)
{
    brkLayers = max(brkLayers, columns.columnCells()[coli].size());
}
reduce(brkLayers, maxOp<label>());
// With more layers the fronts steepen further before they break: the
// model with ten layers follows the shoaling of steady (stream-function)
// waves and its fronts reach 0.6 sqrt(g D) 0.5 to 0.8 m before the
// measured breaking point of Ting & Kirby.  The default with persistence
// wave therefore grows with the layers, 0.7 with five and 1.0 with ten or
// more, which puts the onset at the measured breaking point on both beaches
// (README 6.38; values between 5 and 10 layers interpolated)
const scalar hfaAlpha
(
    breakingDict.getOrDefault<scalar>
    (
        "alpha",
        (
            breakingDict.getOrDefault<word>("persistence", "wave") == "wave"
         && breakingDict.getOrDefault<bool>("newWave", true)
        )
      ? (
            brkLayers == 1 ? 0.35
          : brkLayers == 2 ? 0.5
          : brkLayers <= 5 ? 0.6 + 0.05*(brkLayers - 3)
          : min(0.7 + 0.06*(brkLayers - 5), 1.0)
        )
      : (brkLayers == 1 ? 0.4 : 0.6)
    )
);
const scalar brkBkin(breakingDict.getOrDefault<scalar>("Bkin", 0.85));
const bool brkCurrentFrame
(
    breakingDict.getOrDefault<bool>("currentFrame", false)
);
const scalar brkCrestSlope
(
    breakingDict.getOrDefault<scalar>("crestSlope", 0.01)
);
const scalar hfaBeta(breakingDict.getOrDefault<scalar>("beta", 0.3));
const word brkPersistence
(
    breakingDict.getOrDefault<word>("persistence", "wave")
);

if
(
    brkPersistence != "threshold"
 && brkPersistence != "crest"
 && brkPersistence != "wave"
)
{
    FatalIOErrorInFunction(nhProperties)
        << "Unknown breaking persistence " << brkPersistence
        << ". Valid: threshold crest wave" << exit(FatalIOError);
}

const bool brkToCrest(brkPersistence == "crest");
// wave: a breaking column stays so through the whole wave and is released
// at the crest of a wave whose front stayed below beta sqrt(g D)
const bool brkWholeWave(brkPersistence == "wave");
const scalar brkRise(breakingDict.getOrDefault<scalar>("riseFraction", 0.5));
// newWave: a wave that arrives at breaking columns from columns that are
// not breaking has to meet the onset itself (updateBreaking.H); no: the
// rules before README 6.27, with which the seaward edge of a breaking
// region moved one column seawards with every wave
const bool brkNewWave(breakingDict.getOrDefault<bool>("newWave", true));
// hydrostaticDelay: the rising front of a breaker younger than
// hydrostaticDelay sqrt(D/g) keeps the non-hydrostatic pressure (phase 2
// columns); the columns behind the crest turn hydrostatic at once.  0: the
// whole breaking region is hydrostatic (README 6.39)
const scalar brkHydroDelay
(
    breakingDict.getOrDefault<scalar>("hydrostaticDelay", 0)
);
const bool brkAgeing(breakingDict.found("betaFinal"));
const scalar brkBetaFinal
(
    breakingDict.getOrDefault<scalar>("betaFinal", hfaBeta)
);
const scalar brkTstar(breakingDict.getOrDefault<scalar>("Tstar", 5));
const scalar brkDelta(breakingDict.getOrDefault<scalar>("delta", 1.2));
// Eddy viscosity of steepening fronts before the onset, from
// d(eta)/dt > alphaVisc sqrt(g D) (0: none)
const scalar brkAlphaVisc
(
    breakingDict.getOrDefault<scalar>("alphaVisc", 0)
);

// Breaking eddy viscosity: Kennedy et al. (2000), or the mixing length of
// SWASH's BREAK command, nu_b = nufac D^2 |S_h| in the breaking columns
const word brkViscosity
(
    breakingDict.getOrDefault<word>("viscosity", "depth")
);

if (brkViscosity != "kennedy" && brkViscosity != "depth")
{
    FatalIOErrorInFunction(nhProperties)
        << "Unknown breaking viscosity " << brkViscosity
        << ". Valid: kennedy depth" << exit(FatalIOError);
}

const bool brkDepthVisc(brkViscosity == "depth");
const scalar brkNuFac(breakingDict.getOrDefault<scalar>("nufac", 1));
// Caps of nu_b.  nuLimit: in units of the stability limit of an explicit
// scheme, 1/(2 dt sum(1/dx_i^2)), which SWASH applies to its breaking
// viscosity: 1 by default with viscosity depth (as SWASH), 0 (no cap) with
// viscosity kennedy; explicitLimit yes/no is nuLimit 1/0.  nuMax: in m2/s
const scalar brkNuLimit
(
    breakingDict.getOrDefault<scalar>
    (
        "nuLimit",
        breakingDict.getOrDefault<bool>("explicitLimit", brkDepthVisc)
      ? 1 : 0
    )
);
const scalar brkNuMax(breakingDict.getOrDefault<scalar>("nuMax", 0));
if (brkNuLimit < 0 || brkNuMax < 0)
{
    FatalIOErrorInFunction(nhProperties)
        << "nuLimit and nuMax of breaking must not be negative"
        << exit(FatalIOError);
}
// verticalMixing: fraction of nu_b on the layer faces (yes = 1, no = 0)
scalar brkVertical = 0;
if (breakingDict.found("verticalMixing"))
{
    ITstream& is = breakingDict.lookup("verticalMixing");
    const token t(is);

    if (t.isNumber())
    {
        brkVertical = t.number();
    }
    else if (t.isWord())
    {
        brkVertical = (Switch(t.wordToken()) ? 1 : 0);
    }
    else
    {
        FatalIOErrorInFunction(breakingDict)
            << "verticalMixing: a switch (yes/no) or a fraction expected"
            << exit(FatalIOError);
    }
}
// verticalViscosity: nu_v = M D sqrt(g D) on the layer faces of the
// breaking columns, the eddy viscosity of the turbulence that breaking
// leaves in the water column (M of order 0.01 in models of the
// cross-shore circulation, Svendsen & Putrevu 1990; README 6.31)
const scalar brkVertM
(
    breakingDict.getOrDefault<scalar>("verticalViscosity", 0)
);
if (brkVertM < 0)
{
    FatalIOErrorInFunction(breakingDict)
        << "verticalViscosity must not be negative" << exit(FatalIOError);
}
// rollerStress: in a breaking front the momentum the wave loses goes to
// the water above the trough, the roller of the undertow models (Svendsen
// 1984b; its shear stress D_b/c, Deigaard & Fredsoe 1989), and is taken
// from the column as a whole, which leaves the depth-integrated momentum
// as it was.  During the rise of a breaking front
//     tau/rho = R 3/4 g a^2 d(eta)/dt/(D c),  c = sqrt(g D),
// a the rise of the surface since the last trough: over the passage of a
// bore of height H this adds up to g H^3/(4 D c), the momentum flux the
// bore dissipates (R = 1; README 6.32)
const scalar brkRoller
(
    breakingDict.getOrDefault<scalar>("rollerStress", 0)
);
if (brkRoller < 0)
{
    FatalIOErrorInFunction(breakingDict)
        << "rollerStress must not be negative" << exit(FatalIOError);
}
// rollerFlux: the roller of a broken wave, the aerated water on its front,
// travels with the wave and carries water onshore that the hydrostatic
// front does not carry (A_r = 0.9 H^2, Svendsen 1984a, b); in the undertow
// models the undertow returns it with the mass flux of the waves.  While a
// breaking front rises by a above the last trough the roller passes the
// column at the rate A 2 a d(eta)/dt (A H^2 per wave), grown with the age
// of the front; the running mean of this flux over rollerTime sqrt(D/g),
// in the direction of the front, is carried by the surface layer as a
// volume flux (phiRoller) in the continuity of the cells, the free
// surface, the convecting flux and the scalars, and the water column
// returns it.  The convecting flux moves it with the velocity of the
// surface cell; rollerMomentum adds the rest of its momentum.
const scalar brkRollerFlux
(
    breakingDict.getOrDefault<scalar>("rollerFlux", 0)
);
const scalar brkRollerTime
(
    breakingDict.getOrDefault<scalar>("rollerTime", 50)
);
if (brkRollerFlux < 0 || brkRollerTime <= 0)
{
    FatalIOErrorInFunction(breakingDict)
        << "rollerFlux must not be negative and rollerTime must be positive"
        << exit(FatalIOError);
}
const bool brkRollerFluxOn(breakingOn && brkRollerFlux > 0);
// rollerMomentum: the roller is water that moves with the wave at
// c = sqrt(g D), and the convecting flux moves its flux Q with the
// velocity U of the surface cell.  The momentum flux of the roller relative
// to the water under it, delta (c - u)^2 with delta = q/c the thickness of
// the roller and q the rate at which it passes (Schaffer et al. 1993), is
// added along the front in the surface layer: the running mean over the
// time of Q of q (c - u_n)^2/c on the rising breaking fronts (updateBreaking.H),
// u_n the velocity of the surface cell along the front, times
// rollerMomentum.  rollerMomentumForm mean takes Q (c - Ubar) instead, Ubar
// the running mean of the velocity of the surface cell: the roller term
// rho c^2 A/L of the radiation stress of Svendsen (1984a), less what the
// convecting flux carries (README 6.36).
const scalar brkRollerMomentum
(
    breakingDict.getOrDefault<scalar>("rollerMomentum", 0)
);
if (brkRollerMomentum < 0 || (brkRollerMomentum > 0 && !brkRollerFluxOn))
{
    FatalIOErrorInFunction(breakingDict)
        << "rollerMomentum must not be negative and needs rollerFlux"
        << exit(FatalIOError);
}
const word brkRollerMomentumForm
(
    breakingDict.getOrDefault<word>("rollerMomentumForm", "front")
);
if (brkRollerMomentumForm != "front" && brkRollerMomentumForm != "mean")
{
    FatalIOErrorInFunction(breakingDict)
        << "rollerMomentumForm must be front or mean" << exit(FatalIOError);
}
const bool brkRollerMomentumMean(brkRollerMomentumForm == "mean");
// kSurfaceFlux: the turbulence a breaking front brings to the water through
// the surface.  A fraction C of the energy the front dissipates, during its
// rise
//     F/rho = C 3/4 g a^2 d(eta)/dt/D,
// the bore's loss of rollerStress times c (over the passage of a bore of
// height H, C g H^3/(4 D) per unit area), enters the surface cell of the
// column as a source of turbulent kinetic energy (the field
// kBreakingSource, read by the turbulence model kOmegaLF), grown with the
// age of the front.  Feddersen & Trowbridge (2005) put the turbulence of
// breaking waves into a surf-zone k-epsilon model as such a flux, and
// Derakhti et al. (2016b) traced the too strong vertical shear of their
// undertow in the transition region to an eddy viscosity under the bore
// front that their smooth surface, without such a flux, left too small.
// On Ting & Kirby's beach C = 0.1 fits the turbulence with the closure
// alone and 0.05 with the roller (README 6.42).
const scalar brkKFlux
(
    breakingDict.getOrDefault<scalar>("kSurfaceFlux", 0)
);
if (brkKFlux < 0)
{
    FatalIOErrorInFunction(breakingDict)
        << "kSurfaceFlux must not be negative" << exit(FatalIOError);
}
const bool brkKFluxOn(breakingOn && brkKFlux > 0);
if (brkKFluxOn && turbulence->type() != "kOmegaLF")
{
    FatalIOErrorInFunction(breakingDict)
        << "kSurfaceFlux needs the turbulence model kOmegaLF, not "
        << turbulence->type() << exit(FatalIOError);
}
// kSurfaceLength: the length scale of the turbulence at the surface of a
// breaking front, z0 = L a with a the rise of the surface since the last
// trough (Feddersen & Trowbridge 2005 set z0 as a share of the wave
// height).  In the surface cell of the columns that take the flux of k,
// omega is not left below
//     sqrt(k)/(Cmu^(1/4) kappa (z0 + dz/2)),
// the omega of a mixing length kappa (z0 + z') at the centre of the cell,
// dz/2 below the surface (the field omegaBreakingSurface, read by
// kOmegaLF).  0: omega is free (README 6.44).
const scalar brkKLength
(
    breakingDict.getOrDefault<scalar>("kSurfaceLength", 0)
);
if (brkKLength < 0)
{
    FatalIOErrorInFunction(breakingDict)
        << "kSurfaceLength must not be negative" << exit(FatalIOError);
}
if (brkKLength > 0 && !brkKFluxOn)
{
    FatalIOErrorInFunction(breakingDict)
        << "kSurfaceLength needs kSurfaceFlux" << exit(FatalIOError);
}
const bool brkKLengthOn(brkKFluxOn && brkKLength > 0);
// All of them grow with the age of the breaking front (updateBreaking.H)
const bool brkFrontAgeOn
(
    breakingOn
 && (
        brkRoller > 0 || brkRollerFluxOn || brkKFluxOn
     || (breakingVisc && brkVertM > 0)
    )
);
const scalar hfaFactor
(
    breakingDict.getOrDefault<scalar>("hydrostaticFactor", 1000)
);

if (breakingOn)
{
    Info<< "Wave breaking: " << breakingModel << ", onset ";
    if (kinematicOnset)
    {
        Info<< "u_s.n > " << brkBkin << " C (crest speed)";
    }
    else
    {
        Info<< "d(eta)/dt > " << hfaAlpha << " sqrt(g D)";
    }
    Info<< ", persistence d(eta)/dt > ";
    if (brkAgeing)
    {
        Info<< "(" << hfaBeta << " to " << brkBetaFinal << " over "
            << brkTstar << " sqrt(D/g)) sqrt(g D)";
    }
    else
    {
        Info<< hfaBeta << " sqrt(g D)";
    }
    if (brkToCrest)
    {
        Info<< " to join, breaking columns until the crest has passed";
    }
    if (brkWholeWave)
    {
        Info<< " to join, breaking columns until the wave has passed";
    }
    if (breakingVisc)
    {
        if (brkDepthVisc)
        {
            Info<< ", eddy viscosity " << brkNuFac << " D^2 |S_h|";
        }
        else
        {
            Info<< ", eddy viscosity delta " << brkDelta;
        }
        Info<< (brkVertical > 0 ? " (horizontal, vertical x " : " (horizontal");
        if (brkVertical > 0)
        {
            Info<< brkVertical;
        }
        Info<< ")";
        if (brkVertM > 0)
        {
            Info<< ", between the layers " << brkVertM << " D sqrt(g D)"
                << " grown over " << brkTstar << " sqrt(D/g)";
        }
        if (brkNuLimit > 0)
        {
            Info<< ", capped at " << brkNuLimit << " x the explicit limit";
        }
        if (brkNuMax > 0)
        {
            Info<< ", capped at " << brkNuMax << " m2/s";
        }
    }
    if (brkRoller > 0)
    {
        Info<< ", roller stress " << brkRoller << " x the bore's loss grown over "
            << brkTstar << " sqrt(D/g)";
    }
    if (brkRollerFluxOn)
    {
        Info<< ", roller flux " << brkRollerFlux << " H^2 per wave (mean over "
            << brkRollerTime << " sqrt(D/g))";
    }
    if (brkKFluxOn)
    {
        Info<< ", turbulence through the surface " << brkKFlux
            << " x the bore's loss grown over " << brkTstar << " sqrt(D/g)";
        if (brkKLengthOn)
        {
            Info<< ", with the length scale " << brkKLength
                << " x the rise at the surface";
        }
    }
    Info<< nl << endl;
}

boolList colBreaking(columns.nColumns(), false);
// phase of the breaking columns (persistence wave): 1 rising without a
// steep front, 2 rising with one, 3 behind the crest; written as the value
// of the field breaking
labelList colPhase(columns.nColumns(), 0);
// Non-breaking columns that rise ahead of a breaking front (newWave; in the
// field breaking they have the value 0.25)
boolList colAhead(columns.nColumns(), false);
scalarField colAge(columns.nColumns(), 0);
scalarField colNuB(columns.nColumns(), 0);
scalarField colNuV(columns.nColumns(), 0);

volScalarField breaking
(
    IOobject
    (
        "breaking",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        breakingOn ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField breakingAge
(
    IOobject
    (
        "breakingAge",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        breakingOn ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimTime, 0),
    zeroGradientFvPatchScalarField::typeName
);

if (breakingOn && restartState)
{
    IOobject bHeader
    (
        "breaking",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    );
    IOobject aHeader
    (
        "breakingAge",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    );

    if
    (
        bHeader.typeHeaderOk<volScalarField>(true)
     && aHeader.typeHeaderOk<volScalarField>(true)
    )
    {
        const volScalarField b(bHeader, mesh);
        const volScalarField a(aHeader, mesh);
        const scalarField bCol(columns.columnValues(b.primitiveField()));

        colAge = columns.columnValues(a.primitiveField());
        forAll(colBreaking, coli)
        {
            colBreaking[coli] = (bCol[coli] > 0.5);
            colPhase[coli] = (colBreaking[coli] ? label(bCol[coli] + 0.5) : 0);
            colAhead[coli] = (!colBreaking[coli] && bCol[coli] > 0.1);
        }
        breaking.primitiveFieldRef() = b.primitiveField();
        breaking.correctBoundaryConditions();
    }
}

// Columns with the hydrostatic front approximation (the breaking columns,
// less the young fronts of hydrostaticDelay)
boolList colHydro(colBreaking);

// Age of the breaking front and surface at the last trough of each column
// (verticalViscosity, rollerStress; updateBreaking.H), and the roller force
// in the cells, per unit mass
scalarField colFrontAge(columns.nColumns(), 0);
scalarField colEtaTrough(etaN);

volScalarField breakingFrontAge
(
    IOobject
    (
        "breakingFrontAge",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        brkFrontAgeOn ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimTime, 0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField etaTrough
(
    IOobject
    (
        "etaTrough",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        (brkRoller > 0 || brkRollerFluxOn || brkKFluxOn)
      ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimLength, 0),
    zeroGradientFvPatchScalarField::typeName
);

// Source of turbulent kinetic energy in the surface cells of the breaking
// fronts (kSurfaceFlux), registered only when it is on
autoPtr<volScalarField> kBreakingSourcePtr;
if (brkKFluxOn)
{
    kBreakingSourcePtr.reset
    (
        new volScalarField
        (
            IOobject
            (
                "kBreakingSource",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", sqr(dimVelocity)/dimTime, 0),
            zeroGradientFvPatchScalarField::typeName
        )
    );
}

// Lower bound of omega in the surface cells of the breaking fronts
// (kSurfaceLength), registered only when it is on
autoPtr<volScalarField> omegaBreakingSurfacePtr;
if (brkKLengthOn)
{
    omegaBreakingSurfacePtr.reset
    (
        new volScalarField
        (
            IOobject
            (
                "omegaBreakingSurface",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", dimless/dimTime, 0),
            zeroGradientFvPatchScalarField::typeName
        )
    );
}

if (brkFrontAgeOn && restartState)
{
    IOobject fHeader
    (
        "breakingFrontAge",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    );
    if (fHeader.typeHeaderOk<volScalarField>(true))
    {
        const volScalarField f(fHeader, mesh);
        colFrontAge = columns.columnValues(f.primitiveField());
    }

    IOobject tHeader
    (
        "etaTrough",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    );
    if (tHeader.typeHeaderOk<volScalarField>(true))
    {
        const volScalarField f(tHeader, mesh);
        colEtaTrough = columns.columnValues(f.primitiveField());
    }
}

volVectorField rollerForce
(
    IOobject
    (
        "rollerForce",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("zero", dimAcceleration, Zero)
);

// Roller flux (rollerFlux): running mean of each column [m2/s], written as
// the field rollerFlux (and read at a restart), the velocity of the surface
// cell that carries it, and its flux through the faces between surface
// cells (also across processors)
vectorField colRollerQ(columns.nColumns(), Zero);
// running means of rollerMomentum: q (c - u_n)^2/c [m3/s2] (front) and the
// velocity of the surface cell (mean)
scalarField colRollerM(columns.nColumns(), 0);
vectorField colRollerU(columns.nColumns(), Zero);

volVectorField rollerFlux
(
    IOobject
    (
        "rollerFlux",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        brkRollerFluxOn ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("zero", dimArea/dimTime, Zero),
    zeroGradientFvPatchVectorField::typeName
);

if (brkRollerFluxOn && restartState)
{
    IOobject qHeader
    (
        "rollerFlux",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    );
    if (qHeader.typeHeaderOk<volVectorField>(true))
    {
        const volVectorField f(qHeader, mesh);
        for (direction d = 0; d < vector::nComponents; ++d)
        {
            const scalarField c
            (
                columns.columnValues(f.primitiveField().component(d))
            );
            forAll(colRollerQ, coli)
            {
                colRollerQ[coli].component(d) = c[coli];
            }
        }
    }
}

volVectorField rollerVelocity
(
    IOobject
    (
        "rollerVelocity",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("zero", dimVelocity, Zero),
    zeroGradientFvPatchVectorField::typeName
);

// Running mean of rollerMomentum (q (c - u_n)^2/c, or the velocity of the
// surface cell with rollerMomentumForm mean), written with the fields and
// read at a restart
volVectorField rollerMomentum
(
    IOobject
    (
        "rollerMomentum",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        brkRollerMomentum > 0 ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("zero", dimVelocity, Zero),
    zeroGradientFvPatchVectorField::typeName
);

if (brkRollerMomentum > 0 && restartState)
{
    IOobject mHeader
    (
        "rollerMomentum",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    );
    if (mHeader.typeHeaderOk<volVectorField>(true))
    {
        const volVectorField f(mHeader, mesh);
        for (direction d = 0; d < vector::nComponents; ++d)
        {
            const scalarField c
            (
                columns.columnValues(f.primitiveField().component(d))
            );
            forAll(colRollerU, coli)
            {
                colRollerU[coli].component(d) = c[coli];
            }
        }
        // front: the running mean in the x component (m3/s2 as m/s)
        if (!brkRollerMomentumMean)
        {
            forAll(colRollerM, coli)
            {
                colRollerM[coli] = colRollerU[coli].x();
                colRollerU[coli] = Zero;
            }
        }
    }
}

// Velocity of the roller momentum in the surface cells (rollerMomentum):
// the flux of the roller times it is the momentum flux added
volVectorField rollerCelerity
(
    IOobject
    (
        "rollerCelerity",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("zero", dimVelocity, Zero),
    zeroGradientFvPatchVectorField::typeName
);

surfaceScalarField phiRoller
(
    IOobject
    (
        "phiRoller",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimVolume/dimTime, 0)
);

// Breaking ages exchanged across processor boundaries (updateBreaking.H)
volScalarField brkExchange
(
    IOobject
    (
        "brkExchange",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE,
        false
    ),
    mesh,
    dimensionedScalar("minusOne", dimless, -1),
    zeroGradientFvPatchScalarField::typeName
);

// Breaking eddy viscosity in the cells, and the face weights of its
// diffusion: 1 on the side faces (including coupled patches), 1 or 0 on the
// layer faces, 0 on the other boundaries
volScalarField nuBreaking
(
    IOobject
    (
        "nuBreaking",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        breakingVisc ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimViscosity, 0),
    zeroGradientFvPatchScalarField::typeName
);

// eddy viscosity of verticalViscosity in the cells, and the weight 1 of the
// layer faces through which it acts
volScalarField nuBreakingV
(
    IOobject
    (
        "nuBreakingV",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        (breakingVisc && brkVertM > 0) ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimViscosity, 0),
    zeroGradientFvPatchScalarField::typeName
);

surfaceScalarField brkLayerWeight
(
    IOobject
    (
        "brkLayerWeight",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0)
);

if (breakingVisc && brkVertM > 0)
{
    scalarField& w = brkLayerWeight.primitiveFieldRef();
    const labelListList& lf = columns.columnLayerFaces();
    forAll(lf, coli)
    {
        forAll(lf[coli], i)
        {
            w[lf[coli][i]] = 1;
        }
    }
}

surfaceScalarField brkFaceWeight
(
    IOobject
    (
        "brkFaceWeight",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0)
);

if (breakingVisc)
{
    scalarField& w = brkFaceWeight.primitiveFieldRef();
    w = 1;

    const labelListList& lf = columns.columnLayerFaces();
    forAll(lf, coli)
    {
        forAll(lf[coli], i)
        {
            w[lf[coli][i]] = brkVertical;
        }
    }

    forAll(mesh.boundary(), patchi)
    {
        brkFaceWeight.boundaryFieldRef()[patchi] =
            (mesh.boundary()[patchi].coupled() ? 1 : 0);
    }
}


// Convection scheme blended in space (updateConvection.H).  With
//     div(phi,U)  Gauss localBlended filteredLinear2V 0.2 0 limitedLinearV 1;
// the first scheme (low dissipation) is used where the waves are smooth and
// the second (TVD) in steep fronts, breaking columns and thin water: a TVD
// limiter also acts on the crests and troughs of waves that do not break
// and takes energy from them on the way.  The weight of the first scheme is
// the face field UBlendingFactor, which localBlended looks up.
//     convection
//     {
//         steepness (0.1 0.2); // |d(eta)/dt|/sqrt(g D): first scheme below
//                              //   the first value, second above the second
//         rings     2;         // neighbour rings that take the TVD weight
//         hold      5;         // a column keeps its TVD weight over
//                              //   hold sqrt(D/g) (decays exponentially)
//     }
bool convBlend = false;
{
    const ITstream& is = mesh.divScheme("div(phi,U)");
    forAll(is, i)
    {
        if (is[i].isWord() && is[i].wordToken() == "localBlended")
        {
            convBlend = true;
        }
    }
}
const dictionary convDict(nhProperties.subOrEmptyDict("convection"));
const Pair<scalar> convSteepness
(
    convDict.getOrDefault<Pair<scalar>>("steepness", Pair<scalar>(0.1, 0.2))
);
const label convRings(convDict.getOrDefault<label>("rings", 2));
const scalar convHold(convDict.getOrDefault<scalar>("hold", 5));

if (convBlend)
{
    if
    (
        convSteepness.first() < 0
     || convSteepness.second() <= convSteepness.first()
     || convRings < 0
     || convHold < 0
    )
    {
        FatalIOErrorInFunction(convDict)
            << "convection: steepness needs two increasing values >= 0,"
            << " rings and hold must not be negative"
            << exit(FatalIOError);
    }

    Info<< "Convection: localBlended, second scheme where |d(eta)/dt| > "
        << convSteepness.second() << " sqrt(g D) (first below "
        << convSteepness.first() << "), in breaking columns and "
        << convRings << " rings around them, held over " << convHold
        << " sqrt(D/g)" << nl << endl;
}

// Weight of the second (TVD) scheme in the columns, and the cell and face
// fields of the weight of the first scheme
scalarField colTVD(columns.nColumns(), convBlend ? 1 : 0);

volScalarField convBlendCells
(
    IOobject
    (
        "convectionBlending",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        convBlend ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0),
    zeroGradientFvPatchScalarField::typeName
);

// Restart: the weights of the saved state
if (convBlend && restartState)
{
    IOobject cHeader
    (
        "convectionBlending",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    );

    if (cHeader.typeHeaderOk<volScalarField>(true))
    {
        const volScalarField c(cHeader, mesh);

        colTVD = scalar(1) - columns.columnValues(c.primitiveField());
        convBlendCells.primitiveFieldRef() = c.primitiveField();
        convBlendCells.correctBoundaryConditions();
    }
}

surfaceScalarField UBlendingFactor
(
    IOobject
    (
        "UBlendingFactor",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0)
);


// Vertical location of the pressure unknowns
//     interface : layer interfaces (sigma levels) with q = 0 exactly on the
//                 free surface, as in NHWAVE (see interfacePressure.H);
//                 the default
//     cell      : cell centres, surface condition on the top faces
const word pressureLocation
(
    nhProperties.getOrDefault<word>("pressureLocation", "interface")
);

if (pressureLocation != "cell" && pressureLocation != "interface")
{
    FatalIOErrorInFunction(nhProperties)
        << "Unknown pressureLocation " << pressureLocation
        << ". Valid: cell interface" << exit(FatalIOError);
}

const bool interfaceP(pressureLocation == "interface");

Info<< "Pressure unknowns: "
    << (
           interfaceP
         ? "layer interfaces, q = 0 on the free surface"
         : "cell centres"
       )
    << nl << endl;

autoPtr<interfacePressure> pIntPtr;   // interface layout
autoPtr<volScalarField> pIPtr;        // p_rgh on the bottom interface of
                                      // each cell
autoPtr<volVectorField> gradPPtr;     // cell gradient of p_rgh
scalarField psCol(gMag*etaCol);       // surface pressure g eta per column

// Surface pressure unknowns, written for restarts
volScalarField pSurf
(
    IOobject
    (
        "pSurf",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        interfaceP ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar(p_rgh.dimensions(), Zero),
    zeroGradientFvPatchScalarField::typeName
);

if (interfaceP && restartState && pSurf.headerOk())
{
    psCol = columns.columnValues(pSurf.primitiveField());
}

if (interfaceP)
{
    forAll(p_rgh.boundaryField(), patchi)
    {
        const fvPatchScalarField& pp = p_rgh.boundaryField()[patchi];

        if (patchi != surfaceID && !pp.coupled() && pp.fixesValue())
        {
            FatalErrorInFunction
                << "pressureLocation interface: patch " << pp.patch().name()
                << " fixes p_rgh (" << pp.type() << ")." << nl
                << "    Only flux conditions (fixedFluxPressure,"
                << " zeroGradient) are supported on walls and bottom."
                << exit(FatalError);
        }
    }

    pIntPtr.reset(new interfacePressure(mesh, columns));

    IOobject pIHeader
    (
        "pI",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    );

    if (pIHeader.typeHeaderOk<volScalarField>(true))
    {
        Info<< "Reading field pI\n" << endl;
        pIPtr.reset(new volScalarField(pIHeader, mesh));
    }
    else
    {
        Info<< "Field pI (p_rgh on the bottom interface of each cell)"
            << " initialised from p_rgh\n" << endl;
        pIHeader.readOpt() = IOobject::NO_READ;
        pIPtr.reset
        (
            new volScalarField
            (
                pIHeader,
                p_rgh,
                calculatedFvPatchScalarField::typeName
            )
        );
    }

    pIntPtr->cellPressure(pIPtr(), psCol, p_rgh);

    gradPPtr.reset
    (
        new volVectorField
        (
            "gradP",
            pIntPtr->grad(pIPtr(), psCol, p_rgh)
        )
    );

    if (wetDry.active())
    {
        pIntPtr->setFaceMask(wetDry.faceOpen(), wetDry.patchFaceOpen());
        gradPPtr() = pIntPtr->grad(pIPtr(), psCol, p_rgh);
    }
}

if (wetDry.active() && !interfaceP)
{
    FatalErrorInFunction
        << "wettingDrying needs pressureLocation interface"
        << exit(FatalError);
}

// Columns that changed state (flooded or dried) at the start of the step
boolList wdChanged(columns.nColumns(), false);

// Wetting and drying: the side fluxes carry the upwind (TVD) water depth
// through scale factors (wettingDrying::faceFactors), evaluated on the
// surface of the current mesh
scalarField etaMesh(etaCol);
scalarField faceFactor(mesh.nInternalFaces(), 1.0);
List<scalarField> patchFaceFactor(mesh.boundary().size());
forAll(patchFaceFactor, patchi)
{
    patchFaceFactor[patchi].setSize(mesh.boundary()[patchi].size(), 1.0);
}

if (wetDry.scaleFaceDepth())
{
    pIntPtr->setFaceFactor(faceFactor, patchFaceFactor);
}

// Dry columns: the velocity is held at zero by a large implicit sink
volScalarField::Internal wdSink
(
    IOobject
    (
        "wdSink",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless/dimTime, 0)
);

scalarField dryFlag(mesh.nCells(), 0);

// Quadratic bottom friction on the bottom cells,
//     tau_b/rho = Cd |u_h| u
// with Cd constant (Cd), g n^2/D^(1/3) (Manning n, manning) or the log law
// [kappa/ln(30 z1/ks)]^2 at the bottom cell centre z1 (roughness height ks,
// as NHWAVE's Zob), applied as an implicit sink Cd |u_h| A_b/V in the bottom
// cells
const dictionary* botFrictionDictPtr =
    nhProperties.findDict("bottomFriction");
scalar botCd = 0;
scalar botManning = 0;
scalar botKs = 0;

if (botFrictionDictPtr)
{
    botCd = botFrictionDictPtr->getOrDefault<scalar>("Cd", 0);
    botManning = botFrictionDictPtr->getOrDefault<scalar>("manning", 0);
    botKs = botFrictionDictPtr->getOrDefault<scalar>("ks", 0);

    Info<< "Bottom friction: ";
    if (botManning > 0)
    {
        Info<< "Manning n = " << botManning;
    }
    else if (botKs > 0)
    {
        Info<< "log law, ks = " << botKs;
    }
    else
    {
        Info<< "Cd = " << botCd;
    }
    Info<< nl << endl;
}

volScalarField::Internal botDrag
(
    IOobject
    (
        "botDrag",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless/dimTime, 0)
);

// Density stratification (Boussinesq): transported scalars (salinity,
// temperature, a dye) with the density
//     rho = rho0 (1 + sum_i [beta_i (s_i - ref_i) + beta2_i (s_i - ref_i)^2]),
// the buoyancy (rho/rho0 - 1) g in the momentum equation and the transport
//     ds_i/dt + div(u s_i) = div((kappa_i + nu_t/Prt_i) grad s_i)
// after the pressure step (SEqn.H).  p_rgh keeps the reference density, so
// the free-surface condition does not change and the pressure equation
// finds the baroclinic pressure.  With an LES model of
// constant/turbulenceProperties this is the large-eddy simulation of
// stratified flows of NHWAVE (Zhou et al. 2017).
//
//     stratification
//     {
//         scalars
//         {
//             S                       // name of the scalar (file 0/S)
//             {
//                 beta        7.6e-4; // (1/rho0) d(rho)/ds at the reference
//                 reference   0;      // s of the reference density
//                 kappa       1e-9;   // molecular diffusivity [m2/s]
//                 Prt         1;      // turbulent Prandtl (Schmidt) number
//             }
//             T
//             {
//                 beta        -2.1e-4;    // thermal expansion, negative
//                 beta2       0;          // quadratic term [1/s^2]
//                 reference   20;
//                 kappa       1.4e-7;
//             }
//             dye { beta 0; }         // a passive tracer
//         }
//     }
//
// One scalar can also be given as before:
//     stratification { field S; beta 7.6e-4; S0 0; kappa 1e-9; Prt 1; }
const bool stratified(nhProperties.found("stratification"));
const dictionary stratDict(nhProperties.subOrEmptyDict("stratification"));

DynamicList<word> stratNames;
DynamicList<scalar> stratBeta, stratBeta2, stratRef, stratKappa, stratPrt;

if (stratified)
{
    if (stratDict.found("scalars"))
    {
        if (stratDict.found("field") || stratDict.found("beta"))
        {
            FatalIOErrorInFunction(stratDict)
                << "stratification has either scalars or the entries of "
                << "one scalar (field, beta, S0, kappa, Prt)"
                << exit(FatalIOError);
        }

        for (const entry& e : stratDict.subDict("scalars"))
        {
            if (!e.isDict())
            {
                FatalIOErrorInFunction(stratDict)
                    << "scalars: " << e.keyword() << " is not a dictionary"
                    << exit(FatalIOError);
            }
            const dictionary& d = e.dict();
            stratNames.append(e.keyword());
            stratBeta.append(d.get<scalar>("beta"));
            stratBeta2.append(d.getOrDefault<scalar>("beta2", 0));
            stratRef.append(d.getOrDefault<scalar>("reference", 0));
            stratKappa.append(d.getOrDefault<scalar>("kappa", 1e-9));
            stratPrt.append(d.getOrDefault<scalar>("Prt", 1));
        }

        if (stratNames.empty())
        {
            FatalIOErrorInFunction(stratDict)
                << "scalars is empty" << exit(FatalIOError);
        }
    }
    else
    {
        stratNames.append(stratDict.getOrDefault<word>("field", "S"));
        stratBeta.append(stratDict.getOrDefault<scalar>("beta", 7.6e-4));
        stratBeta2.append(0);
        stratRef.append(stratDict.getOrDefault<scalar>("S0", 0));
        stratKappa.append(stratDict.getOrDefault<scalar>("kappa", 1e-9));
        stratPrt.append(stratDict.getOrDefault<scalar>("Prt", 1));
    }
}

PtrList<volScalarField> stratFields(stratNames.size());

forAll(stratNames, i)
{
    if (stratKappa[i] < 0 || stratPrt[i] <= 0)
    {
        FatalIOErrorInFunction(stratDict)
            << stratNames[i] << ": kappa must not be negative and Prt "
            << "must be positive" << exit(FatalIOError);
    }

    stratFields.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                stratNames[i],
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::AUTO_WRITE
            ),
            mesh
        )
    );

    Info<< (i == 0 ? "Stratification: rho/rho0 = 1" : "               ")
        << " + " << stratBeta[i] << " (" << stratNames[i] << " - "
        << stratRef[i] << ")";
    if (stratBeta2[i] != 0)
    {
        Info<< " + " << stratBeta2[i] << " (" << stratNames[i] << " - "
            << stratRef[i] << ")^2";
    }
    Info<< ", kappa = " << stratKappa[i] << " m2/s, Prt = " << stratPrt[i]
        << nl;
}
if (stratified)
{
    Info<< endl;
}

// Relative density difference rho/rho0 - 1
volScalarField rhoPrime
(
    IOobject
    (
        "rhoPrime",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        stratified ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0),
    zeroGradientFvPatchScalarField::typeName
);

#include "updateDensity.H"

// Vegetation and porous structures: resistance in the momentum equation
// (updateResistance.H).  In the cells of a region
//     (1 + I) dU/dt + ... = - grad(p) - (a + b |U|) U
// is solved, with the drag implicit.
//
//     vegetation               // rigid stems (Morison drag and inertia)
//     {
//         meadow
//         {
//             xRange    (10 18);    // horizontal extent (default: all)
//             yRange    (0 5);
//             height    0.25;       // of the canopy above the bed
//                                   //   (default: to the surface)
//             density   1110;       // stems per m2 of bed
//             diameter  0.052;      // width of a stem seen by the flow
//             Cd        0.5;        // drag: b = Cd diameter density / 2
//             Cm        0;          // inertia: I = Cm area density
//             vertical  no;         // drag on the vertical velocity too
//                                   //   (as NHWAVE); default: horizontal
//                                   //   velocity only, as on upright stems
//             area      1.6e-6;     // cross-section of a stem
//                                   //   (default pi diameter^2/4)
//             Cfk       1;          // with a k-epsilon or k-omega model:
//             Cfe       1.85;       //   the work of the drag Pv = b|U|^3
//                                   //   makes turbulence, Cfk Pv in the k
//                                   //   and Cfe eps/k Pv in the epsilon
//                                   //   equation (Ma et al. 2013); Cfk 0:
//                                   //   none.  Cfe 1.85 fits the channel
//                                   //   runs of Shimizu & Tsujimoto with
//                                   //   the linear models of OpenFOAM
//                                   //   (README 6.35; Lopez & Garcia and
//                                   //   Ma et al. had 1.33)
//         }
//     }
//
//     porosity                 // rubble: U is the filter velocity n u_pore
//     {
//         breakwater
//         {
//             xRange    (5 6);      // extent (default: all); zRange too
//             profile   ((5 -0.4) (5.6 -0.1) (6 -0.1) (6.6 -0.4));
//                                   // or: top of the structure z(x), which
//                                   //   reaches down to the bed
//             n         0.49;       // porosity
//             D50       0.0159;
//             alpha     200;        // a = alpha (1-n)^2/n^3 nu/D50^2
//             beta      1.1;        // b = beta (1 + 7.5/KC) (1-n)/n^3 /D50
//             gamma     0.34;       // I = (1 + gamma (1-n)/n)/n - 1
//             KC        0;          // Keulegan-Carpenter number, or
//             period    0;          //   KC = |U| period/(n D50); 0: none
//             // linear 0.5; quadratic 20;   // a [1/s] and b [1/m] given
//             turbulence yes;       // with a k-epsilon or k-omega model:
//                                   //   k and eps tend to k_inf and
//                                   //   eps_inf of the pores (Nakayama &
//                                   //   Kuwahara 1999, Hsu et al. 2002):
//             kInf      3.7;        //   k_inf = kInf (1-n)/sqrt(n) |U|^2
//             epsInf    39;         //   eps_inf = epsInf (1-n)^2.5/n
//                                   //             |U|^3/D50 (needs D50)
//         }
//     }
//
// The free surface inside a porous structure moves with n d(eta)/dt (the
// porosity of the top cell).  The convective term is not divided by n^2.
struct resistanceRegion
{
    word name;
    bool porous;
    Pair<scalar> xr, yr, zr;
    List<Pair<scalar>> profile;
    scalar height;      // vegetation
    scalar a, b, I;     // linear [1/s], quadratic [1/m], inertia [-]
    scalar n;           // porosity
    scalar kcLength;    // n D50 for KC from the period
    scalar period;
    scalar bKC;         // quadratic part that carries (1 + 7.5/KC)
    bool horizontal;    // drag on the horizontal velocity only
    scalar Cfk, Cfe;    // turbulence of the stems
    scalar kInfC;       // turbulence of the pores: k_inf/|U|^2
    scalar epsInfC;     //   and eps_inf/|U|^3 (0: none)
};

DynamicList<resistanceRegion> resRegions;
{
    const Pair<scalar> all(-GREAT, GREAT);

    if (nhProperties.found("vegetation"))
    {
        const dictionary& vd = nhProperties.subDict("vegetation");

        for (const word& name : vd.toc())
        {
            const dictionary& d = vd.subDict(name);
            resistanceRegion r;
            r.name = name;
            r.porous = false;
            r.xr = d.getOrDefault<Pair<scalar>>("xRange", all);
            r.yr = d.getOrDefault<Pair<scalar>>("yRange", all);
            r.zr = all;
            r.height = d.getOrDefault<scalar>("height", GREAT);

            const scalar N = d.get<scalar>("density");
            const scalar bv = d.get<scalar>("diameter");
            const scalar Cd = d.get<scalar>("Cd");
            const scalar Cm = d.getOrDefault<scalar>("Cm", 0);
            const scalar area =
                d.getOrDefault<scalar>
                (
                    "area",
                    0.25*constant::mathematical::pi*sqr(bv)
                );

            r.a = 0;
            r.b = 0.5*Cd*bv*N;
            r.I = Cm*area*N;
            r.n = 1;
            r.kcLength = 0;
            r.period = 0;
            r.bKC = 0;
            r.horizontal = !d.getOrDefault<bool>("vertical", false);
            r.Cfk = d.getOrDefault<scalar>("Cfk", 1);
            r.Cfe = d.getOrDefault<scalar>("Cfe", 1.85);
            r.kInfC = 0;
            r.epsInfC = 0;

            Info<< "Vegetation " << name << ": drag " << r.b
                << " 1/m" << (r.horizontal ? " (horizontal)" : "")
                << ", inertia " << r.I << ", height " << r.height << endl;

            resRegions.append(r);
        }
    }

    if (nhProperties.found("porosity"))
    {
        const dictionary& pd = nhProperties.subDict("porosity");

        for (const word& name : pd.toc())
        {
            const dictionary& d = pd.subDict(name);
            resistanceRegion r;
            r.name = name;
            r.porous = true;
            r.xr = d.getOrDefault<Pair<scalar>>("xRange", all);
            r.yr = d.getOrDefault<Pair<scalar>>("yRange", all);
            r.zr = d.getOrDefault<Pair<scalar>>("zRange", all);
            r.height = GREAT;

            if (d.found("profile"))
            {
                r.profile = d.get<List<Pair<scalar>>>("profile");

                if (r.profile.size() < 2)
                {
                    FatalIOErrorInFunction(d)
                        << "porosity " << name
                        << ": profile needs two points or more"
                        << exit(FatalIOError);
                }
                r.xr.first() = max(r.xr.first(), r.profile.first().first());
                r.xr.second() = min(r.xr.second(), r.profile.last().first());
            }

            r.n = d.get<scalar>("n");

            if (r.n <= 0 || r.n > 1)
            {
                FatalIOErrorInFunction(d)
                    << "porosity " << name << ": n must be in (0, 1]"
                    << exit(FatalIOError);
            }

            const scalar gamma = d.getOrDefault<scalar>("gamma", 0.34);
            r.I = (1 + gamma*(1 - r.n)/r.n)/r.n - 1;
            r.kcLength = 0;
            r.period = 0;
            r.bKC = 0;
            r.horizontal = false;
            r.Cfk = 0;
            r.Cfe = 0;
            r.kInfC = 0;
            r.epsInfC = 0;

            if (d.getOrDefault<bool>("turbulence", true) && d.found("D50"))
            {
                const scalar D50 = d.get<scalar>("D50");
                r.kInfC =
                    d.getOrDefault<scalar>("kInf", 3.7)
                   *(1 - r.n)/Foam::sqrt(r.n);
                r.epsInfC =
                    d.getOrDefault<scalar>("epsInf", 39)
                   *Foam::pow(1 - r.n, 2.5)/r.n/D50;
            }

            if (d.found("linear") || d.found("quadratic"))
            {
                r.a = d.getOrDefault<scalar>("linear", 0);
                r.b = d.getOrDefault<scalar>("quadratic", 0);
            }
            else
            {
                const scalar D50 = d.get<scalar>("D50");
                const scalar alpha = d.getOrDefault<scalar>("alpha", 200);
                const scalar beta = d.getOrDefault<scalar>("beta", 1.1);
                const scalar nuP = d.getOrDefault<scalar>("nu", 1e-6);
                const scalar KC = d.getOrDefault<scalar>("KC", 0);

                r.a = alpha*sqr(1 - r.n)/pow3(r.n)*nuP/sqr(D50);
                r.b = beta*(1 - r.n)/pow3(r.n)/D50;
                r.period = d.getOrDefault<scalar>("period", 0);

                if (KC > 0)
                {
                    r.b *= 1 + 7.5/KC;
                }
                else if (r.period > 0)
                {
                    r.bKC = r.b;
                    r.kcLength = r.n*D50;
                }
            }

            Info<< "Porous region " << name << ": n " << r.n << ", linear "
                << r.a << " 1/s, quadratic " << r.b << " 1/m, inertia "
                << r.I << endl;

            resRegions.append(r);
        }
    }

    if (resRegions.size())
    {
        Info<< endl;
    }
}

const bool resistanceOn = resRegions.size();

volScalarField::Internal resLin
(
    IOobject("resLin", runTime.timeName(), mesh),
    mesh,
    dimensionedScalar("zero", dimless/dimTime, 0)
);

volScalarField::Internal resQuad
(
    IOobject("resQuad", runTime.timeName(), mesh),
    mesh,
    dimensionedScalar("zero", dimless/dimLength, 0)
);

// Quadratic drag on the horizontal velocity only
volScalarField::Internal resQuadH
(
    IOobject("resQuadH", runTime.timeName(), mesh),
    mesh,
    dimensionedScalar("zero", dimless/dimLength, 0)
);

volScalarField::Internal resInertia
(
    IOobject("resInertia", runTime.timeName(), mesh),
    mesh,
    dimensionedScalar("zero", dimless, 0)
);

// Share of each cell inside the regions (written) and the porosity of
// the top cell of each column (storage of the free surface)
volScalarField resFraction
(
    IOobject
    (
        "resistance",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        resistanceOn ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0),
    zeroGradientFvPatchScalarField::typeName
);

scalarField colStorage(columns.nColumns(), 1);

// Turbulence of stems and stones (updateResistance.H): sources of the k and
// epsilon (or omega) equations of a RAS model, through the fvOption
// resistanceTurbulence
volScalarField::Internal resTurbSk
(
    IOobject("resTurbSk", runTime.timeName(), mesh),
    mesh,
    dimensionedScalar("zero", sqr(dimVelocity)/dimTime, 0)
);

volScalarField::Internal resTurbSeLin
(
    IOobject("resTurbSeLin", runTime.timeName(), mesh),
    mesh,
    dimensionedScalar("zero", sqr(dimVelocity)/dimTime, 0)
);

volScalarField::Internal resTurbSeAbs
(
    IOobject("resTurbSeAbs", runTime.timeName(), mesh),
    mesh,
    dimensionedScalar("zero", sqr(dimVelocity)/sqr(dimTime), 0)
);

bool resTurbOn = false;
{
    bool any = false;
    for (const resistanceRegion& r : resRegions)
    {
        any = any || r.Cfk > 0 || r.Cfe > 0 || r.epsInfC > 0;
    }

    if
    (
        any
     && mesh.foundObject<volScalarField>("k")
     && (
            mesh.foundObject<volScalarField>("epsilon")
         || mesh.foundObject<volScalarField>("omega")
        )
    )
    {
        resTurbOn = true;
        static_cast<PtrList<fv::option>&>(fvOptions).append
        (
            new fv::resistanceTurbulence
            (
                "resistanceTurbulence",
                mesh,
                resTurbSk,
                resTurbSeLin,
                resTurbSeAbs
            )
        );
        Info<< "Turbulence of the stems and stones in the k and "
            << (mesh.foundObject<volScalarField>("omega") ? "omega" : "epsilon")
            << " equations" << nl << endl;
    }
}

// Time averages from timeStart on (endTimeStep.H), written with the fields:
//     averaging { timeStart 95; fields (k); }
// UMean (cells; with uniform sigma layers the layer average of a column is
// the mean depth-averaged velocity), etaMean, and <field>Mean of the listed
// scalar fields
const dictionary* avgDictPtr = nhProperties.findDict("averaging");
const scalar avgStart
(
    avgDictPtr ? avgDictPtr->get<scalar>("timeStart") : GREAT
);
scalar avgTime = nhState.getOrDefault<scalar>("avgTime", 0);

autoPtr<volVectorField> UMeanPtr;
autoPtr<volScalarField> etaMeanPtr;

if (avgDictPtr)
{
    UMeanPtr.reset
    (
        new volVectorField
        (
            IOobject
            (
                "UMean",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedVector(dimVelocity, Zero)
        )
    );
    etaMeanPtr.reset
    (
        new volScalarField
        (
            IOobject
            (
                "etaMean",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar(dimLength, Zero)
        )
    );

    Info<< "Time averages UMean, etaMean from t = " << avgStart << nl
        << endl;
}

// Time averages of further scalar fields, e.g. averaging { fields (k nut); }:
// <name>Mean
const wordList avgScalarNames
(
    avgDictPtr
  ? avgDictPtr->getOrDefault<wordList>("fields", wordList())
  : wordList()
);
PtrList<volScalarField> avgScalarMeans(avgScalarNames.size());

forAll(avgScalarNames, i)
{
    const volScalarField& f =
        mesh.lookupObject<volScalarField>(avgScalarNames[i]);

    avgScalarMeans.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                avgScalarNames[i] + "Mean",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar(f.dimensions(), Zero)
        )
    );
}

// Shoreline record (wetting and drying): time, wet columns, highest wet
// bed, highest free surface over ground above the still-water level
autoPtr<OFstream> shorelineFilePtr;
const scalarField zbInitial(columns.columnBottomZ());
const scalar wdStillWaterLevel
(
    nhProperties.getOrDefault<scalar>("stillWaterLevel", 0)
);

if (wetDry.active() && Pstream::master())
{
    const fileName dir
    (
        runTime.globalPath()/"postProcessing"/"wettingDrying"
       /runTime.timeName()
    );
    mkDir(dir);
    shorelineFilePtr.reset(new OFstream(dir/"shoreline.dat"));
    shorelineFilePtr()
        << "# time  wetColumns  maxWetBed  maxEtaOnLand" << endl;
}

// Highest free surface of each column over the time steps in which it is wet
// (maximum inundation, run-up), written as the field etaMax:
//     etaMax yes;
// Columns that were never wet keep their bed elevation, so etaMax - z_b > 0
// marks the flooded area.  A restart continues the record.
const bool etaMaxOn(nhProperties.getOrDefault<Switch>("etaMax", false));
autoPtr<volScalarField> etaMaxPtr;
scalarField etaMaxCol;

if (etaMaxOn)
{
    etaMaxPtr.reset
    (
        new volScalarField
        (
            IOobject
            (
                "etaMax",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar("etaMax", dimLength, -GREAT),
            zeroGradientFvPatchScalarField::typeName
        )
    );

    scalarField start(etaCol);
    if (wetDry.active())
    {
        const boolList& wet = wetDry.colWet();
        const scalarField& zb = columns.columnBottomZ();
        forAll(start, coli)
        {
            if (!wet[coli])
            {
                start[coli] = zb[coli];
            }
        }
    }
    etaMaxCol = max(columns.columnValues(etaMaxPtr->primitiveField()), start);
    columns.setCellValues(etaMaxCol, etaMaxPtr->primitiveFieldRef());
    etaMaxPtr->correctBoundaryConditions();

    Info<< "Recording the highest free surface (etaMax)" << nl << endl;
}
