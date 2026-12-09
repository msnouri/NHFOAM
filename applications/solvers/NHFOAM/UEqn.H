// Momentum predictor.  Gravity is absorbed in p_rgh = g eta + q.

MRF.correctBoundaryVelocity(U);

if (zones.active())
{
    zones.cellTargets
    (
        mesh.C().primitiveField(),
        runTime.value(),
        zoneSigma.field(),
        zoneSigmaU.field()
    );
}

// Quadratic bottom friction on the bottom cells (lagged |u_h|)
if (botFrictionDictPtr)
{
    const fvPatch& bp = mesh.boundary()[columns.bottomPatchID()];
    const labelUList& fc = bp.faceCells();
    const scalarField& magSb = bp.magSf();
    const scalarField& Vc = mesh.V();
    const labelList& cellCol = columns.cellColumn();
    const scalarField& zbCol = columns.columnBottomZ();

    botDrag.field() = 0;

    forAll(fc, i)
    {
        const label c = fc[i];
        const scalar uh = Foam::sqrt(sqr(U[c].x()) + sqr(U[c].y()));
        const scalar D = max(etaCol[cellCol[c]] - zbCol[cellCol[c]], minDepth);
        scalar Cd = botCd;

        if (botManning > 0)
        {
            Cd = gMag*sqr(botManning)/Foam::cbrt(D);
        }
        else if (botKs > 0)
        {
            // Log law at the bottom cell centre, z1 half its height
            const scalar z1 = 0.5*Vc[c]/magSb[i];
            Cd = sqr(0.41/max(Foam::log(30*z1/botKs), scalar(1)));
        }

        botDrag[c] = Cd*uh*magSb[i]/Vc[c];
    }
}

// Vegetation and porous structures
if (resistanceOn)
{
    #include "updateResistance.H"
}

tmp<fvVectorMatrix> tUEqn
(
    fvm::ddt(U) + fvm::div(phi, U)
  + MRF.DDt(U)
  + turbulence->divDevReff(U)
  + fvm::Sp(zoneSigma, U)
  + fvm::Sp(wdSink, U)
  + fvm::Sp(botDrag, U)
 ==
    fvOptions(U)
  + zoneSigmaU
);
fvVectorMatrix& UEqn = tUEqn.ref();

// Roller stress of the breaking fronts (rollerStress; updateBreaking.H)
if (brkRoller > 0)
{
    UEqn -= rollerForce();
}

// Momentum flux of the roller relative to the water under it
// (rollerMomentum; updateRollerFlux.H)
if (brkRollerMomentum > 0)
{
    UEqn += brkRollerMomentum*fvc::div(phiRoller, rollerCelerity, "div(phi,U)");
}

// Buoyancy of the density stratification (Boussinesq)
if (stratified || (sedimentOn && sedDensityCoupling))
{
    UEqn -= (rhoPrime*g)();
}

// Drag (lagged |U|) and inertia of vegetation and porous structures.  The
// inertia takes the time levels of the momentum equation
if (resistanceOn)
{
    const scalar dt = runTime.deltaTValue();
    const scalar dt0 = runTime.deltaT0Value();
    scalar c = 1, c0 = 1, c00 = 0;

    if (bdf2 && nEtaLevels >= 2 && U.nOldTimes() >= 2)
    {
        c = 1 + dt/(dt + dt0);
        c00 = dt*dt/(dt0*(dt + dt0));
        c0 = c + c00;
    }

    const dimensionedScalar rDt("rDt", dimless/dimTime, 1/dt);

    volVectorField::Internal Uold(c0*U.oldTime()());

    if (c00 > 0)
    {
        Uold -= c00*U.oldTime().oldTime()();
    }

    // Crank-Nicolson: (1 + psi)(U - U^n)/dt - psi dU/dt^n, with the rate of
    // the last level that the ddt scheme keeps (ddt0(U)); Euler on the
    // first step, as the scheme
    if
    (
        crankNicolson && nEtaLevels >= 2
     && mesh.foundObject<volVectorField>("ddt0(U)")
    )
    {
        c = 1 + cnPsi;
        Uold =
            c*U.oldTime()()
          + (cnPsi*runTime.deltaT())
           *mesh.lookupObject<volVectorField>("ddt0(U)")();
    }

    // Horizontal velocity for the drag on upright stems; the vertical
    // part of that implicit term is given back explicitly
    const dimensionedVector up("up", dimless, -g.value()/mag(g.value()));
    const volScalarField::Internal w(U() & up);
    const volScalarField::Internal dragH(resQuadH*mag(U() - w*up));

    UEqn +=
        fvm::Sp(resLin + resQuad*mag(U()) + dragH + c*rDt*resInertia, U)
      - rDt*resInertia*Uold
      - dragH*w*up;
}

// Eddy viscosity of the channel flow
#include "updateChannelMixing.H"
if (channelMixing)
{
    UEqn -= fvm::laplacian(fvc::interpolate(nuChannel), U);
}

// Breaking eddy viscosity: momentum diffusion through the side faces (and
// the layer faces with verticalMixing), not through closed faces of dry
// columns
if (breakingVisc)
{
    surfaceScalarField nuBreakingf
    (
        "nuBreakingf",
        fvc::interpolate(nuBreaking)*brkFaceWeight
    );

    if (brkVertM > 0)
    {
        nuBreakingf += fvc::interpolate(nuBreakingV)*brkLayerWeight;
    }

    if (wetDry.active())
    {
        const boolList& open = wetDry.faceOpen();
        scalarField& nf = nuBreakingf.primitiveFieldRef();

        forAll(nf, facei)
        {
            if (!open[facei])
            {
                nf[facei] = 0;
            }
        }

        forAll(mesh.boundary(), patchi)
        {
            if (mesh.boundary()[patchi].coupled())
            {
                const boolList& open = wetDry.patchFaceOpen()[patchi];
                scalarField& pnf = nuBreakingf.boundaryFieldRef()[patchi];

                forAll(pnf, i)
                {
                    if (!open[i])
                    {
                        pnf[i] = 0;
                    }
                }
            }
        }
    }

    UEqn -= fvm::laplacian(nuBreakingf, U);
}

UEqn.relax();

fvOptions.constrain(UEqn);

if (pimple.momentumPredictor())
{
    if (interfaceP)
    {
        solve(UEqn == -gradPPtr());
    }
    else
    {
        solve(UEqn == -fvc::grad(p_rgh));
    }

    fvOptions.correct(U);
}
