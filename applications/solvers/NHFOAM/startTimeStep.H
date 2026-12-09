// Shift the free-surface time levels and set the coefficients of
//     d(eta)/dt = (eta^{n+1} - etaHat)/aEff
// Euler on the first step (and after a restart without the saved state),
// then backward (BDF2) if ddt(U) is backward, with variable time-step
// coefficients, or Crank-Nicolson with the rate of the last level.
{
    etaNm1 = etaN;
    etaN = etaCol;
    ++nEtaLevels;

    // Wetting and drying: flooding and drying from eta^n (NHWAVE's mask
    // update).  Columns that change state start from the film at both
    // levels, so the time derivative sees no jump.
    if (wetDry.active())
    {
        wdChanged = wetDry.update(etaN);
        const boolList& changed = wdChanged;
        const boolList& wet = wetDry.colWet();
        const scalarField etaFilm(wetDry.etaMin());

        forAll(wet, coli)
        {
            if (!wet[coli] || changed[coli])
            {
                if (!wet[coli])
                {
                    etaN[coli] = etaFilm[coli];
                }
                etaNm1[coli] = etaN[coli];
                etaCol[coli] = etaN[coli];
                etaDot[coli] = 0;
            }
        }

        wetDry.dryCells(dryFlag);
        wdSink.field() = dryFlag*(1e4/runTime.deltaTValue());

        label nWet = 0;
        forAll(wet, coli)
        {
            if (wet[coli])
            {
                ++nWet;
            }
        }
        reduce(nWet, sumOp<label>());

        Info<< "Wet columns: " << nWet << " (flooded " << wetDry.nFlooded()
            << ", dried " << wetDry.nDried() << ")" << endl;
    }

    UfNm1 = UfN;
    UfN = Uf;

    const scalar dt = runTime.deltaTValue();
    const scalar dt0 = runTime.deltaT0Value();

    if (bdf2 && nEtaLevels >= 2)
    {
        const scalar coefft = 1 + dt/(dt + dt0);
        const scalar coefft00 = dt*dt/(dt0*(dt + dt0));
        const scalar coefft0 = coefft + coefft00;

        aEff = dt/coefft;
        etaHat = (coefft0*etaN - coefft00*etaNm1)/coefft;
        etaPred = etaN + (dt/dt0)*(etaN - etaNm1);
    }
    else if (crankNicolson && nEtaLevels >= 2)
    {
        aEff = dt/(1 + cnPsi);
        etaHat = etaN + (cnPsi*aEff)*etaDot;
        etaPred = etaN + (dt/dt0)*(etaN - etaNm1);
    }
    else
    {
        aEff = dt;
        etaHat = etaN;
        etaPred = etaN;
    }

    // Bottom position at the new time
    if (bedMotion.active())
    {
        columns.setLineBottomZ
        (
            columns.lineBottomZ0()
          + bedMotion.displacement(columns.lineCentre(), runTime.value())
        );
    }

    // Breaking columns, breaking age and eddy viscosity
    if (breakingOn)
    {
        #include "updateBreaking.H"
    }

    // Flux of the roller through the surface layer (rollerFlux)
    if (brkRollerFluxOn)
    {
        #include "updateRollerFlux.H"
    }

    // Weights of the blended convection scheme
    if (convBlend)
    {
        #include "updateConvection.H"
    }

    // Relaxation zones on the free surface at the new time
    if (zones.active())
    {
        zones.columnTargets
        (
            columns.columnCentre(),
            runTime.value(),
            colSigma,
            colSigmaEta
        );
    }
}
