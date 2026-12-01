// Weight of the two convection schemes of localBlended (createFields.H).
// The TVD scheme takes over where the surface rises or falls fast against
// the long-wave speed, in the breaking columns and in dry columns; the
// weight spreads over convRings rings of neighbours and decays in time.
{
    const label nCol = colTVD.size();
    const scalarField& zb = columns.columnBottomZ();
    const labelListList& nbrs = columns.columnNeighbours();
    const scalar dt = runTime.deltaTValue();

    scalarField w(nCol, 1);

    if (nEtaLevels >= 2)
    {
        const scalar dt0 = runTime.deltaT0Value();
        const scalar s0 = convSteepness.first();
        const scalar s1 = convSteepness.second();

        forAll(w, coli)
        {
            const scalar D = max(etaN[coli] - zb[coli], minDepth);
            const scalar s =
                mag(etaN[coli] - etaNm1[coli])/dt0/Foam::sqrt(gMag*D);

            w[coli] = min(max((s - s0)/(s1 - s0), scalar(0)), scalar(1));

            if (colBreaking[coli])
            {
                w[coli] = 1;
            }
        }

        if (wetDry.active())
        {
            const boolList& wet = wetDry.colWet();
            forAll(w, coli)
            {
                if (!wet[coli])
                {
                    w[coli] = 1;
                }
            }
        }

        for (label ring = 0; ring < convRings; ++ring)
        {
            const scalarField w0(w);
            forAll(w, coli)
            {
                for (const label cj : nbrs[coli])
                {
                    w[coli] = max(w[coli], w0[cj]);
                }
            }
        }

        forAll(w, coli)
        {
            const scalar D = max(etaN[coli] - zb[coli], minDepth);
            const scalar tau = convHold*Foam::sqrt(D/gMag);

            if (tau > SMALL)
            {
                w[coli] = max(w[coli], colTVD[coli]*Foam::exp(-dt/tau));
            }
        }
    }

    colTVD = w;

    columns.setCellValues
    (
        scalarField(scalar(1) - colTVD),
        convBlendCells.primitiveFieldRef()
    );
    convBlendCells.correctBoundaryConditions();

    // A face takes the smaller weight of its two cells
    UBlendingFactor = localMin<scalar>(mesh).interpolate(convBlendCells);

    scalar nTVD = 0;
    forAll(colTVD, coli)
    {
        nTVD += (colTVD[coli] > 0.5 ? 1 : 0);
    }
    reduce(nTVD, sumOp<scalar>());

    Info<< "Convection: second scheme in " << label(nTVD) << " columns"
        << endl;
}
