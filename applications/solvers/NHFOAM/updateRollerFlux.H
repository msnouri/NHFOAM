// Flux of the roller (rollerFlux; updateBreaking.H) through the faces
// between surface cells.  The running mean of each column is carried by its
// surface cell as the velocity Q/h, h the height of that cell, and the face
// flux is this velocity interpolated to the face, also across processor
// boundaries.  Faces that wetting and drying closes carry none.  The flux
// enters the continuity of the cells and the free surface (pEqn), the
// convecting flux (moveSigmaMesh.H) and the scalars, but not the face
// velocity Uf, which stays that of the resolved flow.
{
    const labelListList& colCells = columns.columnCells();
    const scalarField& colA = columns.columnArea();
    const scalarField& Vc = mesh.V();
    const labelList& layer = columns.cellLayer();

    vectorField& ur = rollerVelocity.primitiveFieldRef();
    ur = Zero;
    forAll(colCells, coli)
    {
        const label celli = colCells[coli][0];
        const scalar h = Vc[celli]/colA[coli];
        if (h > VSMALL)
        {
            ur[celli] = colRollerQ[coli]/h;
        }
    }
    rollerVelocity.correctBoundaryConditions();

    // Velocity of the roller momentum (rollerMomentum): in the surface cell
    // of a column with roller flux Q along n, M/|Q| n (front) with M the
    // running mean of q (c - u_n)^2/c, or c n - Ubar (mean), so that the
    // flux of the roller times it is the momentum flux added
    if (brkRollerMomentum > 0)
    {
        const scalar dt = runTime.deltaTValue();
        vectorField& uc = rollerCelerity.primitiveFieldRef();
        uc = Zero;
        forAll(colCells, coli)
        {
            const label celli = colCells[coli][0];
            scalar D = 0;
            for (const label cj : colCells[coli])
            {
                D += Vc[cj]/colA[coli];
            }
            if (brkRollerMomentumMean)
            {
                const scalar Tr =
                    brkRollerTime*Foam::sqrt(max(D, minDepth)/gMag);
                vector us = U[celli];
                us.z() = 0;
                colRollerU[coli] +=
                    min(dt/Tr, scalar(1))*(us - colRollerU[coli]);
            }
            const scalar q = mag(colRollerQ[coli]);
            if (q <= VSMALL)
            {
                continue;
            }
            const vector n = colRollerQ[coli]/q;
            if (brkRollerMomentumMean)
            {
                uc[celli] =
                    Foam::sqrt(gMag*max(D, minDepth))*n - colRollerU[coli];
            }
            else
            {
                uc[celli] = colRollerM[coli]/q*n;
            }
        }
        rollerCelerity.correctBoundaryConditions();
    }

    phiRoller = fvc::interpolate(rollerVelocity) & mesh.Sf();

    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    scalarField& pri = phiRoller.primitiveFieldRef();
    forAll(pri, facei)
    {
        if
        (
            layer[own[facei]] != 0 || layer[nei[facei]] != 0
         || (wetDry.active() && !wetDry.faceOpen()[facei])
        )
        {
            pri[facei] = 0;
        }
    }

    forAll(phiRoller.boundaryField(), patchi)
    {
        fvsPatchScalarField& prp = phiRoller.boundaryFieldRef()[patchi];
        if (!prp.coupled())
        {
            prp = 0;
            continue;
        }
        const labelUList& fc = mesh.boundary()[patchi].faceCells();
        forAll(prp, i)
        {
            if
            (
                layer[fc[i]] != 0
             || (wetDry.active() && !wetDry.patchFaceOpen()[patchi][i])
            )
            {
                prp[i] = 0;
            }
        }
    }
}
