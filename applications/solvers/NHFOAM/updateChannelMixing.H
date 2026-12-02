// Eddy viscosity of the channel flow (createChannelMixing.H)
if (channelMixing)
{
    const fvPatch& bp = mesh.boundary()[columns.bottomPatchID()];
    const labelUList& fc = bp.faceCells();
    const vectorField& Sb = bp.Sf();
    const labelList& cellCol = columns.cellColumn();
    const scalarField& zbCol = columns.columnBottomZ();
    const vectorField& Cc = mesh.C().primitiveField();
    scalarField& nuc = nuChannel.primitiveFieldRef();

    forAll(fc, i)
    {
        const label c = fc[i];
        const label coli = cellCol[c];
        const scalar D = etaCol[coli] - zbCol[coli];

        chUstar[coli] = 0;
        if (D > 2*minDepth)
        {
            const scalar z1 = 0.5*mesh.V()[c]/max(mag(Sb[i].z()), VSMALL);
            const scalar ub = Foam::sqrt(sqr(U[c].x()) + sqr(U[c].y()));
            chUstar[coli] = 0.41*ub/max(Foam::log(30*z1/chKs), scalar(1));
        }

        for (const label ci : columns.columnCells()[coli])
        {
            const scalar z = max(Cc[ci].z() - zbCol[coli], scalar(0));
            const scalar zr = min(z/max(D, SMALL), scalar(1));
            nuc[ci] =
                (chParabolic || zr < 0.5)
              ? 0.41*chUstar[coli]*z*(1 - zr)
              : 0.25*0.41*chUstar[coli]*D;
        }
    }
    nuChannel.correctBoundaryConditions();
}
