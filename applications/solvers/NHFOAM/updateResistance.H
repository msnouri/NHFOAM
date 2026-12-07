// Resistance of vegetation and porous structures (createFields.H): the
// share of every cell inside each region on the present mesh, and from it
// the linear, quadratic and inertia coefficients of the cell.
{
    const vectorField& C = mesh.C().primitiveField();
    const scalarField& V = mesh.V();
    const labelList& cellCol = columns.cellColumn();
    const scalarField& Ah = columns.columnArea();
    const scalarField& zb = columns.columnBottomZ();
    const vector up(-g.value()/mag(g.value()));

    scalarField& a = resLin.field();
    scalarField& b = resQuad.field();
    scalarField& bh = resQuadH.field();
    scalarField& I = resInertia.field();
    scalarField& f = resFraction.primitiveFieldRef();
    scalarField solid(mesh.nCells(), 0);

    a = 0;
    b = 0;
    bh = 0;
    I = 0;
    f = 0;

    scalarField& tSk = resTurbSk.field();
    scalarField& tSeLin = resTurbSeLin.field();
    scalarField& tSeAbs = resTurbSeAbs.field();
    tSk = 0;
    tSeLin = 0;
    tSeAbs = 0;

    forAll(C, celli)
    {
        const label coli = cellCol[celli];
        const scalar zc = C[celli] & up;
        const scalar dz = V[celli]/Ah[coli];
        const scalar z0 = zc - 0.5*dz;
        const scalar z1 = zc + 0.5*dz;
        const scalar x = C[celli].x();
        const scalar y = C[celli].y();

        for (const resistanceRegion& r : resRegions)
        {
            if
            (
                x < r.xr.first() || x > r.xr.second()
             || y < r.yr.first() || y > r.yr.second()
            )
            {
                continue;
            }

            scalar lo = max(zb[coli], r.zr.first());
            scalar hi = r.zr.second();

            if (!r.porous)
            {
                hi = zb[coli] + r.height;
            }
            else if (r.profile.size())
            {
                scalar zt = r.profile.last().second();
                for (label i = 1; i < r.profile.size(); ++i)
                {
                    if (x <= r.profile[i].first())
                    {
                        const scalar x0 = r.profile[i - 1].first();
                        const scalar x1 = r.profile[i].first();
                        const scalar w =
                            x1 > x0 ? (x - x0)/(x1 - x0) : scalar(1);
                        zt =
                            (1 - w)*r.profile[i - 1].second()
                          + w*r.profile[i].second();
                        break;
                    }
                }
                hi = min(hi, zt);
            }

            const scalar share =
                max(min(z1, hi) - max(z0, lo), scalar(0))/max(dz, VSMALL);

            if (share <= 0)
            {
                continue;
            }

            scalar bq = r.b;

            if (r.bKC > 0)
            {
                const scalar KC =
                    max(mag(U[celli]), scalar(0.01))*r.period/r.kcLength;
                bq = r.bKC*(1 + 7.5/KC);
            }

            a[celli] += share*r.a;
            if (r.horizontal)
            {
                bh[celli] += share*bq;
            }
            else
            {
                b[celli] += share*bq;
            }
            I[celli] += share*r.I;
            f[celli] = min(f[celli] + share, scalar(1));
            solid[celli] += share*(1 - r.n);

            if (resTurbOn)
            {
                const scalar magU = mag(U[celli]);

                if (r.Cfk > 0 || r.Cfe > 0)
                {
                    // Work of the quadratic drag on the stems
                    const scalar uD =
                        r.horizontal
                      ? mag(U[celli] - (U[celli] & up)*up)
                      : magU;
                    const scalar Pv = share*bq*pow3(uD);
                    tSk[celli] += r.Cfk*Pv;
                    tSeLin[celli] += r.Cfe*Pv;
                }

                if (r.epsInfC > 0)
                {
                    const scalar kInf = r.kInfC*sqr(magU);
                    const scalar epsInf = r.epsInfC*pow3(magU);
                    tSk[celli] += share*epsInf;
                    tSeAbs[celli] +=
                        share*1.92*sqr(epsInf)/max(kInf, scalar(1e-12));
                }
            }
        }
    }

    resFraction.correctBoundaryConditions();

    // Porosity at the free surface: the top cell of each column
    const labelUList& topCells = mesh.boundary()[surfaceID].faceCells();

    forAll(topCells, i)
    {
        colStorage[i] = max(1 - solid[topCells[i]], scalar(0.05));
    }
}
