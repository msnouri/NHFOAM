// Wave breaking: the breaking columns, their breaking age and the breaking
// eddy viscosity.
//   onset           d(eta)/dt > alpha sqrt(g D)                 (etaT)
//                   u_s.n > Bkin C                              (kinematic)
//                   u_s the horizontal velocity of the surface cell, C the
//                   crest speed and n the direction of propagation, both
//                   from the front faces around the column (C = d(eta)/dt
//                   over |grad(eta)|), or C = sqrt(g D) if there are none
//   persistence     for columns that were breaking: d(eta)/dt > eta_t*
//                   (persistence threshold), or d(eta)/dt > 0, i.e. until
//                   the crest has passed (persistence crest; SWASH), or
//                   through the whole wave (persistence wave): over the
//                   crest, down the back and under the next front, until a
//                   crest passes whose front never rose faster than
//                   beta sqrt(g D); a column next to a breaking column
//                   joins above beta sqrt(g D)
//                   With newWave (default) a wave that arrives from
//                   columns that are not breaking has to meet the onset
//                   itself: the breaking column is released when the
//                   trough of that wave passes, and next to a breaking
//                   column the onset and the question which column lies
//                   ahead are decided on means over the neighbours
//                     eta_t* = beta sqrt(g D)                   (default)
//                     eta_t* = [beta + (betaFinal - beta) min(age/T*, 1)]
//                              sqrt(g D),  T* = Tstar sqrt(D/g)
//                   (with betaFinal; Kennedy et al. 2000 start at the onset
//                   threshold, beta = alpha).  A column next to an older
//                   breaker takes over its age, so the age is that of the
//                   breaking event and travels with the wave.
//   front age       a_f, the time since the wave over a column started
//                   to break: carried by the steep front (persistence
//                   wave: phase 2; otherwise the breaking age), kept behind
//                   the crest until the next front; verticalViscosity,
//                   rollerStress and rollerFlux grow with it as
//                   min(a_f/T*, 1)
//   roller stress   tau/rho = R 3/4 g a^2 d(eta)/dt/(D c) on the cells above
//                   the trough of a rising breaking front (the roller),
//                   -tau/(rho D) on the whole column (a the rise since the
//                   trough)
//   roller flux     the roller passes a rising breaking front at the rate
//                   A 2 a d(eta)/dt (A H^2 per wave); its running mean over
//                   rollerTime sqrt(D/g) is carried by the surface layer
//                   (updateRollerFlux.H)
//   eddy viscosity  nu_b = B delta^2 D d(eta)/dt,
//                   B = min(max(d(eta)/dt/eta_t* - 1, 0), 1)   (kennedy)
//                   nu_b = nufac D^2 |S_h| in the breaking columns, S_h the
//                   horizontal strain rate (depth; SWASH's BREAK command)
// d(eta)/dt is taken from the last two time levels.  The same rules with
// the defaults (etaT, fixed beta) are the hydrostatic front approximation of
// Smit, Zijlema & Stelling (2013).
{
    const boolList wasBreaking(colBreaking);
    const labelList wasPhase(colPhase);
    colPhase = 0;
    const scalarField age0(colAge);
    const label nCol = colBreaking.size();

    colBreaking = false;
    colHydro = false;
    colAge = 0;
    colNuB = 0;
    colNuV = 0;
    if (brkRoller > 0)
    {
        rollerForce.primitiveFieldRef() = Zero;
    }
    if (brkKFluxOn)
    {
        kBreakingSourcePtr().primitiveFieldRef() = 0;
    }
    if (brkKLengthOn)
    {
        omegaBreakingSurfacePtr().primitiveFieldRef() = 0;
    }

    // Columns that started to break in this step: by the onset itself,
    // and by joining a breaking neighbour (for the log)
    label nOnsetNew = 0, nJoinNew = 0;
    boundBox bbOnsetNew, bbJoinNew;

    if (nEtaLevels >= 2)
    {
        const scalar dt0 = runTime.deltaT0Value();
        const scalarField& zb = columns.columnBottomZ();
        const labelListList& nbrs = columns.columnNeighbours();
        const boolList noWetMask;
        const boolList& wet = (wetDry.active() ? wetDry.colWet() : noWetMask);

        scalarField etaT(nCol), Dc(nCol), cc(nCol);
        forAll(etaT, coli)
        {
            etaT[coli] = (etaN[coli] - etaNm1[coli])/dt0;
            Dc[coli] = max(etaN[coli] - zb[coli], scalar(0));
            cc[coli] = Foam::sqrt(gMag*Dc[coli]);
        }

        // Persistence threshold eta_t* of a column for breaking age a
        auto threshold = [&](const label coli, const scalar a)
        {
            if (!brkAgeing)
            {
                return hfaBeta*cc[coli];
            }

            const scalar Ts = brkTstar*Foam::sqrt(Dc[coli]/gMag);
            const scalar s = (Ts > VSMALL ? min(a/Ts, scalar(1)) : scalar(1));

            return (hfaBeta + (brkBetaFinal - hfaBeta)*s)*cc[coli];
        };

        // Sum of a column quantity over the neighbouring columns, one
        // term for every shared face, also across processor boundaries
        auto nbSum = [&]
        (
            const scalarField& f,
            scalarField& sumNb,
            scalarField& nNb
        )
        {
            const labelList& cellCol = columns.cellColumn();
            const labelUList& own = mesh.owner();
            const labelUList& nei = mesh.neighbour();
            sumNb = 0;
            nNb = 0;

            forAll(nei, facei)
            {
                const label a = cellCol[own[facei]];
                const label b = cellCol[nei[facei]];
                if (a != b)
                {
                    sumNb[a] += f[b];
                    nNb[a] += 1;
                    sumNb[b] += f[a];
                    nNb[b] += 1;
                }
            }

            columns.setCellValues(f, brkExchange.primitiveFieldRef());
            brkExchange.correctBoundaryConditions();
            forAll(mesh.boundary(), patchi)
            {
                const fvPatch& fvp = mesh.boundary()[patchi];
                if (!fvp.coupled())
                {
                    continue;
                }
                const scalarField nb
                (
                    brkExchange.boundaryField()[patchi].patchNeighbourField()
                );
                const labelUList& fc = fvp.faceCells();
                forAll(fc, i)
                {
                    sumNb[cellCol[fc[i]]] += nb[i];
                    nNb[cellCol[fc[i]]] += 1;
                }
            }
        };

        // Onset
        boolList onset(nCol, false);

        if (kinematicOnset)
        {
            // Horizontal velocity of the surface cells
            const scalarField ux(columns.columnValues(U.primitiveField().component(0)));
            const scalarField uy(columns.columnValues(U.primitiveField().component(1)));

            // Surface slope of each column
            const volVectorField gradEta(fvc::grad(eta));
            const scalarField gx
            (
                columns.columnValues(gradEta.primitiveField().component(0))
            );
            const scalarField gy
            (
                columns.columnValues(gradEta.primitiveField().component(1))
            );

            // Crest speed and direction from the wave faces around each
            // column (the column and two rings of neighbours): for a wave of
            // permanent form d(eta)/dt = C |grad(eta)| on the front face, so
            //     C = sum(d(eta)/dt) / sum(|grad(eta)|),
            //     n = -sum(grad(eta)) / |sum(grad(eta))|
            // over the front-face columns (d(eta)/dt > 0, slope above
            // crestSlope).  Without such columns C = sqrt(g D).
            forAll(onset, coli)
            {
                labelHashSet ring(16);
                ring.insert(coli);
                for (const label n1 : nbrs[coli])
                {
                    ring.insert(n1);
                    for (const label n2 : nbrs[n1])
                    {
                        ring.insert(n2);
                    }
                }

                scalar sumEtaT = 0, sumSlope = 0;
                vector dir(Zero);

                for (const label cj : ring)
                {
                    const scalar slope = Foam::sqrt(sqr(gx[cj]) + sqr(gy[cj]));

                    if (etaT[cj] > 0 && slope > brkCrestSlope)
                    {
                        sumEtaT += etaT[cj];
                        sumSlope += slope;
                        dir -= vector(gx[cj], gy[cj], 0);
                    }
                }

                scalar C = cc[coli];
                scalar un = Foam::sqrt(sqr(ux[coli]) + sqr(uy[coli]));

                if (sumSlope > VSMALL && mag(dir) > VSMALL)
                {
                    C = sumEtaT/sumSlope;
                    dir /= mag(dir);
                    un = ux[coli]*dir.x() + uy[coli]*dir.y();

                    if (brkCurrentFrame)
                    {
                        // On a current the criterion holds in the frame
                        // that moves with it: the depth-averaged velocity
                        // of the column is taken off both sides (for
                        // waves that are not long, k h > 2 or so, where
                        // the depth average of the orbital velocity is
                        // small)
                        vector um(Zero);
                        scalar vol = 0;
                        for (const label ci : columns.columnCells()[coli])
                        {
                            um += mesh.V()[ci]*U[ci];
                            vol += mesh.V()[ci];
                        }
                        const scalar umn = (um & dir)/max(vol, VSMALL);
                        un -= umn;
                        C -= umn;
                    }
                }

                onset[coli] = (un > brkBkin*C);
            }
        }
        else if (slopeOnset)
        {
            // Steepness-limited breaking (deep water, opposing currents):
            // the front of the wave is steeper than slopeOn
            const volVectorField gradEta(fvc::grad(eta));
            const scalarField gx
            (
                columns.columnValues(gradEta.primitiveField().component(0))
            );
            const scalarField gy
            (
                columns.columnValues(gradEta.primitiveField().component(1))
            );
            forAll(onset, coli)
            {
                onset[coli] =
                    etaT[coli] > 0
                 && Foam::sqrt(sqr(gx[coli]) + sqr(gy[coli])) > brkSlopeOn;
            }
        }
        else
        {
            forAll(onset, coli)
            {
                onset[coli] = (etaT[coli] > hfaAlpha*cc[coli]);
            }

            if (brkWholeWave && brkNewWave)
            {
                // Where a wave runs from non-hydrostatic into hydrostatic
                // columns, its crest piles up on the last non-hydrostatic
                // column, which then rises faster than the wave itself
                // and would start breaking: the region would move one
                // column seawards with every wave.  Next to a breaking
                // column the onset is therefore tested on the mean rise
                // of the column and its neighbours.
                scalarField brk(nCol, 0);
                forAll(brk, coli)
                {
                    brk[coli] = (wasBreaking[coli] ? 1 : 0);
                }
                scalarField nBrk(nCol), sumT(nCol), nNb(nCol);
                nbSum(brk, nBrk, nNb);
                nbSum(etaT, sumT, nNb);

                forAll(onset, coli)
                {
                    if
                    (
                        onset[coli] && !wasBreaking[coli]
                     && nBrk[coli] > 0 && nNb[coli] > 0
                    )
                    {
                        onset[coli] =
                            (etaT[coli] + 2*sumT[coli]/nNb[coli])/3
                          > hfaAlpha*cc[coli];
                    }
                }
            }
        }

        // The surface that decides which of two columns lies ahead is
        // the mean over the column and its neighbours (weighted by the
        // number of shared faces, also across processor boundaries).  The
        // last non-breaking column next to a hydrostatic one sits up to a
        // centimetre low; with the surface of the column itself it looked
        // like a column ahead of the front and joined, and the breaking
        // region moved one column seawards with every wave.
        scalarField etaS(etaN);
        if (brkWholeWave && brkNewWave)
        {
            scalarField sumNb(nCol), nNb(nCol);
            nbSum(etaN, sumNb, nNb);

            forAll(etaS, coli)
            {
                // the column counts as much as the mean of its neighbours
                // counts for two: a three-point mean in a flume
                if (nNb[coli] > 0)
                {
                    etaS[coli] =
                        (etaN[coli] + 2*sumNb[coli]/nNb[coli])/3;
                }
            }
        }

        // The highest (averaged) surface among the neighbours with a
        // property, also across processor boundaries
        auto nbMax = [&](const boolList& has, scalarField& out)
        {
            scalarField f(nCol, -GREAT);
            forAll(f, coli)
            {
                if (has[coli])
                {
                    f[coli] = etaS[coli];
                }
            }
            out = -GREAT;

            const labelList& cellCol = columns.cellColumn();
            const labelUList& own = mesh.owner();
            const labelUList& nei = mesh.neighbour();
            forAll(nei, facei)
            {
                const label a = cellCol[own[facei]];
                const label b = cellCol[nei[facei]];
                if (a != b)
                {
                    out[a] = max(out[a], f[b]);
                    out[b] = max(out[b], f[a]);
                }
            }

            columns.setCellValues(f, brkExchange.primitiveFieldRef());
            brkExchange.correctBoundaryConditions();
            forAll(mesh.boundary(), patchi)
            {
                const fvPatch& fvp = mesh.boundary()[patchi];
                if (!fvp.coupled())
                {
                    continue;
                }
                const scalarField nb
                (
                    brkExchange.boundaryField()[patchi].patchNeighbourField()
                );
                const labelUList& fc = fvp.faceCells();
                forAll(fc, i)
                {
                    const label c = cellCol[fc[i]];
                    out[c] = max(out[c], nb[i]);
                }
            }
        };

        // The largest value of f among the neighbouring columns (sharing a
        // face, also across processor boundaries); -GREAT without
        // neighbours
        auto nbMaxOf = [&](const scalarField& f, scalarField& out)
        {
            out = -GREAT;

            const labelList& cellCol = columns.cellColumn();
            const labelUList& own = mesh.owner();
            const labelUList& nei = mesh.neighbour();
            forAll(nei, facei)
            {
                const label a = cellCol[own[facei]];
                const label b = cellCol[nei[facei]];
                if (a != b)
                {
                    out[a] = max(out[a], f[b]);
                    out[b] = max(out[b], f[a]);
                }
            }

            columns.setCellValues(f, brkExchange.primitiveFieldRef());
            brkExchange.correctBoundaryConditions();
            forAll(mesh.boundary(), patchi)
            {
                const fvPatch& fvp = mesh.boundary()[patchi];
                if (!fvp.coupled())
                {
                    continue;
                }
                const scalarField nb
                (
                    brkExchange.boundaryField()[patchi].patchNeighbourField()
                );
                const labelUList& fc = fvp.faceCells();
                forAll(fc, i)
                {
                    const label c = cellCol[fc[i]];
                    out[c] = max(out[c], nb[i]);
                }
            }
        };

        // upBrk: a breaking neighbour lies behind a rising column, i.e.
        // the wave arrives at the column as a breaking wave.
        // colAhead: the column rises ahead of a breaking front.  The
        // mark starts at the columns with a steep breaking front and
        // moves one column per time step down the front to the trough.
        scalarField upBrk(nCol, -GREAT);
        if (brkWholeWave && brkNewWave)
        {
            nbMax(wasBreaking, upBrk);

            boolList src(nCol, false);
            forAll(src, coli)
            {
                src[coli] =
                    colAhead[coli]
                 || (wasBreaking[coli] && wasPhase[coli] == 2);
            }
            scalarField upFront(nCol);
            nbMax(src, upFront);
            forAll(colAhead, coli)
            {
                colAhead[coli] =
                    etaT[coli] > 0 && upFront[coli] > etaS[coli];
            }
        }

        // Breaking columns and their age
        forAll(colBreaking, coli)
        {
            if (wet.size() && !wet[coli])
            {
                continue;
            }

            if (wasBreaking[coli])
            {
                const scalar a = age0[coli] + dt0;
                bool keep;

                if (brkWholeWave)
                {
                    // The column stays breaking over the crest, down the
                    // back of the wave and under the next front, and is
                    // released at the next crest if that front never rose
                    // faster than beta sqrt(g D) (the wave has reformed).
                    // Phase: 1 rising, no steep front yet; 2 rising with a
                    // steep front; 3 behind the crest.
                    const bool steep = etaT[coli] > hfaBeta*cc[coli];

                    // A wave that arrives from columns that are not
                    // breaking is a new wave and has to meet the onset
                    // itself: the column is released as soon as its
                    // surface rises again and no breaking neighbour has a
                    // higher surface, i.e. when the trough of that wave
                    // passes, unless a breaking front follows (colAhead).
                    // Without this the seaward edge of a breaking
                    // region would hold for every later wave whose front
                    // rises faster than beta sqrt(g D).
                    if
                    (
                        brkNewWave
                     && wasPhase[coli] != 2
                     && etaT[coli] > 0
                     && !(upBrk[coli] > etaS[coli])
                     && !colAhead[coli]
                    )
                    {
                        keep = false;
                    }
                    else
                    // behind the crest, a rise slower than brkRise times
                    // the joining threshold is not a new front
                    if
                    (
                        etaT[coli]
                      > (wasPhase[coli] == 3 ? brkRise*hfaBeta*cc[coli] : 0)
                    )
                    {
                        keep = true;
                        colPhase[coli] =
                        (
                            (steep || wasPhase[coli] == 2) ? 2 : 1
                        );
                    }
                    else
                    {
                        keep = (wasPhase[coli] != 1);
                        colPhase[coli] = (keep ? 3 : 0);
                    }
                }
                else
                {
                    keep =
                        etaT[coli]
                      > (brkToCrest ? scalar(0) : threshold(coli, a));
                }

                if (onset[coli] || keep)
                {
                    colBreaking[coli] = true;
                    colAge[coli] = a;

                    if (onset[coli])
                    {
                        colPhase[coli] = 2;
                    }
                }
            }
            else if (onset[coli])
            {
                colBreaking[coli] = true;
                colPhase[coli] = 2;
            }
        }

        // Spread to neighbouring columns on the wave front.  A column joins
        // a breaking neighbour above the threshold of a new breaker,
        // beta sqrt(g D): with the lower threshold of an old breaker the
        // breaking region would creep along the crests of oblique waves
        // into deep water.  A breaking or joining column takes over the age
        // of an older breaking neighbour, so the age is that of the breaking
        // event and travels with the wave.
        // Join (or take the age of) a breaking neighbour of age aNb
        // With persistence wave the breaking columns outlast the front, so
        // a new column joins only ahead of a steep front: next to a column
        // of phase 2 with a higher surface (frontNb, etaNb).  Otherwise the
        // breaking region would grow seawards, to where the fronts reach
        // beta instead of alpha.
        auto join = [&]
        (
            const label coli,
            const scalar aNb,
            const bool frontNb,
            const scalar etaNb
        )
        {
            if (aNb < 0 || (wet.size() && !wet[coli]))
            {
                return false;
            }

            const scalar a = (colBreaking[coli] ? colAge[coli] : scalar(-1));

            if
            (
                aNb > a
             && (
                    colBreaking[coli]
                 || (
                        etaT[coli] > threshold(coli, 0)
                     && (
                            !brkWholeWave
                         || (frontNb && etaS[coli] < etaNb)
                        )
                    )
                )
            )
            {
                if (!colBreaking[coli])
                {
                    colPhase[coli] = 2;     // joins on a steep front
                }
                colBreaking[coli] = true;
                colAge[coli] = aNb;
                return true;
            }

            return false;
        };

        // Sweeps over the local columns until nothing changes
        auto spreadLocally = [&]()
        {
            bool changed = true;
            label sweep = 0;

            while (changed && sweep++ < nCol)
            {
                changed = false;

                forAll(colBreaking, coli)
                {
                    const labelList& nb = nbrs[coli];

                    forAll(nb, i)
                    {
                        const label cn = nb[i];

                        if
                        (
                            colBreaking[cn]
                         && join(coli, colAge[cn], colPhase[cn] == 2, etaS[cn])
                        )
                        {
                            changed = true;
                        }
                    }
                }
            }
        };

        spreadLocally();

        // Across processor boundaries: exchange the age of the breaking
        // columns (-1: not breaking) through the coupled patches, join, and
        // repeat the local sweeps until nothing changes anywhere
        if (Pstream::parRun())
        {
            const labelList& cellCol = columns.cellColumn();

            for (label iter = 0; iter < 1000; ++iter)
            {
                // the surface of the neighbours, then the phase and the age
                scalarField colA(etaS);
                columns.setCellValues(colA, brkExchange.primitiveFieldRef());
                brkExchange.correctBoundaryConditions();
                PtrList<scalarField> nbEta(mesh.boundary().size());
                PtrList<scalarField> nbPhase(mesh.boundary().size());
                forAll(mesh.boundary(), patchi)
                {
                    if (mesh.boundary()[patchi].coupled())
                    {
                        nbEta.set
                        (
                            patchi,
                            brkExchange.boundaryField()[patchi]
                           .patchNeighbourField()
                        );
                    }
                }

                forAll(colA, coli)
                {
                    colA[coli] = colPhase[coli];
                }
                columns.setCellValues(colA, brkExchange.primitiveFieldRef());
                brkExchange.correctBoundaryConditions();
                forAll(mesh.boundary(), patchi)
                {
                    if (mesh.boundary()[patchi].coupled())
                    {
                        nbPhase.set
                        (
                            patchi,
                            brkExchange.boundaryField()[patchi]
                           .patchNeighbourField()
                        );
                    }
                }

                colA = -1;
                forAll(colBreaking, coli)
                {
                    if (colBreaking[coli])
                    {
                        colA[coli] = colAge[coli];
                    }
                }
                columns.setCellValues(colA, brkExchange.primitiveFieldRef());
                brkExchange.correctBoundaryConditions();

                bool changed = false;

                forAll(mesh.boundary(), patchi)
                {
                    const fvPatch& fvp = mesh.boundary()[patchi];

                    if (!fvp.coupled())
                    {
                        continue;
                    }

                    const scalarField nbA
                    (
                        brkExchange.boundaryField()[patchi]
                       .patchNeighbourField()
                    );
                    const labelUList& fc = fvp.faceCells();

                    forAll(fc, i)
                    {
                        if
                        (
                            join
                            (
                                cellCol[fc[i]],
                                nbA[i],
                                nbPhase[patchi][i] > 1.5
                             && nbPhase[patchi][i] < 2.5,
                                nbEta[patchi][i]
                            )
                        )
                        {
                            changed = true;
                        }
                    }
                }

                if (changed)
                {
                    spreadLocally();
                }

                if (!returnReduce(changed, orOp<bool>()))
                {
                    break;
                }
            }
        }

        // Hydrostatic columns: with hydrostaticDelay the rising front of a
        // young breaker keeps the non-hydrostatic pressure, which holds up
        // its crest (README 6.39)
        forAll(colBreaking, coli)
        {
            colHydro[coli] =
                colBreaking[coli]
             && (
                    brkHydroDelay <= 0
                 || colPhase[coli] != 2
                 || colAge[coli] >= brkHydroDelay*Foam::sqrt(Dc[coli]/gMag)
                );
        }

        forAll(colBreaking, coli)
        {
            if (colBreaking[coli] && !wasBreaking[coli])
            {
                if (onset[coli])
                {
                    ++nOnsetNew;
                    bbOnsetNew.add(columns.columnCentre()[coli]);
                }
                else
                {
                    ++nJoinNew;
                    bbJoinNew.add(columns.columnCentre()[coli]);
                }
            }
        }

        // Breaking eddy viscosity: the mixing length of SWASH's BREAK
        // command, nu_b = nufac D^2 |S_h| with the horizontal strain rate of
        // the column, S_h^2 = c (u_x^2 + v_y^2) + (u_y + v_x)^2, c = 2 (c = 1
        // in two dimensions, where SWASH has |u_x|)
        if (breakingVisc && brkDepthVisc)
        {
            const volTensorField gradU(fvc::grad(U));
            const scalarField& Vc = mesh.V();
            const labelListList& colCells = columns.columnCells();
            const scalar cN = (mesh.nSolutionD() == 3 ? 2 : 1);

            forAll(colNuB, coli)
            {
                if (!colBreaking[coli])
                {
                    continue;
                }

                scalar s = 0, v = 0;
                for (const label celli : colCells[coli])
                {
                    const tensor& g = gradU[celli];
                    s +=
                        Vc[celli]
                       *Foam::sqrt
                        (
                            cN*(sqr(g.xx()) + sqr(g.yy()))
                          + sqr(g.xy() + g.yx())
                        );
                    v += Vc[celli];
                }

                colNuB[coli] = brkNuFac*sqr(Dc[coli])*s/max(v, VSMALL);
            }
        }

        // Breaking eddy viscosity (Kennedy et al. 2000)
        if (breakingVisc && !brkDepthVisc)
        {
            forAll(colNuB, coli)
            {
                if (colBreaking[coli] && etaT[coli] > 0)
                {
                    const scalar ts = threshold(coli, colAge[coli]);
                    const scalar B =
                        (
                            ts > VSMALL
                          ? min(max(etaT[coli]/ts - 1, scalar(0)), scalar(1))
                          : scalar(0)
                        );

                    colNuB[coli] = B*sqr(brkDelta)*Dc[coli]*etaT[coli];
                }
            }
        }

        // Eddy viscosity of a steepening front before the onset
        // (alphaVisc): in the columns that do not break, the ramp of
        // Kennedy et al. (2000) from alphaVisc sqrt(g D),
        //     nu = B delta^2 D d(eta)/dt,
        //     B = min(max(d(eta)/dt/(alphaVisc sqrt(g D)) - 1, 0), 1),
        // so that the crest of a wave that steepens towards the onset
        // loses energy before it turns hydrostatic
        if (breakingVisc && brkAlphaVisc > 0)
        {
            forAll(colNuB, coli)
            {
                if
                (
                    colBreaking[coli]
                 || (wet.size() && !wet[coli])
                 || etaT[coli] <= 0
                )
                {
                    continue;
                }
                const scalar ts = brkAlphaVisc*cc[coli];
                const scalar B =
                (
                    ts > VSMALL
                  ? min(max(etaT[coli]/ts - 1, scalar(0)), scalar(1))
                  : scalar(0)
                );
                colNuB[coli] = B*sqr(brkDelta)*Dc[coli]*etaT[coli];
            }
        }

        // Age of the breaking front (verticalViscosity, rollerStress).  With
        // persistence wave the breaking columns outlast the front, and the
        // breaking age of a column next to an older breaking region is that
        // of the region; the age of the front instead travels with the
        // steep front (phase 2): a column of the front takes the oldest age
        // of itself and of its neighbours that were on the front the step
        // before, a new front starts at zero, and behind the crest a column
        // keeps the age of the last front until the next one arrives.
        // Otherwise the breaking columns are the front and the breaking age
        // is its age.
        if (brkFrontAgeOn)
        {
            if (brkWholeWave)
            {
                scalarField fa(nCol, -1);
                forAll(fa, coli)
                {
                    if (wasBreaking[coli] && wasPhase[coli] == 2)
                    {
                        fa[coli] = colFrontAge[coli] + dt0;
                    }
                }
                scalarField faNb(nCol);
                nbMaxOf(fa, faNb);

                forAll(colFrontAge, coli)
                {
                    if (!colBreaking[coli])
                    {
                        colFrontAge[coli] = 0;
                    }
                    else if (colPhase[coli] == 2)
                    {
                        colFrontAge[coli] =
                            max(max(fa[coli], faNb[coli]), scalar(0));
                    }
                }
            }
            else
            {
                forAll(colFrontAge, coli)
                {
                    colFrontAge[coli] = (colBreaking[coli] ? colAge[coli] : 0);
                }
            }
        }

        // Growth of the breaking turbulence with the age of the front
        auto frontGrowth = [&](const label coli)
        {
            const scalar Ts = brkTstar*Foam::sqrt(Dc[coli]/gMag);
            return
            (
                Ts > VSMALL
              ? min(colFrontAge[coli]/Ts, scalar(1))
              : scalar(1)
            );
        };

        // Eddy viscosity between the layers of the breaking columns
        // (verticalViscosity), M D sqrt(g D), grown with the front age
        if (breakingVisc && brkVertM > 0)
        {
            forAll(colNuV, coli)
            {
                if (colBreaking[coli])
                {
                    colNuV[coli] =
                        frontGrowth(coli)*brkVertM*Dc[coli]*cc[coli];
                }
            }
        }

        // Roller stress (rollerStress): in a rising breaking front
        // tau/rho = R 3/4 g a^2 d(eta)/dt/(D c), a the rise since the last
        // trough, in the direction of the front, -grad(eta).  It goes to
        // the roller, the cells above the trough level (at least the
        // surface cell) that move slower than the crest, sqrt(g D), along
        // the front, as a force per unit mass tau/h_r over their height h_r,
        // and the same momentum is taken from the column as a whole.  The
        // velocity it gives the roller in one step is held below a tenth
        // of sqrt(g D).
        // Roller flux (rollerFlux): in the same fronts the roller passes the
        // column at the rate A 2 a d(eta)/dt along the front, grown with the
        // age of the front (A H^2 per wave); each column keeps its running
        // mean over rollerTime sqrt(D/g) (updateRollerFlux.H carries it).
        // Turbulence through the surface (kSurfaceFlux): in the same fronts a
        // share C of the energy the front dissipates, C 3/4 g a^2
        // d(eta)/dt/D per unit area and density, grown with the age of the
        // front, is a source of k in the surface cell of the column.
        if (brkRoller > 0 || brkRollerFluxOn || brkKFluxOn)
        {
            vectorField qRoller(nCol, Zero);
            scalarField mRoller(nCol, 0);
            const volVectorField gradEta(fvc::grad(eta));
            const scalarField gx
            (
                columns.columnValues(gradEta.primitiveField().component(0))
            );
            const scalarField gy
            (
                columns.columnValues(gradEta.primitiveField().component(1))
            );
            const labelListList& colCells = columns.columnCells();
            const scalarField& colA = columns.columnArea();
            const scalarField& Vc = mesh.V();
            const vectorField& Cc = mesh.C();
            const scalar dt = runTime.deltaTValue();

            forAll(colEtaTrough, coli)
            {
                if (etaT[coli] <= 0)
                {
                    colEtaTrough[coli] = etaN[coli];
                }

                if
                (
                    !colBreaking[coli]
                 || etaT[coli] <= 0
                 || (brkWholeWave && colPhase[coli] != 2)
                 || Dc[coli] <= minDepth
                )
                {
                    continue;
                }

                vector n(-gx[coli], -gy[coli], 0);
                const scalar magN = mag(n);
                if (magN < VSMALL)
                {
                    continue;
                }
                n /= magN;

                const scalar a = max(etaN[coli] - colEtaTrough[coli], scalar(0));
                if (brkKFluxOn)
                {
                    const label cs = colCells[coli][0];
                    kBreakingSourcePtr().primitiveFieldRef()[cs] =
                        frontGrowth(coli)*brkKFlux*0.75*gMag*sqr(a)
                       *etaT[coli]/Dc[coli]*colA[coli]/Vc[cs];
                    if (brkKLengthOn)
                    {
                        // omega of the mixing length kappa (L a + dz/2),
                        // with Cmu^(1/4) kappa = 0.5477 x 0.41
                        const scalar kc =
                            mesh.lookupObject<volScalarField>("k")[cs];
                        omegaBreakingSurfacePtr().primitiveFieldRef()[cs] =
                            Foam::sqrt(max(kc, scalar(0)))
                           /(
                                0.5477*0.41
                               *(brkKLength*a + 0.5*Vc[cs]/colA[coli])
                            );
                    }
                }
                if (brkRollerFluxOn)
                {
                    qRoller[coli] =
                        brkRollerFlux*2*a*etaT[coli]*frontGrowth(coli)*n;

                    // momentum flux of the roller relative to the water
                    // under it (rollerMomentum, form front)
                    if (brkRollerMomentum > 0 && !brkRollerMomentumMean)
                    {
                        const scalar c = Foam::sqrt(gMag*Dc[coli]);
                        const scalar w =
                            max(c - (U[colCells[coli][0]] & n), scalar(0));
                        mRoller[coli] = mag(qRoller[coli])*sqr(w)/c;
                    }
                }
                if (brkRoller <= 0)
                {
                    continue;
                }
                const labelList& cl = colCells[coli];
                scalar hr = 0;
                forAll(cl, k)
                {
                    const label celli = cl[k];
                    if (k > 0 && Cc[celli].z() <= colEtaTrough[coli])
                    {
                        break;
                    }
                    if ((U[celli] & n) < cc[coli])
                    {
                        hr += Vc[celli]/colA[coli];
                    }
                }
                if (hr <= VSMALL)
                {
                    continue;
                }
                const scalar tau = min
                (
                    frontGrowth(coli)*brkRoller*0.75*gMag*sqr(a)*etaT[coli]
                   /(Dc[coli]*cc[coli]),
                    0.1*cc[coli]*hr/dt
                );

                for (const label celli : cl)
                {
                    rollerForce[celli] = -tau/Dc[coli]*n;
                }
                forAll(cl, k)
                {
                    const label celli = cl[k];
                    if (k > 0 && Cc[celli].z() <= colEtaTrough[coli])
                    {
                        break;
                    }
                    if ((U[celli] & n) < cc[coli])
                    {
                        rollerForce[celli] += tau/hr*n;
                    }
                }
            }

            if (brkRollerFluxOn)
            {
                forAll(colRollerQ, coli)
                {
                    const scalar Tr =
                        brkRollerTime*Foam::sqrt(max(Dc[coli], minDepth)/gMag);
                    colRollerQ[coli] +=
                        min(dt/Tr, scalar(1))
                       *(qRoller[coli] - colRollerQ[coli]);
                    if (brkRollerMomentum > 0 && !brkRollerMomentumMean)
                    {
                        colRollerM[coli] +=
                            min(dt/Tr, scalar(1))
                           *(mRoller[coli] - colRollerM[coli]);
                    }
                    if (wetDry.active() && !wet[coli])
                    {
                        colRollerQ[coli] = Zero;
                        colRollerM[coli] = 0;
                    }
                }
            }
        }
    }

    // Caps of the breaking eddy viscosity (nuLimit, nuMax)
    label nCapped = 0;
    if (breakingVisc && (brkNuLimit > 0 || brkNuMax > 0))
    {
        const scalarField& colA = columns.columnArea();
        const scalar dt = runTime.deltaTValue();

        // Thickness of a two-dimensional mesh in its empty direction
        scalar thickness = 0;
        if (mesh.nSolutionD() == 2)
        {
            const Vector<label>& gD = mesh.geometricD();
            forAll(gD, d)
            {
                if (gD[d] == -1)
                {
                    thickness = mesh.bounds().span()[d];
                }
            }
        }

        forAll(colNuB, coli)
        {
            scalar cap = GREAT;
            if (brkNuLimit > 0)
            {
                // 1/(2 dt sum(1/dx_i^2)): in two dimensions dx = column
                // area/thickness; in three, square columns (dx^2 = dy^2 =
                // column area)
                cap =
                    brkNuLimit
                   *(
                        thickness > 0
                      ? sqr(colA[coli]/thickness)/(2*dt)
                      : colA[coli]/(4*dt)
                    );
            }
            if (brkNuMax > 0)
            {
                cap = min(cap, brkNuMax);
            }
            if (colNuB[coli] > cap)
            {
                colNuB[coli] = cap;
                ++nCapped;
            }
        }
        reduce(nCapped, sumOp<label>());
    }

    label nBreaking = 0;
    boundBox bb;
    forAll(colBreaking, coli)
    {
        if (colBreaking[coli])
        {
            ++nBreaking;
            bb.add(columns.columnCentre()[coli]);
        }
    }

    reduce(nBreaking, sumOp<label>());
    bb.reduce();

    Info<< "Breaking columns: " << nBreaking;
    if (nBreaking)
    {
        Info<< " in " << bb.min() << " - " << bb.max();
    }
    if (breakingVisc)
    {
        Info<< ", max nu_b " << gMax(colNuB);
        if (brkNuLimit > 0 || brkNuMax > 0)
        {
            Info<< ", capped in " << nCapped;
        }
    }
    reduce(nOnsetNew, sumOp<label>());
    reduce(nJoinNew, sumOp<label>());
    if (nOnsetNew)
    {
        bbOnsetNew.reduce();
        Info<< ", new by onset " << nOnsetNew << " in " << bbOnsetNew.min()
            << " - " << bbOnsetNew.max();
    }
    if (nJoinNew)
    {
        bbJoinNew.reduce();
        Info<< ", joined " << nJoinNew << " in " << bbJoinNew.min()
            << " - " << bbJoinNew.max();
    }
    Info<< endl;

    // Breaking indicator and eddy viscosity in the cells
    scalarField colB(nCol, 0);
    forAll(colBreaking, coli)
    {
        if (colBreaking[coli])
        {
            colB[coli] = (brkWholeWave ? max(colPhase[coli], 1) : 1);
        }
        else if (colAhead[coli])
        {
            colB[coli] = 0.25;
        }
    }
    columns.setCellValues(colB, breaking.primitiveFieldRef());
    breaking.correctBoundaryConditions();

    if (breakingVisc)
    {
        columns.setCellValues(colNuB, nuBreaking.primitiveFieldRef());
        nuBreaking.correctBoundaryConditions();
    }

    if (breakingVisc && brkVertM > 0)
    {
        columns.setCellValues(colNuV, nuBreakingV.primitiveFieldRef());
        nuBreakingV.correctBoundaryConditions();
    }
}
