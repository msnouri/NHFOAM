// Free-surface and derived fields at the end of the time step
{
    columns.setCellValues(etaCol, eta.primitiveFieldRef());
    eta.correctBoundaryConditions();

    q = p_rgh - magg*eta;
    p = p_rgh + (g & mesh.C());

    // Rate of the free surface at the new level (Crank-Nicolson)
    if (crankNicolson)
    {
        etaDot = (etaCol - etaHat)/aEff;
    }

    const scalarField depth(etaCol - columns.columnBottomZ());
    const scalar volume = gSum(columns.columnArea()*depth);

    Info<< "Free surface: eta min/max = " << gMin(etaCol) << " / "
        << gMax(etaCol) << ", min depth = " << gMin(depth)
        << ", water volume change = " << volume - volume0 << endl;

    if (!wetDry.active() && gMin(depth) < minDepth)
    {
        WarningInFunction
            << "Water depth below minDepth (" << minDepth << "): wetting and"
            << " drying is off (NHFOAMProperties/wettingDrying)" << endl;
    }

    // Time averages
    if (avgDictPtr && runTime.value() > avgStart + 0.5*runTime.deltaTValue())
    {
        const scalar dt = runTime.deltaTValue();
        const scalar w = dt/(avgTime + dt);

        UMeanPtr->primitiveFieldRef() +=
            w*(U.primitiveField() - UMeanPtr->primitiveField());
        etaMeanPtr->primitiveFieldRef() +=
            w*(eta.primitiveField() - etaMeanPtr->primitiveField());

        forAll(avgScalarNames, i)
        {
            const volScalarField& f =
                mesh.lookupObject<volScalarField>(avgScalarNames[i]);

            avgScalarMeans[i].primitiveFieldRef() +=
                w*(f.primitiveField() - avgScalarMeans[i].primitiveField());
        }

        avgTime += dt;
    }

    // Restart state (createFields.H)
    if (runTime.writeTime())
    {
        columns.setCellValues(etaN, etaOld.primitiveFieldRef());
        etaOld.correctBoundaryConditions();

        if (crankNicolson)
        {
            columns.setCellValues(etaDot, etaDotPtr().primitiveFieldRef());
            etaDotPtr().correctBoundaryConditions();
        }

        if (breakingOn)
        {
            columns.setCellValues(colAge, breakingAge.primitiveFieldRef());
            breakingAge.correctBoundaryConditions();
        }

        if (brkFrontAgeOn)
        {
            columns.setCellValues
            (
                colFrontAge,
                breakingFrontAge.primitiveFieldRef()
            );
            breakingFrontAge.correctBoundaryConditions();
            columns.setCellValues(colEtaTrough, etaTrough.primitiveFieldRef());
            etaTrough.correctBoundaryConditions();
        }

        if (brkRollerFluxOn)
        {
            for (direction d = 0; d < vector::nComponents; ++d)
            {
                scalarField c(mesh.nCells());
                scalarField q(colRollerQ.component(d));
                columns.setCellValues(q, c);
                rollerFlux.primitiveFieldRef().replace(d, c);
            }
            rollerFlux.correctBoundaryConditions();
        }

        if (brkRollerMomentum > 0)
        {
            vectorField m(colRollerU);
            if (!brkRollerMomentumMean)
            {
                m = Zero;
                m.replace(0, colRollerM);
            }
            for (direction d = 0; d < vector::nComponents; ++d)
            {
                scalarField c(mesh.nCells());
                scalarField q(m.component(d));
                columns.setCellValues(q, c);
                rollerMomentum.primitiveFieldRef().replace(d, c);
            }
            rollerMomentum.correctBoundaryConditions();
        }

        if (interfaceP)
        {
            columns.setCellValues(psCol, pSurf.primitiveFieldRef());
            pSurf.correctBoundaryConditions();
        }

        nhState.set("nEtaLevels", nEtaLevels);
        nhState.set("avgTime", avgTime);
        if (sedimentOn && sedWaveStats)
        {
            nhState.set("sedWaveTime", sedWaveTime);
        }
        nhState.instance() = runTime.timeName();
        nhState.regIOobject::write();
    }

    // Wetting and drying: limiter and shoreline record
    if (wetDry.active())
    {
        const boolList& wet = wetDry.colWet();
        const scalarField& zb = columns.columnBottomZ();
        label nWet = 0;
        scalar maxWetBed = -GREAT;
        scalar maxEtaLand = -GREAT;

        forAll(wet, coli)
        {
            if (wet[coli])
            {
                ++nWet;
                maxWetBed = max(maxWetBed, zb[coli]);

                if (zbInitial[coli] > wdStillWaterLevel)
                {
                    maxEtaLand = max(maxEtaLand, etaCol[coli]);
                }
            }
        }
        reduce(nWet, sumOp<label>());
        reduce(maxWetBed, maxOp<scalar>());
        reduce(maxEtaLand, maxOp<scalar>());

        Info<< "Wetting and drying: limited faces "
            << pIntPtr->nLimited() << ", highest wet bed " << maxWetBed
            << endl;

        if (Pstream::master())
        {
            shorelineFilePtr()
                << runTime.value() << tab << nWet << tab << maxWetBed
                << tab << (maxEtaLand > -GREAT ? maxEtaLand : maxWetBed)
                << endl;
        }
    }

    // Highest free surface while wet (createFields.H)
    if (etaMaxOn)
    {
        if (wetDry.active())
        {
            const boolList& wet = wetDry.colWet();
            forAll(etaMaxCol, coli)
            {
                if (wet[coli])
                {
                    etaMaxCol[coli] = max(etaMaxCol[coli], etaCol[coli]);
                }
            }
        }
        else
        {
            etaMaxCol = max(etaMaxCol, etaCol);
        }

        if (runTime.writeTime())
        {
            columns.setCellValues(etaMaxCol, etaMaxPtr->primitiveFieldRef());
            etaMaxPtr->correctBoundaryConditions();
        }
    }

    // Discharge through sections (createGauges.H).  The volume takes the
    // time levels of the free-surface equation (startTimeStep.H)
    if (dischargeNames.size())
    {
        const scalar dt = runTime.deltaTValue();
        const scalar dt0 = runTime.deltaT0Value();
        scalar c = 1, c0 = 1, c00 = 0;

        if (bdf2 && nEtaLevels >= 2)
        {
            c = 1 + dt/(dt + dt0);
            c00 = dt*dt/(dt0*(dt + dt0));
            c0 = c + c00;
        }

        forAll(dischargeNames, seci)
        {
            scalar Q = 0;
            const labelList& faces = dischargeFaces[seci];
            const scalarField& signs = dischargeSigns[seci];

            forAll(faces, i)
            {
                Q += signs[i]*phi.primitiveField()[faces[i]];
            }
            for (const labelPair& pf : dischargePatchFaces[seci])
            {
                Q += phi.boundaryField()[pf.first()][pf.second()];
            }
            reduce(Q, sumOp<scalar>());

            // Crank-Nicolson: with the discharge of the last level
            const scalar V =
            (
                (crankNicolson && nEtaLevels >= 2)
              ? dischargeV[seci]
              + dt*(Q + cnPsi*dischargeQ[seci])/(1 + cnPsi)
              : (c0*dischargeV[seci] - c00*dischargeV0[seci] + dt*Q)/c
            );

            dischargeQ[seci] = Q;
            dischargeV0[seci] = dischargeV[seci];
            dischargeV[seci] = V;
        }

        if (Pstream::master())
        {
            OFstream& os = dischargeFilePtr();
            os  << runTime.value();
            forAll(dischargeNames, seci)
            {
                os  << tab << dischargeQ[seci] << tab << dischargeV[seci];
            }
            os  << endl;
        }

        if (runTime.writeTime())
        {
            nhState.set("dischargeVolume", dischargeV);
            nhState.set("dischargeVolume0", dischargeV0);
            nhState.set("dischargeRate", dischargeQ);
            nhState.instance() = runTime.timeName();
            nhState.regIOobject::write();
        }
    }

    // Pressure forces on patches (createGauges.H)
    forAll(forceNames, fi)
    {
        vector F(Zero);
        vector M(Zero);

        for (const label patchi : forcePatches[fi])
        {
            const fvPatch& pp = mesh.boundary()[patchi];
            const scalarField& pb = p.boundaryField()[patchi];
            const vectorField& Sf = pp.Sf();
            const vectorField& Cf = pp.Cf();

            forAll(pb, i)
            {
                if (!forceHasBox[fi] || forceBoxes[fi].contains(Cf[i]))
                {
                    const vector f(forceRho[fi]*pb[i]*Sf[i]);
                    F += f;
                    M += (Cf[i] - forceOrigins[fi]) ^ f;

                    // The hydrostatic pressure varies over the face:
                    // (second moment of the face . grad p) x n
                    const face& fc = mesh.faces()[pp.start() + i];
                    const pointField& pts = mesh.points();
                    vector Ig(Zero);
                    forAll(fc, pi)
                    {
                        const vector a(pts[fc[pi]] - Cf[i]);
                        const vector b(pts[fc[fc.fcIndex(pi)]] - Cf[i]);
                        const scalar At = 0.5*mag(a ^ b);
                        const vector sab(a + b);

                        Ig +=
                            At/12
                           *(
                                a*(a & g.value()) + b*(b & g.value())
                              + sab*(sab & g.value())
                            );
                    }
                    M += forceRho[fi]*(Ig ^ (Sf[i]/(mag(Sf[i]) + VSMALL)));
                }
            }
        }
        reduce(F, sumOp<vector>());
        reduce(M, sumOp<vector>());

        if (Pstream::master())
        {
            forceFiles[fi]
                << runTime.value() << tab << F.x() << tab << F.y() << tab
                << F.z() << tab << M.x() << tab << M.y() << tab << M.z()
                << endl;
        }
    }

    // Wave gauges
    if (gaugePoints.size())
    {
        scalarField gaugeEta(gaugePoints.size(), 0);

        // Point values for the interpolated gauges (collective: every
        // processor takes part in the synchronisation)
        tmp<scalarField> tgaugeEtaPt;
        if (gaugeInterp)
        {
            tgaugeEtaPt = columns.surfacePointValues(etaCol);
        }

        forAll(gaugeColumn, gaugei)
        {
            if (gaugeInterpOn[gaugei])
            {
                const label coli = gaugeTriCol[gaugei];
                if (coli >= 0)
                {
                    const scalarField& etaPt = tgaugeEtaPt();
                    const FixedList<scalar, 3>& w = gaugeTriW[gaugei];
                    gaugeEta[gaugei] =
                        w[0]*etaCol[coli]
                      + w[1]*etaPt[gaugeTriPts[gaugei][0]]
                      + w[2]*etaPt[gaugeTriPts[gaugei][1]];
                }
            }
            else if (gaugeColumn[gaugei] >= 0)
            {
                gaugeEta[gaugei] = etaCol[gaugeColumn[gaugei]];
            }
            reduce(gaugeEta[gaugei], sumOp<scalar>());
        }

        if (Pstream::master())
        {
            OFstream& os = gaugeFilePtr();

            os  << runTime.value();
            forAll(gaugeEta, gaugei)
            {
                os  << tab << gaugeEta[gaugei];
            }
            os  << endl;
        }
    }

    if (gaugeVelocity && gaugePoints.size())
    {
        List<FixedList<scalar, 6>> gU(gaugePoints.size());

        forAll(gaugeColumn, gaugei)
        {
            FixedList<scalar, 6>& v = gU[gaugei];
            v = Zero;

            if (gaugeColumn[gaugei] >= 0)
            {
                const labelList& cc =
                    columns.columnCells()[gaugeColumn[gaugei]];
                scalar vol = 0;
                vector um(Zero);
                forAll(cc, k)
                {
                    vol += mesh.V()[cc[k]];
                    um += mesh.V()[cc[k]]*U[cc[k]];
                }
                um /= max(vol, VSMALL);
                const vector& ut = U[cc.first()];
                const vector& ub = U[cc.last()];
                v[0] = um.x(); v[1] = um.y();
                v[2] = ut.x(); v[3] = ut.y();
                v[4] = ub.x(); v[5] = ub.y();
            }
            forAll(v, i)
            {
                reduce(v[i], sumOp<scalar>());
            }
        }

        if (Pstream::master())
        {
            OFstream& os = gaugeUFilePtr();

            os  << runTime.value();
            forAll(gU, gaugei)
            {
                forAll(gU[gaugei], i)
                {
                    os  << tab << gU[gaugei][i];
                }
            }
            os  << endl;
        }
    }

    // Bed shear stress at the gauges (createGauges.H)
    if (gaugeBedStress && gaugePoints.size())
    {
        const label bottomID = columns.bottomPatchID();
        const fvPatch& bp = mesh.boundary()[bottomID];
        const label start = bp.patch().start();
        const scalarField nuEffb(turbulence->nuEff(bottomID));
        const vectorField snGradUb(U.boundaryField()[bottomID].snGrad());
        const vectorField nb(bp.nf());

        List<FixedList<scalar, 2>> gTau(gaugePoints.size());

        forAll(gaugeColumn, gaugei)
        {
            FixedList<scalar, 2>& v = gTau[gaugei];
            v = Zero;

            if (gaugeColumn[gaugei] >= 0)
            {
                const label coli = gaugeColumn[gaugei];
                const label c = columns.columnCells()[coli].last();
                const label i = columns.columnBottomFace()[coli] - start;

                // friction of the bottom cell, Cd |u_h| u (UEqn.H)
                vector tau(botDrag[c]*mesh.V()[c]/bp.magSf()[i]*U[c]);

                // viscous stress of the patch, its tangential part
                const vector tv(-nuEffb[i]*snGradUb[i]);
                tau += tv - nb[i]*(nb[i] & tv);

                v[0] = tau.x(); v[1] = tau.y();
            }
            forAll(v, i)
            {
                reduce(v[i], sumOp<scalar>());
            }
        }

        if (Pstream::master())
        {
            OFstream& os = gaugeTauFilePtr();

            os  << runTime.value();
            forAll(gTau, gaugei)
            {
                os  << tab << gTau[gaugei][0] << tab << gTau[gaugei][1];
            }
            os  << endl;
        }
    }

    // Free-surface snapshots (createGauges.H)
    if
    (
        nextSnapshot < snapshotTimes.size()
     && runTime.value()
      > snapshotTimes[nextSnapshot] - 0.5*runTime.deltaTValue()
    )
    {
        while
        (
            nextSnapshot < snapshotTimes.size()
         && runTime.value()
          > snapshotTimes[nextSnapshot] - 0.5*runTime.deltaTValue()
        )
        {
            ++nextSnapshot;
        }

        List<vectorField> allC(Pstream::nProcs());
        List<scalarField> allZb(Pstream::nProcs());
        List<scalarField> allEta(Pstream::nProcs());
        allC[Pstream::myProcNo()] = columns.columnCentre();
        allZb[Pstream::myProcNo()] = columns.columnBottomZ();
        allEta[Pstream::myProcNo()] = etaCol;
        Pstream::gatherList(allC);
        Pstream::gatherList(allZb);
        Pstream::gatherList(allEta);

        if (Pstream::master())
        {
            OFstream os(snapshotDir/(runTime.timeName() + ".dat"));
            os.precision(8);
            os  << "# Free surface of the columns at t = " << runTime.value()
                << " s" << nl << "# x y zb eta" << nl;
            forAll(allC, proci)
            {
                forAll(allC[proci], coli)
                {
                    os  << allC[proci][coli].x() << ' '
                        << allC[proci][coli].y() << ' '
                        << allZb[proci][coli] << ' '
                        << allEta[proci][coli] << nl;
                }
            }
        }
        Info<< "Free-surface snapshot at t = " << runTime.value() << endl;
    }
}
