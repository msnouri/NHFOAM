// Sediment transport and bed change (createSediment.H), after the flow of
// the time step
{
    const scalar dt = runTime.deltaTValue();
    const label bottomID = columns.bottomPatchID();
    const fvPatch& bp = mesh.boundary()[bottomID];
    const labelUList& fc = bp.faceCells();
    const vectorField& Sb = bp.Sf();
    const scalarField& Vc = mesh.V();
    const labelList& cellCol = columns.cellColumn();
    const scalarField& zbCol = columns.columnBottomZ();
    const label nCol = columns.nColumns();
    const scalar sgd = (sedS - 1)*gMag*sedD50;
    const bool morpho = sedBedChange && runTime.value() >= sedMorStart;

    // Cell velocity from the face fluxes, u = sum(phi_f (x_f - x_c))/V. It
    // carries the discharge of the columns exactly; the cell-centre
    // velocity of the momentum equation deviates from it by a part
    // proportional to the bed slope (1% at a slope of 0.04), which acts
    // on the bedload as a spurious down-slope transport
    vectorField uFlux(mesh.nCells(), Zero);
    {
        const surfaceScalarField phiAbs(fvc::absolute(phi, U));
        const vectorField& Cc = mesh.C().primitiveField();
        const vectorField& Cfi = mesh.Cf().primitiveField();
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();

        forAll(nei, facei)
        {
            uFlux[own[facei]] += phiAbs[facei]*(Cfi[facei] - Cc[own[facei]]);
            uFlux[nei[facei]] -= phiAbs[facei]*(Cfi[facei] - Cc[nei[facei]]);
        }
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& p = mesh.boundary()[patchi];
            const labelUList& pc = p.faceCells();
            const vectorField& pCf = p.Cf();
            const scalarField& pphi = phiAbs.boundaryField()[patchi];
            forAll(pc, i)
            {
                uFlux[pc[i]] += pphi[i]*(pCf[i] - Cc[pc[i]]);
            }
        }
        uFlux /= Vc;
    }

    // Skin friction, Shields number and transport stage of the bottom cells
    scalarField theta(fc.size(), 0), Tstage(fc.size(), 0), uStar(fc.size(), 0);
    scalarField planA(fc.size()), avail(fc.size(), 1);
    scalarField uStarTot(fc.size(), 0), betaMix(fc.size(), 1);
    vectorField uBed(fc.size(), Zero);

    forAll(fc, i)
    {
        const label c = fc[i];
        const label coli = cellCol[c];

        planA[i] = max(mag(Sb[i].z()), VSMALL);
        uBed[i] = vector(uFlux[c].x(), uFlux[c].y(), 0);

        const scalar D = etaCol[coli] - zbCol[coli];
        if (D > 2*minDepth)
        {
            if (sedSkinDepthAveraged)
            {
                vector um(Zero);
                scalar vol = 0;
                for (const label ci : columns.columnCells()[coli])
                {
                    um += Vc[ci]*uFlux[ci];
                    vol += Vc[ci];
                }
                um /= max(vol, VSMALL);
                um.z() = 0;
                uStar[i] =
                    Foam::sqrt(gMag)*mag(um)
                   /(18*max(Foam::log10(12*D/sedKs), scalar(0.5)));
                uBed[i] = um;
            }
            else
            {
                const scalar z1 = 0.5*Vc[c]/planA[i];
                uStar[i] =
                    0.41*mag(uBed[i])/max(Foam::log(30*z1/sedKs), scalar(1));
            }
        }

        // Friction velocity of the flow and factor of the sediment mixing
        uStarTot[i] = channelMixing ? chUstar[coli] : uStar[i];
        if (channelMixing && sedBetaVanRijn && uStarTot[i] > SMALL)
        {
            betaMix[i] = min(1 + 2*sqr(sedWs/uStarTot[i]), sedBetaMax);
        }
        theta[i] = sqr(uStar[i])/sgd;
        Tstage[i] = max(theta[i]/sedThetaCr - 1, scalar(0));

        // Loose sediment left: the transport fades over ten grains
        if (sedThick[coli] < GREAT)
        {
            avail[i] = max(min(sedThick[coli]/(10*sedD50), scalar(1)), scalar(0));
        }
        shieldsNumber[c] = theta[i];
    }

    // Net deposition of the suspended load per plan area [m/s]
    scalarField netDep(fc.size(), 0);

    if (sedSuspended)
    {
        volScalarField& C = CPtr();

        // Pick-up [m/s] and the factor on the deposition w_s C_1
        scalarField E(fc.size(), 0), depFactor(fc.size(), 1);

        forAll(fc, i)
        {
            const label c = fc[i];
            const label coli = cellCol[c];

            if (sedPickup == "vanRijn")
            {
                E[i] =
                    0.00033*Foam::sqrt(sgd)*Foam::pow(sedDstar, 0.3)
                   *Foam::pow(Tstage[i], 1.5);

                // The pick-up is a flux at the bed level pickupHeight.
                // Through the layer of constant flux between that level
                // and the centre z1 of the bottom cell (Rouse profile,
                // ratio R = c(a)/c(z1) at equilibrium) the net flux into
                // the cell is E/R - w_s C_1
                const scalar D = max(etaCol[coli] - zbCol[coli], minDepth);
                const scalar z1 = 0.5*Vc[c]/planA[i];
                if
                (
                    sedPickupHeight > 0 && z1 > sedPickupHeight
                 && uStarTot[i] > SMALL && z1 < 0.9*D
                )
                {
                    const scalar a = sedPickupHeight;
                    const scalar Z =
                        min(sedWs/(betaMix[i]*0.41*uStarTot[i]), scalar(3));
                    E[i] /= Foam::pow((z1/a)*(D - a)/(D - z1), Z);
                }
            }
            else if (sedPickup == "reference")
            {
                // The concentration at the level a is the reference
                // concentration c_a. Through the layer of constant flux
                // between a and the centre z1 of the bottom cell (Rouse
                // profile, ratio R = c(a)/c(z1) at equilibrium) the net
                // flux into the cell is w_s (c_a - R C_1)/(R - 1), with R - 1
                // kept above 0.05
                const scalar D = max(etaCol[coli] - zbCol[coli], minDepth);
                const scalar a = min(sedRefHeight, 0.2*D);
                const scalar ca =
                    min
                    (
                        0.015*sedD50/a*Foam::pow(Tstage[i], 1.5)
                       /Foam::pow(sedDstar, 0.3),
                        sedCaMax
                    );

                const scalar z1 = 0.5*Vc[c]/planA[i];
                scalar R = 1;
                if (z1 > a && uStarTot[i] > SMALL && z1 < 0.9*D)
                {
                    const scalar Z =
                        min(sedWs/(betaMix[i]*0.41*uStarTot[i]), scalar(3));
                    R = min(Foam::pow((z1/a)*(D - a)/(D - z1), Z), scalar(1000));
                }
                // A bottom cell with its centre below a lies in the
                // reference layer itself: plain exchange w_s (c_a - C_1)
                const scalar k = R > 1 ? 1/max(R - 1, scalar(0.05)) : 1;
                E[i] = sedWs*ca*k;
                depFactor[i] = R*k;
            }
            else if (sedPickup == "cohesive")
            {
                const scalar tau = sedRhoW*sqr(uStar[i]);
                E[i] =
                    sedErosionRate/(sedS*sedRhoW)
                   *max(tau/sedTauCe - 1, scalar(0));
                if (sedTauCd > 0)
                {
                    depFactor[i] = max(1 - tau/sedTauCd, scalar(0));
                }
            }

            if (sedPickupDamping && sedPickup == "vanRijn" && theta[i] > 1)
            {
                E[i] /= theta[i];
            }

            E[i] *= avail[i]*sedPickupFactor;
        }

        // Hindered settling: w_s (1 - C)^n with the concentration of the
        // last step, in the cells and for the deposition
        tmp<surfaceScalarField> thindFace;
        if (sedHindered)
        {
            volScalarField hind
            (
                IOobject("hind", runTime.timeName(), mesh),
                mesh,
                dimensionedScalar("one", dimless, scalar(1)),
                zeroGradientFvPatchScalarField::typeName
            );
            forAll(hind, celli)
            {
                hind[celli] =
                    Foam::pow
                    (
                        max(1 - max(C[celli], scalar(0)), scalar(0)),
                        sedHinderedExp
                    );
            }
            hind.correctBoundaryConditions();
            forAll(fc, i)
            {
                depFactor[i] *= hind[fc[i]];
            }
            thindFace = fvc::interpolate(hind);
        }

        // Flux of the flow and the settling; nothing through the surface
        surfaceScalarField phiC
        (
            "phiC",
            phi
          - (mesh.Sf() & dimensionedVector("ws", dimVelocity, vector(0, 0, sedWs)))
           *(sedHindered ? thindFace() : tmp<surfaceScalarField>
            (
                new surfaceScalarField
                (
                    IOobject("one", runTime.timeName(), mesh),
                    mesh,
                    dimensionedScalar("one", dimless, scalar(1))
                )
            )())
        );
        phiC.boundaryFieldRef()[columns.surfacePatchID()] = 0;
        phiC.boundaryFieldRef()[bottomID] = sedWs*planA*depFactor;

        volScalarField::Internal pickup
        (
            IOobject("pickup", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar(dimless/dimTime, Zero)
        );
        forAll(fc, i)
        {
            pickup[fc[i]] = E[i]*planA[i]/Vc[fc[i]];
        }

        volScalarField DC
        (
            "DC",
            dimensionedScalar("DC0", sqr(dimLength)/dimTime, sedDiffusivity)
          + turbulence->nut()/sedSct
        );
        if (channelMixing)
        {
            forAll(fc, i)
            {
                for (const label ci : columns.columnCells()[cellCol[fc[i]]])
                {
                    DC[ci] += betaMix[i]*nuChannel[ci];
                }
            }
            DC.correctBoundaryConditions();
        }

        fvScalarMatrix CEqn
        (
            fvm::ddt(C)
          + fvm::div(phiC, C)
          - fvm::laplacian(DC, C)
         ==
            pickup
          + fvOptions(C)
        );

        CEqn.relax();
        fvOptions.constrain(CEqn);
        CEqn.solve();
        fvOptions.correct(C);

        const fvPatchScalarField& Cb = C.boundaryField()[bottomID];
        scalar sumE = 0, sumD = 0;
        forAll(fc, i)
        {
            const scalar dep = sedWs*depFactor[i]*Cb[i];
            netDep[i] = dep - E[i];
            sumE += E[i]*planA[i]*dt;
            sumD += dep*planA[i]*dt;
        }
        reduce(sumE, sumOp<scalar>());
        reduce(sumD, sumOp<scalar>());
        sedEroded += sumE;
        sedDeposited += sumD;

        if (sedDensityCoupling)
        {
            if (!stratified)
            {
                rhoPrime.primitiveFieldRef() = 0;
            }
            rhoPrime.primitiveFieldRef() += (sedS - 1)*C.primitiveField();
            rhoPrime.correctBoundaryConditions();
        }
    }

    // Bedload [m2/s] in the bottom cells
    scalarField divQ(fc.size(), 0);

    if (sedBedload != "none")
    {
        // Bed slope of the bottom faces (outward normal points down)
        forAll(fc, i)
        {
            const label c = fc[i];
            scalar q = 0;
            vector dir(uBed[i]/max(mag(uBed[i]), VSMALL));

            if (sedBedload == "MPM")
            {
                q =
                    8*Foam::pow(max(theta[i] - sedThetaCr, scalar(0)), 1.5)
                   *Foam::sqrt(sgd)*sedD50;
            }
            else if (sedBedload == "vanRijn")
            {
                q =
                    0.053*Foam::sqrt(sgd)*sedD50*Foam::pow(Tstage[i], 2.1)
                   /Foam::pow(sedDstar, 0.3);
            }
            else
            {
                // Grass: q = A |u|^(m-1) u with the depth-averaged velocity
                const labelList& cells = columns.columnCells()[cellCol[c]];
                vector um(Zero);
                scalar vol = 0;
                forAll(cells, k)
                {
                    um += Vc[cells[k]]*uFlux[cells[k]];
                    vol += Vc[cells[k]];
                }
                um /= max(vol, VSMALL);
                um.z() = 0;
                q = sedGrassA*Foam::pow(mag(um), sedGrassM);
                dir = um/max(mag(um), VSMALL);
            }

            q *= avail[i]*sedBedloadFactor;

            // Down-slope part: -slopeFactor |q| grad z_b, with grad z_b
            // from the normal of the bottom face
            const vector n(Sb[i]/mag(Sb[i]));
            const vector gradZb
            (
                -n.x()/min(n.z(), -SMALL),
                -n.y()/min(n.z(), -SMALL),
                0
            );

            // The same value in all cells of the column, for the
            // interpolation to the vertical faces
            const vector qc(q*(dir - sedSlopeFactor*gradZb));
            for (const label ci : columns.columnCells()[cellCol[c]])
            {
                qBed[ci] = qc;
            }
        }
        qBed.correctBoundaryConditions();

        // Transport on the faces: limited (TVD) interpolation along the
        // direction of the transport
        const surfaceScalarField qDir
        (
            "qDir",
            linearInterpolate(qBed) & mesh.Sf()
        );
        const surfaceScalarField qxf
        (
            fvc::interpolate
            (
                volScalarField("qBedx", qBed.component(0)),
                qDir,
                IStringStream(sedBedloadScheme)()
            )
        );
        const surfaceScalarField qyf
        (
            fvc::interpolate
            (
                volScalarField("qBedy", qBed.component(1)),
                qDir,
                IStringStream(sedBedloadScheme)()
            )
        );

        // Divergence over the vertical faces of the bottom cells, with the
        // transport of the upwind cell
        boolList isBottom(mesh.nCells(), false);
        scalarField cellDiv(mesh.nCells(), 0);
        forAll(fc, i)
        {
            isBottom[fc[i]] = true;
        }

        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        const vectorField& Sfi = mesh.Sf().primitiveField();

        forAll(nei, facei)
        {
            const scalar w = sedPlanWidth[facei];
            if (w <= 0 || !isBottom[own[facei]] || !isBottom[nei[facei]])
            {
                continue;
            }
            vector nh(Sfi[facei].x(), Sfi[facei].y(), 0);
            nh /= max(mag(nh), VSMALL);

            const scalar flux = w*(qxf[facei]*nh.x() + qyf[facei]*nh.y());

            cellDiv[own[facei]] += flux;
            cellDiv[nei[facei]] -= flux;
        }

        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& p = mesh.boundary()[patchi];
            if (patchi == bottomID || p.size() == 0)
            {
                continue;
            }
            const labelUList& pc = p.faceCells();
            const fvsPatchScalarField& pw =
                sedPlanWidth.boundaryField()[patchi];
            const vectorField& pSf = p.Sf();
            const scalarField& pqx = qxf.boundaryField()[patchi];
            const scalarField& pqy = qyf.boundaryField()[patchi];

            forAll(pc, i)
            {
                if (pw[i] <= 0 || !isBottom[pc[i]])
                {
                    continue;
                }
                vector nh(pSf[i].x(), pSf[i].y(), 0);
                nh /= max(mag(nh), VSMALL);

                cellDiv[pc[i]] += pw[i]*(pqx[i]*nh.x() + pqy[i]*nh.y());
            }
        }

        forAll(fc, i)
        {
            divQ[i] = cellDiv[fc[i]]/planA[i];
        }
    }

    // Bed change of the columns
    if (morpho)
    {
        scalarField dzCol(nCol, 0);

        forAll(fc, i)
        {
            dzCol[cellCol[fc[i]]] =
                dt*sedMorFac/(1 - sedPor)*(netDep[i] - divQ[i]);
        }

        // Avalanching: sediment slides to the lower neighbour where the
        // slope between two columns exceeds the angle of repose
        if (sedRepose > 0)
        {
            const labelList& botFace = columns.columnBottomFace();
            labelList colCell(nCol, -1);
            forAll(fc, i)
            {
                colCell[cellCol[fc[i]]] = fc[i];
            }
            (void)botFace;

            const labelUList& own = mesh.owner();
            const labelUList& nei = mesh.neighbour();
            const vectorField& ccen = columns.columnCentre();
            const scalarField& area = columns.columnArea();

            for (label sweep = 0; sweep < 20; ++sweep)
            {
                scalarField slide(nCol, 0);
                bool any = false;

                forAll(nei, facei)
                {
                    if (sedPlanWidth[facei] <= 0)
                    {
                        continue;
                    }
                    const label c1 = cellCol[own[facei]];
                    const label c2 = cellCol[nei[facei]];
                    if (colCell[c1] != own[facei] || colCell[c2] != nei[facei])
                    {
                        continue;
                    }
                    vector d(ccen[c2] - ccen[c1]);
                    d.z() = 0;
                    const scalar dist = mag(d);
                    const scalar dz =
                        (zbCol[c2] + dzCol[c2]) - (zbCol[c1] + dzCol[c1]);
                    const scalar excess = mag(dz) - sedRepose*dist;

                    if (excess > 1e-9)
                    {
                        // Volume from the higher to the lower column that
                        // brings the pair to the angle of repose (a
                        // quarter per sweep and pair, for the pairs that
                        // share a column)
                        const scalar vol =
                            0.25*excess*area[c1]*area[c2]
                           /(area[c1] + area[c2]);
                        const label hi = dz > 0 ? c2 : c1;
                        const label lo = dz > 0 ? c1 : c2;
                        slide[hi] -= vol/area[hi];
                        slide[lo] += vol/area[lo];
                        any = true;
                    }
                }

                if (!any)
                {
                    break;
                }
                dzCol += slide;
            }
        }

        // No erosion below the rigid floor; fixed bed at open boundaries
        forAll(dzCol, coli)
        {
            if (sedFixedCol[coli])
            {
                dzCol[coli] = 0;
            }

            if (sedThick[coli] < GREAT)
            {
                dzCol[coli] = max(dzCol[coli], -sedThick[coli]);
                sedThick[coli] += dzCol[coli];
            }
        }

        // To the vertical lines of points: area-weighted mean of the
        // columns around each line (summed over the processors)
        scalarField sumW(mesh.nPoints(), 0), sumWdz(mesh.nPoints(), 0);
        const polyPatch& pp = mesh.boundaryMesh()[bottomID];
        const labelList& mp = pp.meshPoints();
        const faceList& lf = pp.localFaces();

        forAll(lf, i)
        {
            const label coli = cellCol[fc[i]];
            for (const label pi : lf[i])
            {
                sumW[mp[pi]] += planA[i];
                sumWdz[mp[pi]] += planA[i]*dzCol[coli];
            }
        }
        syncTools::syncPointList(mesh, sumW, plusEqOp<scalar>(), scalar(0));
        syncTools::syncPointList(mesh, sumWdz, plusEqOp<scalar>(), scalar(0));

        scalarField zbLine(columns.lineBottomZ());
        const labelList& pointLine = columns.pointLine();
        forAll(mp, pi)
        {
            const label pointi = mp[pi];
            zbLine[pointLine[pointi]] += sumWdz[pointi]/max(sumW[pointi], VSMALL);
        }
        columns.setLineBottomZ(zbLine);
    }

    // Output field of the bed change (the mesh takes the new bed at the
    // next time step)
    forAll(cellCol, celli)
    {
        bedChange[celli] = zbCol[cellCol[celli]] - sedZb0[cellCol[celli]];
    }
    bedChange.correctBoundaryConditions();

    if (runTime.writeTime() || runTime.timeIndex() % 100 == 0)
    {
        scalar susp = 0, bed = 0;
        if (sedSuspended)
        {
            susp = gSum(scalarField(CPtr().primitiveField()*Vc));
        }
        forAll(fc, i)
        {
            const label coli = cellCol[fc[i]];
            bed += (1 - sedPor)*(zbCol[coli] - sedZb0[coli])*planA[i];
        }
        reduce(bed, sumOp<scalar>());

        Info<< "Sediment: suspended volume " << susp << ", bed solids "
            << bed << ", eroded " << sedEroded << ", deposited "
            << sedDeposited << ", max Shields " << gMax(theta) << endl;
    }
}
