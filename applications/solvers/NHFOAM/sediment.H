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

    // Weight of the running values of the velocity of the bottom cells
    // under waves (skinFriction wave, waveMixing): the mean over the time
    // run so far, then over waveAveraging periods
    const scalar wWave =
        sedWaveStats
      ? dt/min(sedWaveTime + dt, sedWaveAveraging*sedWavePeriod)
      : 0;

    // Skin friction, Shields number and transport stage of the bottom cells
    scalarField theta(fc.size(), 0), Tstage(fc.size(), 0), uStar(fc.size(), 0);
    scalarField T15(fc.size(), 0), T21(fc.size(), 0);

    // T^1.5 of the time-averaged effective stress (referenceStress
    // timeAveraged, createSediment.H) for the reference concentration
    scalarField T15ref(sedRefMean ? fc.size() : 0, 0);
    scalarField planA(fc.size()), avail(fc.size(), 1);
    scalarField uStarTot(fc.size(), 0), betaMix(fc.size(), 1);
    vectorField uBed(fc.size(), Zero), uCell(fc.size(), Zero);

    forAll(fc, i)
    {
        const label c = fc[i];
        const label coli = cellCol[c];

        planA[i] = max(mag(Sb[i].z()), VSMALL);
        uBed[i] = vector(uFlux[c].x(), uFlux[c].y(), 0);

        // Mean, departure from it and amplitude of the velocity of the
        // bottom cell (wave)
        vector waveUt(Zero);
        scalar waveUw = 0;
        if (sedWaveStats)
        {
            vector& um = uBedMean[c];
            um += wWave*(uBed[i] - um);
            waveUt = uBed[i] - um;
            uBedVar[c] += wWave*(magSqr(waveUt) - uBedVar[c]);
            waveUw =
                max
                (
                    Foam::sqrt(2*max(uBedVar[c], scalar(0))),
                    0.5*mag(waveUt)
                );
        }
        uCell[i] = uBed[i];

        const scalar D = etaCol[coli] - zbCol[coli];
        if (D > 2*minDepth)
        {
            if (sedSkinWave)
            {
                // The log law at the edge of the wave boundary layer, the
                // level where it has the wave friction factor (at the cell
                // centre where that is lower), for the velocity there: the
                // mean brought down by the log law, the rest as it is
                const scalar z1 = 0.5*Vc[c]/planA[i];
                const scalar L1 = max(Foam::log(30*z1/sedKs), scalar(1));
                const scalar fw = sedWaveFw(waveUw);
                const scalar Ld =
                    fw > SMALL ? min(L1, 0.41*Foam::sqrt(2/fw)) : L1;

                uBed[i] = (Ld/L1)*uBedMean[c] + waveUt;
                uStar[i] = 0.41*mag(uBed[i])/Ld;
            }
            else if (sedSkinDepthAveraged)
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
            else if (sedSkinEfficiency)
            {
                // The bed shear stress of the flow from the log law at the
                // bottom cell with the total roughness, times van Rijn's
                // efficiency (C/C')^2 for the depth
                const scalar z1 = 0.5*Vc[c]/planA[i];
                const scalar C =
                    18*max(Foam::log10(12*D/sedKsTotal), scalar(0.5));
                const scalar Cs =
                    18*max(Foam::log10(12*D/sedKs), scalar(0.5));
                uStar[i] =
                    0.41*mag(uBed[i])
                   /max(Foam::log(30*z1/sedKsTotal), scalar(1))*C/Cs;
            }
            else
            {
                const scalar z1 = 0.5*Vc[c]/planA[i];
                uStar[i] =
                    0.41*mag(uBed[i])/max(Foam::log(30*z1/sedKs), scalar(1));
            }
        }

        // T^1.5 of the time-averaged effective stress: the log law of the
        // mean velocity at the cell centre and mu_w f_w U_w^2/4
        if (sedRefMean && D > 2*minDepth)
        {
            const scalar z1 = 0.5*Vc[c]/planA[i];
            const scalar L1 = max(Foam::log(30*z1/sedKs), scalar(1));
            const vector um
            (
                uBedMean[c].x(), uBedMean[c].y(), scalar(0)
            );
            scalar tauMean = sqr(0.41*mag(um)/L1);
            const scalar Uw =
                sedWaveMixAmp*Foam::sqrt(2*max(uBedVar[c], scalar(0)));
            if (Uw > SMALL)
            {
                // the exponent capped at that of waveFrictionMax: a small
                // amplitude (the first steps over still water) would
                // overflow the exponential
                const scalar Aw =
                    Uw*sedWavePeriod/constant::mathematical::twoPi;
                const scalar fw =
                    Foam::exp
                    (
                        min
                        (
                            -6 + 5.2*Foam::pow(Aw/sedWaveKs, -0.19),
                            Foam::log(sedWaveFwMax)
                        )
                    );
                tauMean += sedWaveEff*0.25*fw*sqr(Uw);
            }
            T15ref[i] =
                Foam::pow(max(tauMean/sgd/sedThetaCr - 1, scalar(0)), 1.5);
        }

        // Friction velocity of the flow and factor of the sediment mixing
        uStarTot[i] = channelMixing ? chUstar[coli] : uStar[i];
        betaMix[i] = sedBetaConst;
        if (channelMixing && sedBetaVanRijn)
        {
            betaMix[i] =
                uStarTot[i] > SMALL
              ? min(1 + 2*sqr(sedWs/uStarTot[i]), sedBetaMax)
              : scalar(1);
        }
        else if (sedBetaVanRijn)
        {
            betaMix[i] = 1;
        }
        theta[i] = sqr(uStar[i])/sgd;
        Tstage[i] = max(theta[i]/sedThetaCr - 1, scalar(0));
        T15[i] = Foam::pow(Tstage[i], 1.5);
        T21[i] = Foam::pow(Tstage[i], 2.1);

        // Fluctuating skin shear stress (van Rijn 1986): T^1.5 and T^2.1
        // averaged over a Gaussian of the standard deviation
        // shearStressDeviation about the mean. The pick-up counts the
        // stress in both directions, the bedload goes with its sign.
        if (sedSigmaTau > 0)
        {
            const scalar m = theta[i]/sedThetaCr;
            const scalar s = sedSigmaTau/(sedRhoW*sedThetaCr*sgd);
            const label n = 64;
            const scalar lo = m - 6*s;
            const scalar dx = 12*s/n;
            scalar a15 = 0, a21 = 0;
            for (label k = 0; k <= n; ++k)
            {
                const scalar x = lo + k*dx;
                const scalar w = (k == 0 || k == n) ? 1 : (k % 2 ? 4 : 2);
                const scalar pdf =
                    Foam::exp(-0.5*sqr((x - m)/s))
                   /(s*Foam::sqrt(constant::mathematical::twoPi));
                const scalar ex = max(mag(x) - 1, scalar(0));
                a15 += w*pdf*Foam::pow(ex, 1.5);
                a21 += w*pdf*sign(x)*Foam::pow(ex, 2.1);
            }
            T15[i] = a15*dx/3;
            T21[i] = max(a21*dx/3, scalar(0));
        }

        // Loose sediment left: the transport fades over ten grains
        if (sedThick[coli] < GREAT)
        {
            avail[i] = max(min(sedThick[coli]/(10*sedD50), scalar(1)), scalar(0));
        }
        shieldsNumber[c] = theta[i];
    }

    if (sedWaveStats)
    {
        sedWaveTime += dt;
    }

    // Skin friction at the gauges (createGauges.H): its stress over the
    // density, along the velocity that the option takes it from, and the
    // velocity of the bottom cell
    if (gaugeBedStress && gaugePoints.size())
    {
        const label start = bp.patch().start();
        List<FixedList<scalar, 4>> gSkin(gaugePoints.size());

        forAll(gaugeColumn, gaugei)
        {
            FixedList<scalar, 4>& v = gSkin[gaugei];
            v = Zero;

            if (gaugeColumn[gaugei] >= 0)
            {
                const label i =
                    columns.columnBottomFace()[gaugeColumn[gaugei]] - start;
                const vector tau
                (
                    sqr(uStar[i])*uBed[i]/max(mag(uBed[i]), VSMALL)
                );
                v[0] = tau.x(); v[1] = tau.y();
                v[2] = uCell[i].x(); v[3] = uCell[i].y();
            }
            forAll(v, k)
            {
                reduce(v[k], sumOp<scalar>());
            }
        }

        if (Pstream::master())
        {
            OFstream& os = gaugeSkinFilePtr();

            os  << runTime.value();
            forAll(gSkin, gaugei)
            {
                forAll(gSkin[gaugei], k)
                {
                    os  << tab << gSkin[gaugei][k];
                }
            }
            os  << endl;
        }
    }

    // Net deposition of the suspended load per plan area [m/s]
    scalarField netDep(fc.size(), 0);

    if (sedSuspended)
    {
        volScalarField& C = CPtr();
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();

        // Mixing coefficient of the sediment: the molecular diffusivity and
        // beta phi times the turbulent part, nu_t/Sc_t and the channel
        // mixing (createSediment.H); fBot: beta phi of the bottom cells
        scalarField fBot(fc.size(), 1);

        // Near-bed mixing of the waves (waveMixing, createSediment.H): the
        // coefficient eps_w of each column and the thickness delta_s of
        // the layer that has it, from the running amplitude of the
        // velocity of the bottom cell (sqrt(2) rms, or 2 rms with
        // waveMixingAmplitude significant), and eps_w on the faces between
        // the layers that are within delta_s of the bed
        scalarField epsWave(fc.size(), 0), deltaS(fc.size(), 0);
        scalarField epsWf(sedWaveMixing ? mesh.nInternalFaces() : 0, 0);
        if (sedWaveMixing)
        {
            forAll(fc, i)
            {
                const label coli = cellCol[fc[i]];
                const scalar D = etaCol[coli] - zbCol[coli];
                const scalar Uw =
                    sedWaveMixAmp
                   *Foam::sqrt(2*max(uBedVar[fc[i]], scalar(0)));

                if (Uw > SMALL && D > 2*minDepth)
                {
                    const scalar A =
                        Uw*sedWavePeriod/constant::mathematical::twoPi;
                    scalar ds = sedWaveMixLayer;
                    if (ds <= 0)
                    {
                        ds =
                            min
                            (
                                max
                                (
                                    0.72*A*Foam::pow(A/sedWaveKs, -0.25),
                                    sedWaveMixLayerMin
                                ),
                                sedWaveMixLayerMax
                            );
                    }
                    const scalar usw = Foam::sqrt(0.5*sedWaveFw(Uw))*Uw;

                    deltaS[i] = min(ds, 0.5*D);
                    epsWave[i] =
                        sedWaveMixCoeff
                       *min(1 + 2*sqr(sedWs/max(usw, SMALL)), scalar(1.5))
                       *deltaS[i]*Uw;

                    const vectorField& Cfi = mesh.Cf().primitiveField();
                    for (const label f : columns.columnLayerFaces()[coli])
                    {
                        if (Cfi[f].z() - zbCol[coli] <= deltaS[i])
                        {
                            epsWf[f] = epsWave[i];
                        }
                    }
                }
            }
        }

        volScalarField DC
        (
            IOobject("DC", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar(sqr(dimLength)/dimTime, Zero),
            zeroGradientFvPatchScalarField::typeName
        );
        {
            scalarField& dc = DC.primitiveFieldRef();
            dc = turbulence->nut()().primitiveField()/sedSct;
            if (channelMixing)
            {
                dc += nuChannel.primitiveField();
            }
            forAll(fc, i)
            {
                for (const label ci : columns.columnCells()[cellCol[fc[i]]])
                {
                    scalar f = betaMix[i];
                    if (sedMixDamping)
                    {
                        const scalar r = max(C[ci], scalar(0))/0.65;
                        f *=
                            max
                            (
                                1 + Foam::pow(r, 0.8) - 2*Foam::pow(r, 0.4),
                                scalar(0.05)
                            );
                    }
                    if (ci == fc[i])
                    {
                        fBot[i] = f;
                    }
                    dc[ci] = sedDiffusivity + f*dc[ci];
                }
            }
        }
        DC.correctBoundaryConditions();

        // Pick-up E [m/s] at the level a above the bed and the factor on the
        // deposition w_s C_1. The concentration at a follows from C_1 with
        // the equilibrium profile between a and the centre z1 of the bottom
        // cell, R = c(a)/c(z1), a Rouse profile with the mixing coefficient
        // of the bottom cell taken parabolic below z1. With z1 above a a
        // layer of constant flux joins the two levels and the net flux into
        // the cell is (E - w_s R C_1)/R; with z1 below a it is
        // E - w_s R C_1. The reference concentration enters as the flux
        // E = w_s c_a (van Rijn 1986, E_a method).
        //
        // With waveMixing the bottom cell carries the load of that profile
        // between a and its top, C_1 dz = c_a I with I the integral of the
        // profile phi(z) = exp(-int_a^z w_s/eps dz'), eps =
        // sqrt((K z (1 - z/D))^2 + eps_w^2) and eps_w up to delta_s. The
        // net flux into the cell is E - w_s (dz/I) C_1. In the flux to the
        // cell above the value of the profile at the anchor level z* =
        // max(z1, a), centreShare = phi(z*) dz/I times C_1, takes the place
        // of C_1, over the distance from z* to the centre of that cell
        // (anchorRatio times the distance of the two centres) and with the
        // turbulent mixing anchorDc of z* when z* lies above z1. Where the
        // cell does not reach clearly above a (dz < 1.25 a) the level of
        // the exchange is lowered to 0.8 dz, with the pick-up as it is.
        // The flow through the face above the bottom cell carries the
        // value of the profile at that face, topShare = phi(dz) dz/I times
        // C_1, where the convection scheme takes C_1: the flow through the
        // sigma faces under a wave goes up and down, and with the mean of
        // the cell it would pump sediment up the steep profile.
        scalarField E(fc.size(), 0), depFactor(fc.size(), 1);
        scalarField centreShare(fc.size(), 1), topShare(fc.size(), 1);
        scalarField anchorRatio(fc.size(), 1), anchorDc(fc.size(), -1);
        const scalarField nutBed(turbulence->nut()().boundaryField()[bottomID]);

        // the profile of the bottom cells with waveMixing, for the record
        // of the concentration at given heights (createGauges.H): the
        // level of the exchange, the factor K of the turbulent mixing and
        // the integral I
        scalarField profA(fc.size(), -1), profK(fc.size(), 0);
        scalarField profI(fc.size(), 0);

        // Integral of phi from a to zTop and its values at z1 and at zTop
        // (a <= z1 < zTop): the trapezoidal rule in ln z between a,
        // delta_s, z1 and zTop, exact in the exponent for the profile of
        // Rouse
        auto profileLoad = [&]
        (
            const scalar a,
            const scalar z1,
            const scalar zTop,
            const scalar D,
            const scalar K,
            const scalar eW,
            const scalar dS,
            scalar& phi1,
            scalar& phiTop
        )
        {
            FixedList<scalar, 4> zb;
            label nb = 0;
            zb[nb++] = a;
            if (dS > a && dS < z1)
            {
                zb[nb++] = dS;
            }
            const label iz1 = nb;
            zb[nb++] = z1;
            if (dS > z1 && dS < zTop)
            {
                zb[nb++] = dS;
            }
            zb[nb++] = zTop;

            const label n = 64;
            scalar I = 0, p0 = 1;
            phi1 = 1;
            for (label s = 0; s < nb - 1; ++s)
            {
                const bool wave = 0.5*(zb[s] + zb[s + 1]) <= dS;
                auto gz = [&](const scalar z)
                {
                    const scalar ec = K*z*max(1 - z/D, scalar(0));
                    return
                        sedWs*z
                       /max
                        (
                            wave ? Foam::sqrt(sqr(ec) + sqr(eW)) : ec,
                            VSMALL
                        );
                };
                const scalar du = Foam::log(zb[s + 1]/zb[s])/n;
                const scalar r = Foam::exp(du);
                scalar z0 = zb[s], h0 = gz(z0);
                for (label k = 1; k <= n; ++k)
                {
                    const scalar z = (k == n) ? zb[s + 1] : z0*r;
                    const scalar h = gz(z);
                    const scalar p =
                        p0*Foam::exp(-min(0.5*(h0 + h)*du, scalar(50)));
                    I += 0.5*(p0*z0 + p*z)*du;
                    z0 = z; h0 = h; p0 = p;
                }
                if (s + 1 == iz1)
                {
                    phi1 = p0;
                }
            }
            phiTop = p0;
            return I;
        };

        forAll(fc, i)
        {
            const label c = fc[i];
            const label coli = cellCol[c];
            const scalar D = max(etaCol[coli] - zbCol[coli], minDepth);
            const scalar z1 = 0.5*Vc[c]/planA[i];
            scalar a = 0;

            if (sedPickup == "vanRijn")
            {
                E[i] =
                    0.00033*Foam::sqrt(sgd)*Foam::pow(sedDstar, 0.3)
                   *T15[i];
                a = sedPickupHeight;
            }
            else if (sedPickup == "reference")
            {
                a = min(sedRefHeight, 0.2*D);
                const scalar ca =
                    min
                    (
                        0.015*sedD50/a*(sedRefMean ? T15ref[i] : T15[i])
                       /Foam::pow(sedDstar, 0.3),
                        sedCaMax
                    );
                E[i] = sedWs*ca;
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

            if (a > 0 && z1 < 0.9*D && D > 2*minDepth)
            {
                // beta kappa u* of the parabolic profile below the cell
                // centre: from the mixing coefficient of the bottom cell,
                // or with a wall function at the bed (k-omega) from its bed
                // shear stress, (nu + nu_t,w) u_1/z1, since the first cell
                // of a wall function has less than kappa u* z1
                scalar K = DC[c]/(z1*(1 - z1/D));
                if (!channelMixing && nutBed[i] > 0)
                {
                    const vector u1(uFlux[c].x(), uFlux[c].y(), 0);
                    K =
                        fBot[i]*0.41/sedSct
                       *Foam::sqrt((sedNu + nutBed[i])*mag(u1)/z1);
                }
                if (sedWaveMixing)
                {
                    // the cell carries the load of the profile between
                    // the level of the exchange and its top
                    scalar Kc = K;
                    const scalar dz = 2*z1;
                    const scalar ac = min(a, 0.8*dz);
                    const scalar zs = max(z1, ac);
                    scalar phi1 = 1, phiTop = 1, I = dz;

                    // the load of the profile above ac and its value at
                    // the anchor level; with the damping of the mixing by
                    // the suspension a second time, with the damping of
                    // the concentration at the anchor level in place of
                    // that of the mean of the cell
                    for (label pass = 0; pass < (sedMixDamping ? 2 : 1); ++pass)
                    {
                        I =
                            max
                            (
                                profileLoad
                                (
                                    ac, zs, dz, D, Kc, epsWave[i], deltaS[i],
                                    phi1, phiTop
                                ),
                                1e-3*dz
                            );
                        if (sedMixDamping && pass == 0)
                        {
                            const scalar r =
                                max(phi1*dz/I*C[c], scalar(0))/0.65;
                            const scalar fNew =
                                betaMix[i]
                               *max
                                (
                                    1 + Foam::pow(r, 0.8) - 2*Foam::pow(r, 0.4),
                                    scalar(0.05)
                                );
                            const scalar ratio = fNew/max(fBot[i], SMALL);

                            DC[c] =
                                sedDiffusivity
                              + ratio*(DC[c] - sedDiffusivity);
                            fBot[i] = fNew;
                            if (!channelMixing && nutBed[i] > 0)
                            {
                                Kc *= ratio;
                            }
                            else
                            {
                                Kc = DC[c]/(z1*(1 - z1/D));
                            }
                        }
                    }
                    depFactor[i] = dz/I;
                    centreShare[i] = phi1*dz/I;
                    topShare[i] = phiTop*dz/I;
                    profA[i] = ac;
                    profK[i] = Kc;
                    profI[i] = I;
                    if (zs > z1)
                    {
                        const labelList& lf =
                            columns.columnLayerFaces()[coli];
                        if (lf.size())
                        {
                            anchorRatio[i] =
                                max
                                (
                                    1
                                  - (zs - z1)
                                   *mesh.nonOrthDeltaCoeffs()[lf.last()],
                                    scalar(0.1)
                                );
                            anchorDc[i] = Kc*zs*max(1 - zs/D, scalar(0));
                        }
                    }
                }
                else
                {
                    const scalar Z = min(sedWs/max(K, VSMALL), scalar(3));
                    const scalar R =
                        min
                        (
                            max
                            (
                                Foam::pow((z1/a)*(D - a)/(D - z1), Z),
                                scalar(1e-3)
                            ),
                            scalar(1e3)
                        );
                    const scalar k = 1/max(R, scalar(1));
                    E[i] *= k;
                    depFactor[i] = R*k;
                }
            }

            if (sedPickupDamping && sedPickup == "vanRijn" && theta[i] > 1)
            {
                E[i] /= theta[i];
            }

            E[i] *= avail[i]*sedPickupFactor;
        }

        if (sedWaveMixing && sedMixDamping)
        {
            DC.correctBoundaryConditions();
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

        // Settling flux through the faces; nothing through the surface, the
        // deposition through the bed
        surfaceScalarField phiS
        (
            "phiS",
            -(mesh.Sf() & dimensionedVector("ws", dimVelocity, vector(0, 0, sedWs)))
        );
        if (sedHindered)
        {
            phiS *= thindFace();
        }
        phiS.boundaryFieldRef()[columns.surfacePatchID()] = 0;
        phiS.boundaryFieldRef()[bottomID] = sedWs*planA*depFactor;

        // Mixing coefficient on the faces. With the exponential fitting the
        // settling flux takes the mean of the two cells and the faces it
        // crosses get the mixing coefficient D_m (P/2) coth(P/2), with D_m
        // the logarithmic mean of the two cells and P = w_s delta/D_m: the
        // flux of the exact steady profile between the two cell centres
        // (Allen & Southwell 1955), whatever the layer thickness
        surfaceScalarField DCf("DCf", fvc::interpolate(DC));
        if (sedExpSettling)
        {
            const surfaceScalarField& ndc = mesh.nonOrthDeltaCoeffs();
            const surfaceScalarField& magSf = mesh.magSf();

            auto fitted = [](const scalar dP, const scalar dN, const scalar ws, const scalar delta)
            {
                const scalar lo = max(min(dP, dN), VSMALL);
                const scalar hi = max(max(dP, dN), VSMALL);
                const scalar Dm =
                    (hi - lo > 1e-6*hi) ? (hi - lo)/Foam::log(hi/lo) : 0.5*(hi + lo);
                const scalar P = ws*delta/Dm;
                return P > 1e-6 ? Dm*0.5*P/Foam::tanh(0.5*P) : Dm;
            };

            forAll(nei, facei)
            {
                const scalar wsn = mag(phiS[facei])/magSf[facei];
                if (wsn > 1e-6*sedWs)
                {
                    if (sedWaveMixing)
                    {
                        // sqrt(eps_c^2 + eps_w^2) of the two cells, with
                        // eps_w of the height of the face
                        const scalar eW = epsWf[facei];
                        DCf[facei] =
                            fitted
                            (
                                sedDiffusivity
                              + Foam::hypot(DC[own[facei]] - sedDiffusivity, eW),
                                sedDiffusivity
                              + Foam::hypot(DC[nei[facei]] - sedDiffusivity, eW),
                                wsn,
                                1/ndc[facei]
                            );
                    }
                    else
                    {
                        DCf[facei] =
                            fitted
                            (
                                DC[own[facei]],
                                DC[nei[facei]],
                                wsn,
                                1/ndc[facei]
                            );
                    }
                }
            }
            if (sedWaveMixing)
            {
                // the face above a bottom cell whose anchor level lies
                // above its centre: fitted over the distance from the
                // anchor to the centre of the cell above, with the mixing
                // of the anchor level
                forAll(fc, i)
                {
                    const labelList& lf =
                        columns.columnLayerFaces()[cellCol[fc[i]]];
                    if (anchorDc[i] < 0 || lf.empty())
                    {
                        continue;
                    }
                    const label facei = lf.last();
                    const label above =
                        own[facei] == fc[i] ? nei[facei] : own[facei];
                    const scalar wsn = mag(phiS[facei])/magSf[facei];
                    const scalar eW = epsWf[facei];

                    DCf[facei] =
                        fitted
                        (
                            Foam::hypot(anchorDc[i], eW),
                            sedDiffusivity
                          + Foam::hypot(DC[above] - sedDiffusivity, eW),
                            wsn,
                            anchorRatio[i]/ndc[facei]
                        )
                       /anchorRatio[i];
                }
            }
            forAll(mesh.boundary(), patchi)
            {
                const fvPatch& p = mesh.boundary()[patchi];
                if (!p.coupled())
                {
                    continue;
                }
                const scalarField dP(DC.boundaryField()[patchi].patchInternalField());
                const scalarField dN(DC.boundaryField()[patchi].patchNeighbourField());
                const scalarField& pphi = phiS.boundaryField()[patchi];
                const scalarField& pmag = magSf.boundaryField()[patchi];
                const scalarField& pndc = ndc.boundaryField()[patchi];
                scalarField& pD = DCf.boundaryFieldRef()[patchi];
                forAll(pD, j)
                {
                    const scalar wsn = mag(pphi[j])/pmag[j];
                    if (wsn > 1e-6*sedWs)
                    {
                        pD[j] = fitted(dP[j], dN[j], wsn, 1/pndc[j]);
                    }
                }
            }
        }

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

        // Flux of the flow (nothing through the surface and the bed) and
        // of the settling
        surfaceScalarField phiFlow("phiC", phi);
        phiFlow.boundaryFieldRef()[columns.surfacePatchID()] = 0;
        phiFlow.boundaryFieldRef()[bottomID] = 0;

        tmp<fvScalarMatrix> tsettle;
        if (sedExpSettling)
        {
            tsettle =
                fv::gaussConvectionScheme<scalar>
                (
                    mesh,
                    phiS,
                    tmp<surfaceInterpolationScheme<scalar>>
                    (
                        new midPoint<scalar>(mesh)
                    )
                ).fvmDiv(phiS, C);
        }
        else
        {
            phiFlow += phiS;
        }

        fvScalarMatrix CEqn
        (
            fvm::ddt(C)
          + fvm::div(phiFlow, C, "div(phiC,C)")
          - fvm::laplacian(DCf, C)
         ==
            pickup
          + fvOptions(C)
        );
        if (sedWaveMixing)
        {
            // The cell above the bottom cell sees the value of the profile
            // at the anchor level of the bottom cell, centreShare C_1, in
            // place of the mean C_1 of that cell: the coefficients of C_1
            // in the mixing and the settling through the face between the
            // two are scaled by it, and those of the flow through that
            // face by topShare
            const fvScalarMatrix lapM(fvm::laplacian(DCf, C));
            const fvScalarMatrix convM
            (
                fvm::div(phiFlow, C, "div(phiC,C)")
            );
            const labelListList& layerFaces = columns.columnLayerFaces();
            scalarField& diag = CEqn.diag();
            scalarField& upper = CEqn.upper();
            scalarField& lower = CEqn.lower();

            forAll(fc, i)
            {
                const label c = fc[i];
                const labelList& lf = layerFaces[cellCol[c]];
                const scalar s = 1 - centreShare[i];
                const scalar st = 1 - topShare[i];
                if (lf.empty())
                {
                    continue;
                }
                const label f = lf.last();
                const scalar g = lapM.upper()[f];

                if (own[f] == c)
                {
                    const scalar d =
                        s*(g - tsettle().lower()[f]) - st*convM.lower()[f];
                    diag[c] -= d;
                    lower[f] += d;
                }
                else
                {
                    const scalar d =
                        s*(g - tsettle().upper()[f]) - st*convM.upper()[f];
                    diag[c] -= d;
                    upper[f] += d;
                }
            }
        }
        if (sedExpSettling)
        {
            CEqn += tsettle;
        }

        CEqn.relax();
        fvOptions.constrain(CEqn);
        CEqn.solve();
        fvOptions.correct(C);

        // Suspended load of the gauge columns [m], the volume of sediment
        // per plan area, the concentration of their bottom cells and their
        // suspended transport [m2/s], the load of each cell with the
        // velocity of that cell (createGauges.H)
        if (gaugeBedStress && gaugePoints.size())
        {
            const label start = bp.patch().start();
            List<FixedList<scalar, 4>> gLoad(gaugePoints.size());

            forAll(gaugeColumn, gaugei)
            {
                FixedList<scalar, 4>& v = gLoad[gaugei];
                v = Zero;

                if (gaugeColumn[gaugei] >= 0)
                {
                    const label coli = gaugeColumn[gaugei];
                    const label i = columns.columnBottomFace()[coli] - start;
                    for (const label ci : columns.columnCells()[coli])
                    {
                        const scalar m = C[ci]*Vc[ci]/planA[i];
                        v[0] += m;
                        v[2] += m*uFlux[ci].x();
                        v[3] += m*uFlux[ci].y();
                    }
                    v[1] = C[fc[i]];
                }
                forAll(v, k)
                {
                    reduce(v[k], sumOp<scalar>());
                }
            }

            if (Pstream::master())
            {
                OFstream& os = gaugeLoadFilePtr();

                os  << runTime.value();
                forAll(gLoad, gaugei)
                {
                    forAll(gLoad[gaugei], k)
                    {
                        os  << tab << gLoad[gaugei][k];
                    }
                }
                os  << endl;
            }
        }

        // Concentration at the heights gaugeConcentrationHeights above the
        // bed at the gauge columns (createGauges.H): along the exponential
        // profile between two cell centres, the value of the top cell
        // above its centre, and below the centre of the bottom cell the
        // value of that cell or, with waveMixing, the profile that the
        // cell carries above the level of the exchange with the bed
        if (gaugeConcHeights.size() && gaugePoints.size())
        {
            const label start = bp.patch().start();
            const label nh = gaugeConcHeights.size();
            List<scalarList> gConc(gaugePoints.size(), scalarList(nh, Zero));

            forAll(gaugeColumn, gaugei)
            {
                scalarList& v = gConc[gaugei];

                if (gaugeColumn[gaugei] >= 0)
                {
                    const label coli = gaugeColumn[gaugei];
                    const label i = columns.columnBottomFace()[coli] - start;
                    const labelList& cc = columns.columnCells()[coli];
                    const scalar D =
                        max(etaCol[coli] - zbCol[coli], minDepth);
                    const scalar dz = Vc[fc[i]]/planA[i];
                    const bool prof = sedWaveMixing && profA[i] > 0;

                    // heights of the cell centres above the bed
                    scalarList zc(cc.size());
                    forAll(cc, k)
                    {
                        zc[k] = mesh.C()[cc[k]].z() - zbCol[coli];
                    }
                    labelList order;
                    sortedOrder(zc, order);

                    forAll(gaugeConcHeights, hi)
                    {
                        const scalar z = gaugeConcHeights[hi];
                        scalar zl = zc[order[0]], cl = C[cc[order[0]]];

                        if (prof)
                        {
                            scalar phiz = 1, phiTop = 1;
                            profileLoad
                            (
                                profA[i], min(max(z, profA[i]), dz), dz, D,
                                profK[i], epsWave[i], deltaS[i], phiz, phiTop
                            );
                            if (z <= dz)
                            {
                                v[hi] = phiz*dz/profI[i]*C[fc[i]];
                                continue;
                            }
                            zl = dz;
                            cl = phiTop*dz/profI[i]*C[fc[i]];
                        }
                        else if (z <= zl)
                        {
                            v[hi] = cl;
                            continue;
                        }

                        label k = 1;
                        while (k < order.size() && zc[order[k]] < z)
                        {
                            zl = zc[order[k]];
                            cl = C[cc[order[k]]];
                            ++k;
                        }
                        if (k == order.size())
                        {
                            v[hi] = cl;
                        }
                        else
                        {
                            const scalar zu = zc[order[k]];
                            const scalar cu = C[cc[order[k]]];
                            const scalar w = (z - zl)/max(zu - zl, VSMALL);

                            v[hi] =
                                (cl > VSMALL && cu > VSMALL)
                              ? cl*Foam::pow(cu/cl, w)
                              : cl + w*(cu - cl);
                        }
                    }
                }
                forAll(v, hi)
                {
                    reduce(v[hi], sumOp<scalar>());
                }
            }

            if (Pstream::master())
            {
                OFstream& os = gaugeConcFilePtr();

                os  << runTime.value();
                forAll(gConc, gaugei)
                {
                    forAll(gConc[gaugei], hi)
                    {
                        os  << tab << gConc[gaugei][hi];
                    }
                }
                os  << endl;
            }
        }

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
                    0.053*Foam::sqrt(sgd)*sedD50*T21[i]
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
