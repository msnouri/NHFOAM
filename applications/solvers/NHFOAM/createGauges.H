// Time averages of further scalar fields (createFields.H), e.g.
// averaging { fields (k nut); }: <name>Mean. Set up here, after the fields
// of the sediment, so that its concentration C and its Shields number
// shields can be averaged too
const wordList avgScalarNames
(
    avgDictPtr
  ? avgDictPtr->getOrDefault<wordList>("fields", wordList())
  : wordList()
);
PtrList<volScalarField> avgScalarMeans(avgScalarNames.size());

forAll(avgScalarNames, i)
{
    const volScalarField& f =
        mesh.lookupObject<volScalarField>(avgScalarNames[i]);

    avgScalarMeans.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                avgScalarNames[i] + "Mean",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar(f.dimensions(), Zero)
        )
    );
}

// Wave gauges: free-surface elevation of the column nearest to each point,
// written every time step to postProcessing/gauges/<startTime>/eta.dat
//
//     gauges
//     {
//         G1  (5.7 0 0);
//         G2  (10.5 0 0);
//     }

wordList gaugeNames;
List<point> gaugePoints;

if (nhProperties.found("gauges"))
{
    const dictionary& gaugeDict = nhProperties.subDict("gauges");

    gaugeNames = gaugeDict.toc();
    gaugePoints.setSize(gaugeNames.size());

    forAll(gaugeNames, gaugei)
    {
        gaugePoints[gaugei] = gaugeDict.get<point>(gaugeNames[gaugei]);
    }
}

// Local column of each gauge on its owning processor, -1 elsewhere
labelList gaugeColumn(gaugePoints.size(), -1);

forAll(gaugePoints, gaugei)
{
    scalar dist = GREAT;
    const label coli = columns.findNearestColumn(gaugePoints[gaugei], dist);
    const scalar minDist = returnReduce(dist, minOp<scalar>());

    // Ties (within round-off) go to the lowest processor
    label owner =
    (
        (coli >= 0 && dist <= minDist*(1 + 1e-9) + 1e-14)
      ? Pstream::myProcNo()
      : labelMax
    );
    reduce(owner, minOp<label>());

    if (owner == Pstream::myProcNo())
    {
        gaugeColumn[gaugei] = coli;
    }
}

// gaugeInterpolation nearest | linear. nearest (the default) writes the
// elevation of the column nearest to the gauge. linear interpolates it at
// the gauge: the column whose surface face contains the point is split into
// triangles of its centre and two neighbouring face points, and the
// elevation is the barycentric combination of the column value and the
// values at the two points (sigmaColumns::surfacePointValues, the inverse-
// distance average of the columns around a point, as for the mesh motion).
// A linear surface on a uniform grid is reproduced exactly. The columns
// move only vertically, so the triangle and its weights are found once.
// A gauge outside every column (beyond the boundary) keeps the nearest
// column. Velocity, stress and concentration records keep the nearest column
const word gaugeInterpName
(
    nhProperties.getOrDefault<word>("gaugeInterpolation", "nearest")
);

if (gaugeInterpName != "nearest" && gaugeInterpName != "linear")
{
    FatalIOErrorInFunction(nhProperties)
        << "gaugeInterpolation " << gaugeInterpName
        << " is not nearest or linear" << exit(FatalIOError);
}

const bool gaugeInterp(gaugeInterpName == "linear");

// Per gauge: interpolated (on every processor), and on the processor whose
// column contains it the column, the two surface points and the weights
boolList gaugeInterpOn(gaugePoints.size(), false);
labelList gaugeTriCol(gaugePoints.size(), -1);
List<FixedList<label, 2>> gaugeTriPts(gaugePoints.size());
List<FixedList<scalar, 3>> gaugeTriW(gaugePoints.size());

if (gaugeInterp)
{
    const polyPatch& sp = columns.surfacePatch();
    const faceList& lf = sp.localFaces();
    const pointField& lp = sp.localPoints();
    const vectorField& cc = columns.columnCentre();

    forAll(gaugePoints, gaugei)
    {
        const point& P = gaugePoints[gaugei];
        label found = -1;
        FixedList<label, 2> pts(label(-1));
        FixedList<scalar, 3> w(scalar(0));

        forAll(lf, coli)
        {
            const face& f = lf[coli];

            // Horizontal bounding box of the face
            scalar x0 = GREAT, x1 = -GREAT, y0 = GREAT, y1 = -GREAT;
            forAll(f, fpi)
            {
                x0 = min(x0, lp[f[fpi]].x());
                x1 = max(x1, lp[f[fpi]].x());
                y0 = min(y0, lp[f[fpi]].y());
                y1 = max(y1, lp[f[fpi]].y());
            }
            const scalar tol = 1e-9*max(x1 - x0, y1 - y0);
            if
            (
                P.x() < x0 - tol || P.x() > x1 + tol
             || P.y() < y0 - tol || P.y() > y1 + tol
            )
            {
                continue;
            }

            const point& c = cc[coli];
            forAll(f, fpi)
            {
                const point& a = lp[f[fpi]];
                const point& b = lp[f.nextLabel(fpi)];
                const scalar det =
                    (a.x() - c.x())*(b.y() - c.y())
                  - (b.x() - c.x())*(a.y() - c.y());
                if (mag(det) < VSMALL)
                {
                    continue;
                }
                const scalar la =
                (
                    (P.x() - c.x())*(b.y() - c.y())
                  - (b.x() - c.x())*(P.y() - c.y())
                )/det;
                const scalar lb =
                (
                    (a.x() - c.x())*(P.y() - c.y())
                  - (P.x() - c.x())*(a.y() - c.y())
                )/det;
                const scalar lc = 1 - la - lb;
                if (la >= -1e-9 && lb >= -1e-9 && lc >= -1e-9)
                {
                    found = coli;
                    pts[0] = f[fpi];
                    pts[1] = f.nextLabel(fpi);
                    w[0] = lc;
                    w[1] = la;
                    w[2] = lb;
                    break;
                }
            }
            if (found >= 0)
            {
                break;
            }
        }

        // Points on a processor boundary go to the lowest processor
        label owner = (found >= 0 ? Pstream::myProcNo() : labelMax);
        reduce(owner, minOp<label>());

        if (owner == labelMax)
        {
            WarningInFunction
                << "Gauge " << gaugeNames[gaugei] << " at " << P
                << " lies in no column: it keeps the nearest column" << endl;
            continue;
        }

        gaugeInterpOn[gaugei] = true;

        if (owner == Pstream::myProcNo())
        {
            gaugeTriCol[gaugei] = found;
            gaugeTriPts[gaugei] = pts;
            gaugeTriW[gaugei] = w;

            Pout<< "Gauge " << gaugeNames[gaugei] << " at " << P
                << ": interpolated in the column at " << cc[found]
                << " with weights " << w << endl;
        }
    }
}

autoPtr<OFstream> gaugeFilePtr;

if (gaugePoints.size() && Pstream::master())
{
    const fileName caseDir
    (
        Pstream::parRun() ? runTime.path()/".." : runTime.path()
    );
    const fileName gaugeDir
    (
        caseDir/"postProcessing"/"gauges"/runTime.timeName()
    );

    mkDir(gaugeDir);

    gaugeFilePtr.reset(new OFstream(gaugeDir/"eta.dat"));

    OFstream& os = gaugeFilePtr();
    os.precision(10);

    os  << "# Free-surface elevation eta [m] "
        << (gaugeInterp ? "interpolated linearly at the gauge" : "at the nearest column")
        << nl;
    forAll(gaugeNames, gaugei)
    {
        os  << "# " << gaugeNames[gaugei] << " " << gaugePoints[gaugei] << nl;
    }
    os  << "# Time";
    forAll(gaugeNames, gaugei)
    {
        os  << tab << gaugeNames[gaugei];
    }
    os  << endl;
}

// Velocity at the gauges (gaugeVelocity yes): depth-averaged, surface-layer
// and bottom-layer horizontal velocity of the gauge columns, written to
// postProcessing/gauges/<startTime>/U.dat. With eta.dat these are the
// boundary records for a nested model (theory timeSeries with stations)
const bool gaugeVelocity
(
    nhProperties.getOrDefault<bool>("gaugeVelocity", false)
);
autoPtr<OFstream> gaugeUFilePtr;

if (gaugeVelocity && gaugePoints.size() && Pstream::master())
{
    const fileName caseDir
    (
        Pstream::parRun() ? runTime.path()/".." : runTime.path()
    );
    gaugeUFilePtr.reset
    (
        new OFstream
        (
            caseDir/"postProcessing"/"gauges"/runTime.timeName()/"U.dat"
        )
    );
    OFstream& os = gaugeUFilePtr();
    os.precision(10);
    os  << "# Horizontal velocity [m/s] at the gauge columns: depth average"
        << " (uMean vMean), surface layer (uTop vTop), bottom layer"
        << " (uBot vBot)" << nl << "# Time";
    forAll(gaugeNames, gaugei)
    {
        const word& n = gaugeNames[gaugei];
        os  << tab << n << "_uMean" << tab << n << "_vMean"
            << tab << n << "_uTop" << tab << n << "_vTop"
            << tab << n << "_uBot" << tab << n << "_vBot";
    }
    os  << endl;
}

// Bed shear stress at the gauges (gaugeBedStress yes): the horizontal
// components of the stress of the flow on the bed over the density [m2/s2],
// as the momentum equation has it: the quadratic bottom friction
// Cd |u_h| u of the bottom cell (bottomFriction) and the stress
// (nu + nu_t) du/dn of the bottom patch (a no-slip bed, with a wall
// function or without one; zero on a slip bed), written to
// postProcessing/gauges/<startTime>/tauBed.dat
const bool gaugeBedStress
(
    nhProperties.getOrDefault<bool>("gaugeBedStress", false)
);
autoPtr<OFstream> gaugeTauFilePtr;

if (gaugeBedStress && gaugePoints.size() && Pstream::master())
{
    const fileName caseDir
    (
        Pstream::parRun() ? runTime.path()/".." : runTime.path()
    );
    gaugeTauFilePtr.reset
    (
        new OFstream
        (
            caseDir/"postProcessing"/"gauges"/runTime.timeName()/"tauBed.dat"
        )
    );
    OFstream& os = gaugeTauFilePtr();
    os.precision(10);
    os  << "# Bed shear stress over the density [m2/s2] at the gauge columns,"
        << " horizontal components (taux tauy): bottom friction and the"
        << " viscous stress of the bottom patch" << nl << "# Time";
    forAll(gaugeNames, gaugei)
    {
        const word& n = gaugeNames[gaugei];
        os  << tab << n << "_taux" << tab << n << "_tauy";
    }
    os  << endl;
}

// With sediment, gaugeBedStress also writes the skin friction that the
// sediment takes (sediment.H): its stress over the density [m2/s2], along
// the velocity that the skinFriction option takes it from, and the velocity
// of the bottom cell, to postProcessing/gauges/<startTime>/tauSkin.dat
autoPtr<OFstream> gaugeSkinFilePtr;

if (gaugeBedStress && sedimentOn && gaugePoints.size() && Pstream::master())
{
    const fileName caseDir
    (
        Pstream::parRun() ? runTime.path()/".." : runTime.path()
    );
    gaugeSkinFilePtr.reset
    (
        new OFstream
        (
            caseDir/"postProcessing"/"gauges"/runTime.timeName()/"tauSkin.dat"
        )
    );
    OFstream& os = gaugeSkinFilePtr();
    os.precision(10);
    os  << "# Skin friction of the sediment over the density [m2/s2] at the"
        << " gauge columns (taux tauy), and the velocity of the bottom cell"
        << " [m/s] (ux uy)" << nl << "# Time";
    forAll(gaugeNames, gaugei)
    {
        const word& n = gaugeNames[gaugei];
        os  << tab << n << "_taux" << tab << n << "_tauy"
            << tab << n << "_ux" << tab << n << "_uy";
    }
    os  << endl;
}

// and, with a suspended load, that load of the gauge columns [m] (the
// volume of sediment per plan area), the concentration of their bottom
// cells and their suspended transport [m2/s], to
// postProcessing/gauges/<startTime>/sedLoad.dat
autoPtr<OFstream> gaugeLoadFilePtr;

if
(
    gaugeBedStress && sedimentOn && sedSuspended && gaugePoints.size()
 && Pstream::master()
)
{
    const fileName caseDir
    (
        Pstream::parRun() ? runTime.path()/".." : runTime.path()
    );
    gaugeLoadFilePtr.reset
    (
        new OFstream
        (
            caseDir/"postProcessing"/"gauges"/runTime.timeName()/"sedLoad.dat"
        )
    );
    OFstream& os = gaugeLoadFilePtr();
    os.precision(10);
    os  << "# Suspended load of the gauge columns [m] (load), concentration"
        << " of their bottom cells (C1) and suspended transport [m2/s]"
        << " (qsx qsy)" << nl << "# Time";
    forAll(gaugeNames, gaugei)
    {
        const word& n = gaugeNames[gaugei];
        os  << tab << n << "_load" << tab << n << "_C1"
            << tab << n << "_qsx" << tab << n << "_qsy";
    }
    os  << endl;
}

// Concentration of the suspended sediment at given heights above the bed at
// the gauge columns, written to
// postProcessing/gauges/<startTime>/sedConc.dat
//
//     gaugeConcentrationHeights (0.015 0.05 0.1);
//
// Between two cell centres it is taken along the exponential profile that
// joins them (the profile of the exponential fitting), and above the centre
// of the top cell it is the value of that cell. Below the centre of the
// bottom cell it is the value of that cell, or, with waveMixing, the
// profile that the bottom cell carries (sediment.H): from the level of the
// exchange with the bed, below which the value of that level stands, to
// the top of the cell
const scalarList gaugeConcHeights
(
    nhProperties.getOrDefault<scalarList>
    (
        "gaugeConcentrationHeights",
        scalarList()
    )
);
autoPtr<OFstream> gaugeConcFilePtr;

if
(
    gaugeConcHeights.size() && sedimentOn && sedSuspended
 && gaugePoints.size() && Pstream::master()
)
{
    const fileName caseDir
    (
        Pstream::parRun() ? runTime.path()/".." : runTime.path()
    );
    gaugeConcFilePtr.reset
    (
        new OFstream
        (
            caseDir/"postProcessing"/"gauges"/runTime.timeName()/"sedConc.dat"
        )
    );
    OFstream& os = gaugeConcFilePtr();
    os.precision(10);
    os  << "# Concentration of the suspended sediment (volume fraction) at"
        << " the gauge columns at the heights above the bed [m]:";
    forAll(gaugeConcHeights, hi)
    {
        os  << ' ' << gaugeConcHeights[hi];
    }
    os  << nl << "# Time";
    forAll(gaugeNames, gaugei)
    {
        forAll(gaugeConcHeights, hi)
        {
            os  << tab << gaugeNames[gaugei] << "_c" << hi + 1;
        }
    }
    os  << endl;
}


// Free-surface snapshots: x, y, bed and eta of every column at the end of the
// time step nearest to each listed time, written to
// postProcessing/surface/<time>.dat by the master (the free surface of
// NHWAVE's field output, without writing the full fields)
//
//     surfaceSnapshots (15.3 15.8 16.3);

scalarList snapshotTimes
(
    nhProperties.getOrDefault<scalarList>("surfaceSnapshots", scalarList())
);
Foam::sort(snapshotTimes);

label nextSnapshot = 0;
while
(
    nextSnapshot < snapshotTimes.size()
 && snapshotTimes[nextSnapshot] < runTime.value()
)
{
    ++nextSnapshot;
}

fileName snapshotDir;

if (snapshotTimes.size())
{
    snapshotDir =
    (
        Pstream::parRun() ? runTime.path()/".." : runTime.path()
    )/"postProcessing"/"surface";

    if (Pstream::master())
    {
        mkDir(snapshotDir);
    }

    Info<< "Free-surface snapshots at " << snapshotTimes.size() - nextSnapshot
        << " times in postProcessing/surface" << nl << endl;
}


// Discharge through vertical sections, e.g. over the crest of a structure
// (overtopping): the flux of all column faces that a vertical plane
// separates, positive along the normal, and its time integral.  Written
// every time step to postProcessing/discharge/<startTime>/discharge.dat.
//
//     discharge
//     {
//         crest
//         {
//             point   (12 0 0);     // a point of the plane
//             normal  (1 0 0);      // its horizontal normal
//             // box  (11 0 -1) (13 5 1);  // optional: only the faces
//                                          //   with their centre in the box
//         }
//     }
//
// The faces lie between the columns on either side of the plane, so the
// section follows the column boundaries nearest to it.  The volume is
// integrated with the weights of the free-surface equation and is the
// change of the water volume behind the section to round-off (without
// wetting and drying).  A restart continues it.
wordList dischargeNames;
List<labelList> dischargeFaces;                 // internal faces
List<scalarField> dischargeSigns;
List<List<labelPair>> dischargePatchFaces;      // (patch, face) on processors
scalarField dischargeLength;
scalarField dischargeQ;
scalarField dischargeV;
scalarField dischargeV0;

if (nhProperties.found("discharge"))
{
    const dictionary& dDict = nhProperties.subDict("discharge");
    const vector gHat(g.value()/mag(g.value()));
    const vectorField& C = mesh.C().primitiveField();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const pointField& pts = mesh.points();

    dischargeNames = dDict.toc();

    const label nSec = dischargeNames.size();
    dischargeFaces.setSize(nSec);
    dischargeSigns.setSize(nSec);
    dischargePatchFaces.setSize(nSec);
    dischargeLength.setSize(nSec, 0);
    dischargeQ.setSize(nSec, 0);
    dischargeV.setSize(nSec, 0);
    dischargeV0.setSize(nSec, 0);

    // Horizontal length of a face between two columns: its area over the
    // length of its vertical edge
    auto faceLength = [&](const label facei)
    {
        const face& f = mesh.faces()[facei];
        scalar dz = 0;
        forAll(f, i)
        {
            const vector d(pts[f[i]] - pts[f[f.fcIndex(i)]]);
            const scalar dv = mag(d & gHat);

            if (mag(d - (d & gHat)*gHat) < 1e-6*(dv + VSMALL))
            {
                dz = max(dz, dv);
            }
        }
        return dz > VSMALL ? mag(mesh.faceAreas()[facei])/dz : 0;
    };

    forAll(dischargeNames, seci)
    {
        const dictionary& sd = dDict.subDict(dischargeNames[seci]);
        const point p0(sd.get<point>("point"));
        vector n(sd.get<vector>("normal"));
        n -= (n & gHat)*gHat;

        if (mag(n) < SMALL)
        {
            FatalIOErrorInFunction(sd)
                << "discharge section " << dischargeNames[seci]
                << ": the normal must have a horizontal part"
                << exit(FatalIOError);
        }
        n /= mag(n);

        const bool hasBox = sd.found("box");
        boundBox box;
        if (hasBox)
        {
            ITstream& is = sd.lookup("box");
            const point bMin(is);
            const point bMax(is);
            box = boundBox(bMin, bMax);
        }

        DynamicList<label> faces;
        DynamicList<scalar> signs;
        DynamicList<labelPair> pFaces;
        scalar length = 0;

        forAll(nei, facei)
        {
            const bool so = ((C[own[facei]] - p0) & n) >= 0;
            const bool sn = ((C[nei[facei]] - p0) & n) >= 0;

            if (so != sn && (!hasBox || box.contains(mesh.Cf()[facei])))
            {
                faces.append(facei);
                signs.append(sn ? 1 : -1);
                length += faceLength(facei);
            }
        }

        // Faces between processors: counted where the plane is ahead
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& pp = mesh.boundary()[patchi];

            if (pp.coupled())
            {
                const vectorField Cn
                (
                    mesh.C().boundaryField()[patchi].patchNeighbourField()
                );
                const labelUList& fc = pp.faceCells();

                forAll(fc, i)
                {
                    const bool so = ((C[fc[i]] - p0) & n) >= 0;
                    const bool sn = ((Cn[i] - p0) & n) >= 0;

                    if
                    (
                        !so && sn
                     && (!hasBox || box.contains(pp.Cf()[i]))
                    )
                    {
                        pFaces.append(labelPair(patchi, i));
                        length += faceLength(pp.start() + i);
                    }
                }
            }
        }

        dischargeFaces[seci].transfer(faces);
        dischargeSigns[seci] = scalarField(signs);
        dischargePatchFaces[seci].transfer(pFaces);

        label nFaces =
            dischargeFaces[seci].size() + dischargePatchFaces[seci].size();
        reduce(nFaces, sumOp<label>());
        reduce(length, sumOp<scalar>());

        label nLayers = 1;
        forAll(columns.columnCells(), coli)
        {
            nLayers = max(nLayers, columns.columnCells()[coli].size());
        }
        reduce(nLayers, maxOp<label>());

        dischargeLength[seci] = length/nLayers;

        if (!nFaces)
        {
            FatalIOErrorInFunction(sd)
                << "discharge section " << dischargeNames[seci]
                << " cuts no faces between columns" << exit(FatalIOError);
        }

        Info<< "Discharge section " << dischargeNames[seci] << ": "
            << nFaces << " faces, length " << dischargeLength[seci]
            << " m" << endl;
    }

    if (restartState && nhState.found("dischargeVolume"))
    {
        const scalarField v(nhState.lookup("dischargeVolume"));
        const scalarField v0(nhState.lookup("dischargeVolume0"));

        if (v.size() == nSec)
        {
            dischargeV = v;
            dischargeV0 = v0;

            if (nhState.found("dischargeRate"))
            {
                dischargeQ = scalarField(nhState.lookup("dischargeRate"));
            }
        }
    }
    Info<< endl;
}

autoPtr<OFstream> dischargeFilePtr;

if (dischargeNames.size() && Pstream::master())
{
    const fileName dir
    (
        runTime.globalPath()/"postProcessing"/"discharge"/runTime.timeName()
    );
    mkDir(dir);

    dischargeFilePtr.reset(new OFstream(dir/"discharge.dat"));

    OFstream& os = dischargeFilePtr();
    os.precision(10);

    os  << "# Discharge Q [m3/s] through each section (positive along its"
        << " normal) and its time integral V [m3]" << nl;
    forAll(dischargeNames, seci)
    {
        os  << "# " << dischargeNames[seci] << " length "
            << dischargeLength[seci] << nl;
    }
    os  << "# Time";
    forAll(dischargeNames, seci)
    {
        os  << tab << "Q_" << dischargeNames[seci]
            << tab << "V_" << dischargeNames[seci];
    }
    os  << endl;
}


// Pressure force on patches (walls of structures, the bed): the integral
// of the pressure over the faces of the patches, from the fluid onto the
// boundary, and its moment about a point.  The pressure is the full one
// (hydrostatic and non-hydrostatic) above atmospheric.  Written every time
// step to postProcessing/forces/<startTime>/<name>.dat.
//
//     forces
//     {
//         wall
//         {
//             patches (right);
//             origin  (0 0 0);      // point of the moment (default)
//             rho     1000;         // density (default)
//             // box  (0 0 -1) (1 5 1);    // optional: only the faces
//                                          //   with their centre in the box
//         }
//     }
wordList forceNames;
List<labelList> forcePatches;
List<point> forceOrigins;
scalarField forceRho;
List<boundBox> forceBoxes;
boolList forceHasBox;
PtrList<OFstream> forceFiles;

if (nhProperties.found("forces"))
{
    const dictionary& fDict = nhProperties.subDict("forces");

    forceNames = fDict.toc();

    const label nF = forceNames.size();
    forcePatches.setSize(nF);
    forceOrigins.setSize(nF);
    forceRho.setSize(nF);
    forceBoxes.setSize(nF);
    forceHasBox.setSize(nF, false);
    forceFiles.setSize(nF);

    forAll(forceNames, fi)
    {
        const dictionary& fd = fDict.subDict(forceNames[fi]);

        forcePatches[fi] =
            mesh.boundaryMesh().patchSet
            (
                fd.get<wordRes>("patches")
            ).sortedToc();
        forceOrigins[fi] = fd.getOrDefault<point>("origin", point::zero);
        forceRho[fi] = fd.getOrDefault<scalar>("rho", 1000);

        if (fd.found("box"))
        {
            ITstream& is = fd.lookup("box");
            const point bMin(is);
            const point bMax(is);
            forceBoxes[fi] = boundBox(bMin, bMax);
            forceHasBox[fi] = true;
        }

        if (forcePatches[fi].empty())
        {
            FatalIOErrorInFunction(fd)
                << "forces " << forceNames[fi] << ": no patches found"
                << exit(FatalIOError);
        }

        Info<< "Pressure force " << forceNames[fi] << " on "
            << forcePatches[fi].size() << " patches, rho = " << forceRho[fi]
            << endl;

        if (Pstream::master())
        {
            const fileName dir
            (
                runTime.globalPath()/"postProcessing"/"forces"
               /runTime.timeName()
            );
            mkDir(dir);

            forceFiles.set(fi, new OFstream(dir/(forceNames[fi] + ".dat")));
            forceFiles[fi].precision(10);
            forceFiles[fi]
                << "# Pressure force [N] on the patches and its moment [N m]"
                << " about " << forceOrigins[fi] << nl
                << "# Time" << tab << "Fx" << tab << "Fy" << tab << "Fz"
                << tab << "Mx" << tab << "My" << tab << "Mz" << endl;
        }
    }
    Info<< endl;
}
