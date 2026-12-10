#!/usr/bin/env python3
"""Wave-driven circulation on a barred beach with two rip channels: test B
of Haller, Dalrymple & Svendsen (2002), as SWASH ran it (Zijlema, Stelling
& Smit 2011, section 5.11).

Regular waves, H = 4.75 cm, T = 1 s, normally incident, enter at the most
offshore gauge (x = 3.95 m from the wavemaker of the basin; depth 0.374 m);
the domain is 13.05 m long and 18.2 m wide with closed sides.  SWASH: dx =
dy = 5 cm, one layer, dt = 0.01 s, 1638 s, Manning n = 0.017, a mixing
length of 3 cm, a radiation condition at the shoreline.

The bed and the measurements (wave height and set-up along y = 11.23 m,
over the bar, and y = 13.68 m, in a channel; mean currents along x = 10,
11.2, 12.2, 13 and 14 m) are read from the figures of the paper by
digitize_zijlema2011.py into $ZIJLEMA2011_DATA.  The bed of the figure is on
a 0.15 m lattice.

usage: haller.py <dir>            build the cases of RUNS in <dir>
"""
import os
import re
import subprocess
import numpy as np
import make_case as mc
import swash_flumes as sf

G = 9.81
X0, LX, LY = 3.95, 13.05, 18.2
D0 = 0.374
H0, T0 = 0.0475, 1.0
Y_LINES = (11.23, 13.68)
X_LINES = (10.0, 11.2, 12.2, 13.0, 14.0)


def bed_grid():
    with open(os.path.join(sf.DATA, "haller_B_bathy.txt")) as f:
        head = f.readline()
    x0, dxb, dyb = (float(v) for v in re.findall(r"= ([0-9.]+)", head)[:1]
                    + re.findall(r"\+ ([0-9.]+) i", head) + re.findall(r"y = ([0-9.]+) j", head))
    Z = sf.load("haller_B_bathy.txt")
    return x0 + dxb * np.arange(Z.shape[0]), dyb * np.arange(Z.shape[1]), Z


def zb(x, y):
    """Bed of the figure, bilinear, with the values of its edges outside;
    the first 0.2 m at the wavemaker are at the depth of the wave (0.374 m),
    the next 0.4 m lead over to the figure's bed (0.37-0.38 m there)."""
    xb, yb, Z = bed_grid()
    x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
    fx = np.clip((x - xb[0]) / (xb[1] - xb[0]), 0, len(xb) - 1 - 1e-9)
    fy = np.clip((y - yb[0]) / (yb[1] - yb[0]), 0, len(yb) - 1 - 1e-9)
    i, j = fx.astype(int), fy.astype(int)
    a, b = fx - i, fy - j
    z = ((1 - a) * (1 - b) * Z[i, j] + a * (1 - b) * Z[i + 1, j]
         + (1 - a) * b * Z[i, j + 1] + a * b * Z[i + 1, j + 1])
    w = np.clip((x - X0 - 0.2) / 0.4, 0, 1)
    return (1 - w) * (-D0) + w * z


def grid(dx, dy=None, length=LX):
    nx, ny = int(round(length / dx)), int(round(LY / (dy or dx)))
    return nx, ny, length / nx, LY / ny


def cell_bed(dx, dy=None, length=LX):
    nx, ny, ddx, dy = grid(dx, dy, length)
    X, Y = np.meshgrid(X0 + ddx * np.arange(nx + 1), dy * np.arange(ny + 1))
    Zn = zb(X, Y)
    return 0.25 * (Zn[:-1, :-1] + Zn[:-1, 1:] + Zn[1:, :-1] + Zn[1:, 1:])


def nhfoam(case, dx=0.05, dy=0.2, length=11.65, nz=1, dt=0.01, endTime=1638.0, tStat=200.0,
           film=0.002, manning=0.017, brk="wave_visc_limit", les_Ck=None, nproc=2,
           writeEvery=100.0, gauge_dx=0.1, conv="Gauss limitedLinearV 1", pTol=1e-8):
    """The basin in NHFOAM, from x = 3.95 m over `length` (11.65 m: to
    x = 15.6 m, 3 cm above still water; SWASH: 13.05 m) with columns of dx
    by dy (the crests of the incident waves lie along y), the boundary
    wavemaker (linear, active
    absorption, layerAverage), a beach with wetting and drying in place of
    the radiation condition, Manning friction, and the breaking set brk of
    swash_flumes.BREAKING.  Means of the velocity and the surface from
    tStat on; gauges along the two cross-shore lines.  ./Allrun continues
    from the last written time (every writeEvery seconds)."""
    nx, ny, ddx, dy = grid(dx, dy, length)
    D = 0.4
    mc.write(case, "system/blockMeshDict", "dictionary", f"""
convertToMeters 1;
vertices
(
    ({X0} 0 {-D}) ({X0 + length} 0 {-D}) ({X0 + length} {LY} {-D}) ({X0} {LY} {-D})
    ({X0} 0 0) ({X0 + length} 0 0) ({X0 + length} {LY} 0) ({X0} {LY} 0)
);
blocks ( hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) simpleGrading (1 1 1) );
edges ();
boundary
(
    surface {{ type patch; faces ((4 5 6 7)); }}
    bottom  {{ type wall;  faces ((0 3 2 1)); }}
    left    {{ type wall;  faces ((0 4 7 3)); }}
    right   {{ type wall;  faces ((1 2 6 5)); }}
    south   {{ type wall;  faces ((0 1 5 4)); }}
    north   {{ type wall;  faces ((3 7 6 2)); }}
);
mergePatchPairs ();
""")
    gl = []
    for k, yl in enumerate(Y_LINES):
        yg = (np.floor(yl / dy) + 0.5) * dy
        gl += [f"    G{k}_{i:03d}    ({x:.4f} {yg:.4f} 0);"
               for i, x in enumerate(np.arange(X0 + 0.5 * ddx, X0 + length, gauge_dx))]
    extra = f"""
wettingDrying
{{
    minDepth    {film:g};
}}

bottomFriction
{{
    manning     {manning:g};
}}

averaging
{{
    timeStart   {tStat:g};
}}

gauges
{{
{chr(10).join(gl)}
}}
"""
    if sf.BREAKING[brk]:
        extra += f"\nbreaking\n{{\n    {sf.BREAKING[brk]}\n}}\n"
    mc.constant_files(case, nh_extra=extra)
    mc.system_files(case, endTime=endTime, deltaT=dt,
                    writeInterval=int(round(writeEvery / dt)), nCorr=3, nNonOrth=1,
                    pTol=pTol, conv=conv)
    cd = os.path.join(case, "system/controlDict")
    txt = open(cd).read().replace("startFrom       startTime;", "startFrom       latestTime;")
    open(cd, "w").write(txt.replace("purgeWrite      0;", "purgeWrite      2;"))
    mc.common_fields(case, walls=("left", "right", "south", "north"), empty=False)
    if les_Ck:
        mc.les_files(case, Ck=les_Ck, patches={n: "zeroGradient" for n in (
            "surface", "bottom", "left", "right", "south", "north")})
    mc.set_patch(case, "U", "left", mc.wave_bc("left", f"""theory      linear;
        waveHeight  {H0:g};
        wavePeriod  {T0:g};
        depth       {D0:g};
        direction   (1 0 0);
        rampTime    {5 * T0:g};""", absorb=True, layerAverage=True))
    mc.write(case, "system/decomposeParDict", "dictionary", f"""numberOfSubdomains {nproc};
method          structured;     // whole columns on one processor
structuredCoeffs
{{
    method      simple;
    patches     (bottom);
    simpleCoeffs
    {{
        n       (1 {nproc} 1);
    }}
}}
""")
    mc.allrun(case, f"""
[ -d processor0 ] || runApplication decomposePar
mpirun -n {nproc} NHFOAM -parallel >> log.NHFOAM 2>&1
reconstructPar -latestTime > log.reconstructPar 2>&1
""")

    # mesh: flat box, then the points onto the bed (dry columns: the film)
    subprocess.run(["blockMesh", "-case", case], check=True,
                   stdout=open(os.path.join(case, "log.blockMesh"), "w"))
    pf = os.path.join(case, "constant/polyMesh/points")
    txt = open(pf).read()
    head, rest = txt.split("(", 1)
    n = int(head.strip().split()[-1])
    body, tail = rest.rsplit(")", 1)
    P = np.array(re.findall(r"\(([-0-9.eE+]+) ([-0-9.eE+]+) ([-0-9.eE+]+)\)", body), float)
    assert len(P) == n
    zbp = zb(P[:, 0], P[:, 1])
    ztop = np.maximum(0.0, zbp + film)
    P[:, 2] = zbp + (P[:, 2] + D) / D * (ztop - zbp)
    with open(pf, "w") as f:
        f.write(head + "(\n")
        f.writelines(f"({p[0]:.10g} {p[1]:.10g} {p[2]:.10g})\n" for p in P)
        f.write(")" + tail)

    # still water; dry columns below their bed, so that NHFOAM puts the film
    # on them (cells: x fastest, then y, then the layers)
    import ma2012
    zbc = cell_bed(ddx, dy, length)
    wet = -zbc > film
    ma2012._set_internal(os.path.join(case, "0", "eta"), ma2012._foam_list(
        np.tile(np.where(wet, 0.0, -10.0).ravel(), nz)))
    ma2012._set_internal(os.path.join(case, "0", "p_rgh"), ma2012._foam_list(
        np.tile(np.where(wet, 0.0, G * (zbc + film)).ravel(), nz)))
    with open(os.path.join(case, "params.txt"), "w") as f:
        f.write(f"model nhfoam\ndx {ddx:.10g}\ndy {dy:.10g}\nnx {nx}\nny {ny}\nnz {nz}\ndt {dt:g}\n"
                f"endTime {endTime:g}\ntStat {tStat:g}\nfilm {film:g}\nmanning {manning:g}\n")


def params(case):
    return {k: float(v) if re.match(r"^[-0-9.e+]+$", v) else v
            for k, v in (l.split() for l in open(os.path.join(case, "params.txt")))}


def lines(case):
    """{y: (x, depth, H, set-up)} along the gauge lines over tStat..end: H =
    sqrt(8) std(eta) (regular waves), set-up = mean(eta); dry gauges NaN."""
    import conical_island as ci
    pr = params(case)
    t, v = ci.read_nhfoam_gauges(case)
    root = os.path.join(case, "postProcessing", "gauges")
    fn = ci.gauge_file(case, sorted(os.listdir(root), key=float)[0])
    with ci.open_text(fn) as fh:
        pos = {l.split()[1]: [float(q) for q in l.split("(")[1].split(")")[0].split()]
               for l in fh if l.startswith("# G")}
    s = t >= pr["tStat"]
    out = {}
    for k, yl in enumerate(Y_LINES):
        names = sorted(n for n in v if n.startswith(f"G{k}_"))
        x = np.array([pos[n][0] for n in names])
        dep = -zb(x, pos[names[0]][1])
        H, su = np.full(len(x), np.nan), np.full(len(x), np.nan)
        for i, n in enumerate(names):
            e = v[n][s]
            if e.max() > -dep[i] + 2 * pr["film"]:
                H[i], su[i] = np.sqrt(8.0) * e.std(), e.mean()
        out[yl] = (x, dep, H, su)
    return out, (t[s][0], t[s][-1])


def means(case, time=None):
    """x and y of the columns and the mean depth-averaged velocity (U, V)
    and surface on them, from the last written time."""
    import longshore as ls
    pr = params(case)
    time = time or ls.latest_time(case)
    U = ls._read_field(os.path.join(case, time, "UMean"))
    e = ls._read_field(os.path.join(case, time, "etaMean"))
    nx, ny, nz = int(pr["nx"]), int(pr["ny"]), int(pr["nz"])
    U = U.reshape(nz, ny, nx, 3).mean(0)
    x = X0 + pr["dx"] * (np.arange(nx) + 0.5)
    y = pr["dy"] * (np.arange(ny) + 0.5)
    return x, y, U[..., 0], U[..., 1], e.reshape(nz, ny, nx)[0], float(time)


RUNS = {
    "haller_B": dict(endTime=1000.0),
}

if __name__ == "__main__":
    import sys
    os.makedirs(sys.argv[1], exist_ok=True)
    os.chdir(sys.argv[1])
    for name in sys.argv[2:] or RUNS:
        nhfoam(name, **RUNS[name])
        print("built", name)
