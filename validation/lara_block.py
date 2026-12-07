#!/usr/bin/env python3
"""A solitary wave at a porous block in a wave basin: the experiment of Lara
et al. (2012) as run with NHWAVE by Ma et al. (2014, section 5.2).

Basin 17.8 x 8.6 m, flat bed, 0.4 m of water.  A block of rubble (n = 0.51,
D50 = 15 mm) 0.5 m wide and 4.0 m long stands against the side wall y = 0,
its seaward face 10.5 m from the paddle, and reaches above the water.  The
solitary wave is 9 cm high.  Ma et al. used 890 x 430 columns of 2 cm and
ten layers (3.8 million cells, 352 CPU hours).  Here: columns of 5 cm and
four layers (245 000 cells), the exact solitary wave of solitary_exact.py
placed in the basin with its crest at x = 3 m (the paddle is not modelled),
walls on all sides, no bed friction, alpha = 200 and beta = 1.1.

The gauge positions are read from Fig. 3 of Ma et al. (2014), a raster
image: the circles were located by image processing and their centres lie
within 3 cm of a 0.5 m grid, which is taken as the layout.  The records
(measured and NHWAVE) are read from Figs. 4 and 5 by
digitize_ma2013_2014.py.  The time origin of the model is moved by one
shift that puts the crest at gauge 1 at the measured time.

    lara_block.py build <case> [dx] [nz]
    lara_block.py table <case> <data>
    lara_block.py plot <out> <case> <data>
"""
import os
import sys
import numpy as np
import make_case as mc
import structures

G = 9.81
D = 0.4
H = 0.09
LX, LY = 17.8, 8.6
BLOCK = dict(x=(10.5, 11.0), y=(0.0, 4.0), n=0.51, D50=0.015)
X0 = 3.0                       # crest of the solitary wave at t = 0

# gauges 1-15 (x from the paddle, y from the wall that holds the block).
# Gauge 15 is drawn at x = 9.5 m, beside gauges 3 and 4, but its measured
# crest (and the NHWAVE crest) arrives 0.64 s after theirs, 1.4 m further
# on at the speed of the wave: x = 11.0 m is used, and the drawn position
# is kept as gauge 16 (FIG3_G15).
GAUGES = [(5.0, 7.0), (5.0, 1.0), (9.5, 1.0), (9.5, 3.0), (10.0, 4.0),
          (11.0, 4.5), (11.5, 3.5), (12.5, 2.5), (12.0, 1.5), (11.5, 0.5),
          (13.0, 0.5), (13.5, 4.0), (15.0, 2.0), (12.5, 7.0), (11.0, 7.5)]
FIG3_G15 = (9.5, 7.5)


def build(case, dx=0.05, nz=4, dt=0.01, endTime=17.5, nproc=2, porous=True,
          turbulence=False, conv="Gauss limitedLinearV 1"):
    from solitary_exact import SolitaryWave
    import ma2012
    nx, ny = int(round(LX / dx)), int(round(LY / dx))
    mc.write(case, "system/blockMeshDict", "dictionary", f"""
convertToMeters 1;
vertices
(
    (0 0 {-D}) ({LX} 0 {-D}) ({LX} {LY} {-D}) (0 {LY} {-D})
    (0 0 0) ({LX} 0 0) ({LX} {LY} 0) (0 {LY} 0)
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
    gtxt = "\n".join(f"    G{k}    ({x:.3f} {y:.3f} 0);"
                     for k, (x, y) in enumerate(GAUGES + [FIG3_G15], 1))
    b = BLOCK
    por = f"""
porosity
{{
    block
    {{
        xRange    ({b['x'][0]:g} {b['x'][1]:g});
        yRange    ({b['y'][0]:g} {b['y'][1]:g});
        n         {b['n']:g};
        D50       {b['D50']:g};
        alpha     200;
        beta      1.1;
        period    1;
    }}
}}
""" if porous else ""
    mc.constant_files(case, nh_extra=f"""
gauges
{{
{gtxt}
}}
{por}""")
    mc.system_files(case, endTime=endTime, deltaT=dt, writeInterval=int(round(endTime / dt)),
                    nCorr=3, nNonOrth=0, pTol=1e-10, conv=conv)
    # binary and compressed, written at the end only (disk)
    cd = os.path.join(case, "system/controlDict")
    c = open(cd).read().replace("writeFormat     ascii;", "writeFormat     binary;")
    open(cd, "w").write(c.replace("writeCompression off;", "writeCompression on;"))
    walls = ("left", "right", "south", "north")
    mc.common_fields(case, walls=walls, empty=False)
    if turbulence:
        mc.rans_files(case, model="kEpsilon", k0=1e-6, omega0=1.0, walls=walls, empty=False,
                      noslip_bottom=False)
    if nproc > 1:
        mc.write(case, "system/decomposeParDict", "dictionary", f"""numberOfSubdomains {nproc};
method          structured;     // whole columns on one processor
structuredCoeffs
{{
    method      simple;
    patches     (bottom);
    simpleCoeffs
    {{
        n       ({nproc} 1 1);
    }}
}}
""")
        mc.allrun(case, """
runApplication blockMesh
runApplication decomposePar
runParallel NHFOAM
""")
    else:
        mc.allrun(case, "runApplication blockMesh\nrunApplication NHFOAM\n")

    # exact solitary wave on the cell centres (x fastest, then y, then z)
    sw = SolitaryWave(H, d=D)
    xc = (np.arange(nx) + 0.5) * dx
    eta1 = sw.eta(xc - X0)
    etaC, uC, pC = [], [], []
    for k in range(nz):
        zk = -D + (k + 0.5) / nz * (eta1 + D)
        u, w = sw.velocity(xc - X0, zk)
        p = 0.5 * (sw.c ** 2 - (u - sw.c) ** 2 - w ** 2)
        etaC.append(np.tile(eta1, ny))
        uC.append(np.tile(np.c_[u, w], (ny, 1)))
        pC.append(np.tile(p, ny))
    ma2012._set_internal(os.path.join(case, "0", "eta"), ma2012._foam_list(np.concatenate(etaC)))
    ma2012._set_internal(os.path.join(case, "0", "U"),
                         ma2012._foam_list([tuple(r) for r in np.concatenate(uC)], vector=True))
    ma2012._set_internal(os.path.join(case, "0", "p_rgh"), ma2012._foam_list(np.concatenate(pC)))
    return dict(nx=nx, ny=ny, c=sw.c)


def read_gauges(case):
    import conical_island as ci
    t, v = ci.read_nhfoam_gauges(case)
    return t, np.array([v[f"G{k}"] for k in range(1, 16)])


def load(data, k, kind):
    a = np.loadtxt(os.path.join(data, f"lara_g{k}_{kind}.txt"))
    return a[np.argsort(a[:, 0])]


def shift(case, data):
    """Time shift that puts the crest at gauge 1 at the measured time."""
    t, e = read_gauges(case)
    lab = load(data, 1, "lab")
    i = np.argmax(e[0])
    j = np.argmax(lab[:, 1])
    # parabolic peak of the model record
    if 0 < i < len(t) - 1:
        a, b, c = e[0, i - 1], e[0, i], e[0, i + 1]
        tp = t[i] + 0.5 * (a - c) / (a - 2 * b + c) * (t[1] - t[0])
    else:
        tp = t[i]
    return lab[j, 0] - tp


def stats(case, data, window=None):
    """rms differences to the measured record over the measured time span
    (or a window), per gauge, for NHFOAM and NHWAVE, and the crest heights."""
    t, e = read_gauges(case)
    ts = t + shift(case, data)
    out = []
    for k in range(1, 16):
        lab, nhw = load(data, k, "lab"), load(data, k, "nhwave")
        tl = lab[:, 0]
        m = (tl >= ts[0]) & (tl <= ts[-1]) & (tl >= nhw[0, 0]) & (tl <= nhw[-1, 0])
        if window:
            m &= (tl >= window[0]) & (tl <= window[1])
        dn = np.interp(tl[m], ts, e[k - 1]) - lab[m, 1]
        dw = np.interp(tl[m], nhw[:, 0], nhw[:, 1]) - lab[m, 1]
        out.append(dict(k=k, rms=float(np.sqrt(np.mean(dn ** 2))), rms_nhw=float(np.sqrt(np.mean(dw ** 2))),
                        peak=float(e[k - 1].max()), peak_lab=float(lab[:, 1].max()),
                        peak_nhw=float(nhw[:, 1].max())))
    return out


def table(case, data):
    print(f"time shift {shift(case, data):.3f} s")
    for w, name in ((None, "whole record"), ((0, 9.0), "first passage, t < 9 s")):
        print(name)
        s = stats(case, data, w)
        for r in s:
            print(f"  G{r['k']:<2d} rms {100 * r['rms']:.2f} cm (NHWAVE {100 * r['rms_nhw']:.2f})  "
                  f"crest {100 * r['peak']:.2f} cm (meas {100 * r['peak_lab']:.2f}, NHWAVE {100 * r['peak_nhw']:.2f})")
        print(f"  mean rms {100 * np.mean([r['rms'] for r in s]):.2f} cm (NHWAVE "
              f"{100 * np.mean([r['rms_nhw'] for r in s]):.2f}); NHFOAM closer at "
              f"{sum(r['rms'] < r['rms_nhw'] for r in s)} of 15")


def plot(out, case, data, case2=None, label2=None):
    import matplotlib.pyplot as plt
    from latex_style import use_latex, save
    use_latex()
    t, e = read_gauges(case)
    ts = t + shift(case, data)
    if case2:
        t2, e2 = read_gauges(case2)
        ts2 = t2 + shift(case2, data)
    fig, axs = plt.subplots(5, 3, figsize=(7.0, 7.6), sharex=True, sharey=True)
    for k, ax in enumerate(axs.T.ravel(), 1):
        lab, nhw = load(data, k, "lab"), load(data, k, "nhwave")
        ax.plot(lab[:, 0], 100 * lab[:, 1], "k", lw=0.8, label="measured")
        ax.plot(nhw[:, 0], 100 * nhw[:, 1], "--", color="0.5", lw=0.8, label="NHWAVE")
        ax.plot(ts, 100 * e[k - 1], color="C0", lw=1.0, label="NHFOAM")
        if case2:
            ax.plot(ts2, 100 * e2[k - 1], ":", color="C3", lw=1.0, label=label2)
        x, y = GAUGES[k - 1]
        ax.text(0.02, 0.92, f"{k}: ({x:g}, {y:g})", transform=ax.transAxes, fontsize=7, va="top")
        ax.set_xlim(0, 20)
        ax.set_ylim(-5, 11)
    for ax in axs[-1]:
        ax.set_xlabel(r"$t$ [s]")
    for ax in axs[:, 0]:
        ax.set_ylabel(r"$\eta$ [cm]")
    axs[0, 0].legend(fontsize=6, loc="upper right", frameon=False)
    fig.tight_layout(h_pad=0.2, w_pad=0.4)
    save(fig, out)


if __name__ == "__main__":
    if sys.argv[1] == "build":
        args = [float(a) for a in sys.argv[3:]]
        kw = {}
        if args:
            kw["dx"] = args[0]
        if len(args) > 1:
            kw["nz"] = int(args[1])
        print(build(sys.argv[2], **kw))
    elif sys.argv[1] == "table":
        table(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == "plot":
        plot(sys.argv[2], sys.argv[3], sys.argv[4], *(sys.argv[5:7]))
