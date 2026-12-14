"""The landslide benchmark of Enet & Grilli (2007) again (README 6.50):
the gauges interpolated between the columns, and NHFOAM against NHWAVE at
two resolutions.

    python3 landslide_resolution.py build <dir>
        the NHFOAM runs (make_case.enet_grilli_case, domain of 7 m with the
        wall at 0.2 m as in 6.29, gaugeInterpolation linear, no field
        writes); run each with its Allrun
    python3 landslide_resolution.py nhwave <BM2 example dir> <dir>
        inputs of NHWAVE (examples/landslide_benchmarks/BM2_enet_grilli of
        JimKirby/NHWAVE, the benchmark set-up of 5.5): run each folder with
        nhwave (two processors, PX = 2)
    python3 landslide_resolution.py table <dir> <nhwave dir> <lab dir>
    python3 landslide_resolution.py plot <dir> <nhwave dir> <lab dir> <out.png>

<lab dir> holds d61g1234.txt and d120g124.txt of the NTHMP benchmark.
The bottom condition of NHWAVE's pressure (bc0, bc2 in the table) was
changed in a copy of its pressure.F: the term rho D Delt2H of the bottom
row of the Poisson equation (rigid slides) was replaced by zero (bc0) or
by -rho D Dw_b/Dt, w_b = -h_t - u h_x - v h_y, from the values of two time
steps (bc2); the switch was an environment variable, NHW_BOTBC.
"""
import math
import os
import re
import sys
import numpy as np
import make_case as mc
import landslide_tail as lt

BRK = "\nbreaking\n{\n    model       hybrid;\n}\n"
BASE = dict(L=7.0, sponge=2.0)
# name: (arguments of enet_grilli_case, changes of fvSolution)
RUNS = {
    "n3": (dict(nLayers=3, endTime=4.0), None),
    "n5": (dict(nLayers=5, endTime=4.0, extra=BRK), None),
    "n10": (dict(nLayers=10, endTime=0.8), None),
    "a120": (dict(nLayers=5, endTime=0.8, a0=1.197), None),
    "flt": (dict(nLayers=5, endTime=0.8, conv="Gauss filteredLinear2V 0.2 0"), None),
    "beach": (dict(nLayers=5, endTime=0.8, xWall=-0.25, L=10.0, sponge=3.0,
                   conv="Gauss filteredLinear2V 0.2 0"), None),
    "geo": (dict(nLayers=3, endTime=0.8, thickness=0.0792, length=0.4089), None),
    "dt": (dict(nLayers=3, endTime=0.8, dt=0.0025), None),
    "d120": (dict(d=120, nLayers=5, endTime=4.0), None),
    "d120_3": (dict(d=120, nLayers=3, endTime=0.8), None),
    "d120_corr": (dict(d=120, nLayers=3, endTime=0.8), dict(nCorrectors=5, nNonOrthogonalCorrectors=4)),
    "d120_dx2": (dict(d=120, nLayers=3, endTime=0.8, dx=0.02), None),
    "d120_beach": (dict(d=120, nLayers=3, endTime=0.8, xWall=-0.25), None),
}
# NHWAVE: name: (changes of input.txt, gauges (x, y) in its frame, depth grid)
NW_STAT2 = [(0.651, 0.01), (1.569, 0.35), (2.029, 0.01), (2.019, 0.5)]
NW_STAT1 = [(0.651, 0.005), (1.569, 0.35), (2.029, 0.005), (2.019, 0.5)]
D120 = {"SlideX0": "0.863", "SlideUt": "2.03", "SlideA0": "1.17"}
FINE = {"Mglob": "500", "Nglob": "180", "DX": "0.01", "DY": "0.01", "SPONGE_ON": "T",
        "Sponge_East_Width": "1.0"}
NW = {
    "eg": ({}, NW_STAT2, None),
    "eg_dx1": (dict(FINE, TOTAL_TIME="3.2"), NW_STAT1, (500, 180, 0.01)),
    "geo": (dict(TOTAL_TIME="0.8", SlideT="0.0849", SlideL="0.3815"), NW_STAT2, None),
    "d120": (dict(D120, TOTAL_TIME="0.8"), [(0.863, 0.01)] + NW_STAT2[1:], None),
    "d120_dx1": (dict(D120, Mglob="400", Nglob="120", DX="0.01", DY="0.01", TOTAL_TIME="0.6"),
                 [(0.863, 0.005)] + NW_STAT1[1:], (400, 120, 0.01)),
}


def build(top):
    for name, (kw, sol) in RUNS.items():
        case = os.path.join(top, name)
        args = dict(BASE)
        args.update(kw)
        mc.enet_grilli_case(case, **args)
        nh = os.path.join(case, "constant/NHFOAMProperties")
        txt = open(nh).read()
        open(nh, "w").write(txt.replace("\ngauges\n", "\ngaugeInterpolation  linear;\n\ngauges\n", 1))
        cd = os.path.join(case, "system/controlDict")
        txt = open(cd).read()
        open(cd, "w").write(re.sub(r"\nwriteInterval\s+[^;]+;", "\nwriteInterval   100000;", txt))
        if sol:
            fs = os.path.join(case, "system/fvSolution")
            txt = open(fs).read()
            for k, v in sol.items():
                txt = re.sub(rf"{k}\s+\d+;", f"{k}    {v};", txt)
            open(fs, "w").write(txt)


def nhwave(example, top):
    src = open(os.path.join(example, "input.txt")).read()
    for name, (chg, stat, grid) in NW.items():
        case = os.path.join(top, name)
        os.makedirs(os.path.join(case, "results"), exist_ok=True)
        txt = src
        # as the runs of 5.5: two processors, no field output, four gauges
        for k, v in dict(dict(PX="2", PLOT_INTV="1000.0", SCREEN_INTV="0.1", NSTAT="4"), **chg).items():
            txt, n = re.subn(rf"\n{k}\s*=\s*[^\n]*", f"\n{k} = {v}", txt)
            assert n == 1, (name, k)
        open(os.path.join(case, "input.txt"), "w").write(txt)
        with open(os.path.join(case, "stat.txt"), "w") as f:
            f.writelines(f"{x:.4f} {y:.4f} 0.0\n" for x, y in stat)
        if grid is None:
            # the example's bathymetry (dx = 2 cm)
            with open(os.path.join(example, "depth.txt")) as fi, \
                    open(os.path.join(case, "depth.txt"), "w") as fo:
                fo.write(fi.read())
        else:
            # the same plane slope (shoreline at x = 0.1 m) on the finer grid
            M, N, dx = grid
            t = math.tan(math.radians(15))
            with open(os.path.join(case, "depth.txt"), "w") as f:
                for _ in range(N):
                    f.write(" ".join(f"{min(((i + 0.5) * dx - 0.1) * t, 1.5):.5f}"
                                     for i in range(M)) + "\n")


def g1(t, e, tmax=0.8):
    m = t < tmax
    j = int(np.argmin(np.where(m, e, np.inf)))
    return e[j], t[j]


def lab(labdir, d):
    L = lt.load_lab(os.path.join(labdir, {61: "d61g1234.txt", 120: "d120g124.txt"}[d]))
    return L["t"], {g: lt.smooth(L[g + "ave"], 5 if g == "g1" else 25)
                    for g in ("g1", "g2", "g3", "g4") if g + "ave" in L}


def table(top, nwtop, labdir):
    print("first trough at g1 [mm] and when [s]; the first three crests at g2 and g3 [mm]")
    for d, names in ((61, ["n3", "n5", "n10", "a120", "flt", "beach", "geo", "dt"]),
                     (120, ["d120", "d120_3", "d120_corr", "d120_dx2", "d120_beach"])):
        t, E = lab(labdir, d)
        tr, tt = g1(t, E["g1"])
        print(f"d = {d} mm, measured: g1 {tr:.2f} at {tt:.3f}; g2 "
              + ", ".join(f"{v:.1f}" for v, _ in lt.crests(t, E["g2"], tmax=3.15)))
        for n in names:
            case = os.path.join(top, n)
            if not os.path.exists(os.path.join(case, "postProcessing")):
                continue
            t, E = lt.model(case)
            tr, tt = g1(t, E["g1"])
            row = f"  NHFOAM {n:10s} g1 {tr:.2f} at {tt:.3f}"
            if t[-1] > 3.1:
                for g in ("g2", "g3"):
                    row += f"; {g} " + ", ".join(f"{v:.1f}" for v, _ in lt.crests(t, E[g], tmax=3.95))
            print(row)
        for n in (["eg", "eg_dx1", "geo"] if d == 61 else ["d120", "d120_dx1"]):
            case = os.path.join(nwtop, n)
            if not os.path.exists(os.path.join(case, "results", "probe_0001")):
                continue
            t, E = lt.model(case)
            tr, tt = g1(t, E["g1"], min(0.8, t[-1]))
            row = f"  NHWAVE {n:10s} g1 {tr:.2f} at {tt:.3f}"
            if t[-1] > 3.1:
                for g in ("g2", "g3"):
                    row += f"; {g} " + ", ".join(f"{v:.1f}" for v, _ in lt.crests(t, E[g], tmax=min(3.95, t[-1] - 0.05)))
            print(row)


def plot(top, nwtop, labdir, out):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    red, blue = "#c0392b", "#1f5fa8"
    fig, ax = plt.subplots(1, 3, figsize=(13.5, 3.9))
    panels = (
        (ax[0], 61, "g1", (0, 1.2), (-17, 13), "(a) gauge 1, $d$ = 61 mm",
         [(os.path.join(top, "n3"), "NHFOAM, 3 layers", red, "--"),
          (os.path.join(top, "n5"), "NHFOAM, 5 layers", red, "-"),
          (os.path.join(nwtop, "eg"), "NHWAVE, $\\Delta x$ = 2 cm", blue, "--"),
          (os.path.join(nwtop, "eg_dx1"), "NHWAVE, $\\Delta x$ = 1 cm", blue, "-")], "upper left"),
        (ax[1], 120, "g1", (0, 1.2), (-8, 6.5), "(b) gauge 1, $d$ = 120 mm",
         [(os.path.join(top, "d120_3"), "NHFOAM, 3 layers", red, "--"),
          (os.path.join(top, "d120"), "NHFOAM, 5 layers", red, "-"),
          (os.path.join(nwtop, "d120"), "NHWAVE, $\\Delta x$ = 2 cm", blue, "--"),
          (os.path.join(nwtop, "d120_dx1"), "NHWAVE, $\\Delta x$ = 1 cm", blue, "-")], "upper left"),
        (ax[2], 61, "g2", (1.0, 3.2), (-26, 20), "(c) gauge 2, $d$ = 61 mm",
         [(os.path.join(top, "n3"), "NHFOAM, 3 layers", red, "--"),
          (os.path.join(top, "n5"), "NHFOAM, 5 layers", red, "-"),
          (os.path.join(nwtop, "eg"), "NHWAVE, $\\Delta x$ = 2 cm", blue, "--"),
          (os.path.join(nwtop, "eg_dx1"), "NHWAVE, $\\Delta x$ = 1 cm", blue, "-")], "lower left"),
    )
    for A, d, g, xl, yl, title, runs, loc in panels:
        t, E = lab(labdir, d)
        A.plot(t, E[g], "k-", lw=1.6, label="measured")
        for case, label, col, ls in runs:
            tt, M = lt.model(case)
            A.plot(tt, M[g], color=col, ls=ls, lw=1.2, label=label)
        A.set_xlim(*xl)
        A.set_ylim(*yl)
        A.grid(alpha=0.3)
        A.set_xlabel("$t$ [s]")
        A.set_title(title)
        A.legend(fontsize=7, loc=loc)
    ax[0].set_ylabel("$\\eta$ [mm]")
    fig.tight_layout()
    save(fig, out)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "build":
        build(sys.argv[2])
    elif cmd == "nhwave":
        nhwave(sys.argv[2], sys.argv[3])
    elif cmd == "table":
        table(sys.argv[2], sys.argv[3], sys.argv[4])
    elif cmd == "plot":
        plot(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5])
