#!/usr/bin/env python3
"""The granular slide of Grilli et al. (2017), Test 17, with NHFOAM driven
by the slide of another model (bottomMotion { type file; }, README 6.51).

The flume of the experiment (as in the sedInterFoam runs of the landslide
chapter): a 35 deg slope z = 0.756 - 0.7 x (bed height above the flume
bottom, x along the flume) down to the bottom at x = 1.08 m, still water
0.330 m deep, a wall at x = 6 m and wave gauges WG1 to WG4 at x = 1.4,
2.4, 3.4 and 4.4 m. NHFOAM takes z from the still water level, so its bed
lies at z = 0.426 - 0.7 x on the slope; the beach is kept dry above the
water with wetting and drying from x = 0.5 m. The slide is the bed
displacement of a folder written by slide_from_sedinterfoam.py (its
vertical thickness above the slope and the bottom).

The measured records (digitized, time [s], elevation [mm]) start when the
gate is fully withdrawn; the sedInterFoam runs released the slide 0.3 s
earlier in their time, so the records of NHFOAM are shown 0.3 s later than
the time of the slide files, as those of sedInterFoam.

usage: grilli2017.py build <case> <slide folder> [nLayers] [dx]
       grilli2017.py wedge <slide folder>
           a rigid copy of the initial wedge sliding down the slope (a test
           of the set-up, not a model of the slide)
       grilli2017.py plot <out.png> <data folder> <case> [<case> ...]
           data folder: Grilli_replot (Experiments/, Digitized/)
"""
import os
import shutil
import sys
import numpy as np
import make_case as mc
from bed_file import write_bed

H = 0.330                       # still water depth
GAUGES = {"WG1": 1.4, "WG2": 2.4, "WG3": 3.4, "WG4": 4.4}
SHIFT = 0.3                     # time of the measured records = slide time + SHIFT


def slope_z(x):
    """Rigid bed above the flume bottom (the coordinates of the sedInterFoam
    case)."""
    return np.maximum(0.756 - 0.7 * np.asarray(x, float), 0.0)


def build(case, slide, nz=5, dx=0.01, dt=0.002, endTime=4.5, xBeach=0.5, L=6.0, film=0.002):
    xs = [xBeach, 1.08, L]
    hs = [H - float(slope_z(xBeach)), H, H]
    xs, hs, ztop = mc.beach_profile(xs, hs, film, dx=dx)
    gtxt = "\n".join(f"    {n}    ({x:g} 0 0);" for n, x in GAUGES.items())
    mc.constant_files(case, nh_extra=f"""
gauges
{{
{gtxt}
}}

wettingDrying
{{
    minDepth    {film:g};
}}

bottomMotion
{{
    type        file;
    directory   "constant/bottomMotion";
    timeInterpolation  pchip;
}}
""")
    nsteps = int(round(endTime / dt))
    mc.system_files(case, endTime=endTime, deltaT=dt, writeInterval=max(1, nsteps // 9), nCorr=3,
                    nNonOrth=1, pTol=1e-10, libs=True)
    mc.blockmesh_profile(case, xs, hs, dx, dx, nz, ztop=ztop)
    mc.common_fields(case)
    p = os.path.join(case, "0/U")
    txt = open(p).read()
    old = "    bottom\n    {\n        type            slip;\n    }"
    assert old in txt
    open(p, "w").write(txt.replace(old, "    bottom\n    {\n        type            nhMovingSlipVelocity;\n"
                                        "        value           uniform (0 0 0);\n    }"))
    dst = os.path.join(case, "constant", "bottomMotion")
    shutil.rmtree(dst, ignore_errors=True)
    shutil.copytree(slide, dst)
    mc.allrun(case, """
    runApplication blockMesh
    runApplication NHFOAM
    """)


def wedge(folder, a=1.5, tEnd=0.6, dtr=0.02, dxr=0.005):
    """The initial wedge of the experiment (0.1 m high at the gate, x = 0.8
    m, its top horizontal, 4 cm below the still water) moved rigidly down
    the slope with s = a t^2 / 2 until tEnd, then at rest."""
    x = np.round(np.arange(0.55, 1.2 + 1e-9, dxr), 6)
    times = np.round(np.arange(0, tEnd + 1e-9, dtr), 6)
    c = np.cos(np.radians(35.0))
    recs = []
    for t in times:
        xs = x - 0.5 * a * t * t * c                 # back to the initial position
        recs.append(np.where((xs >= (0.756 - 0.296) / 0.7) & (xs <= 0.8), 0.7 * xs - 0.46, 0.0))
    write_bed(folder, x, times, recs)


def read_csv(path):
    d = np.loadtxt(path, delimiter=",", skiprows=1)
    return d[np.argsort(d[:, 0])]


def plot(out, data, cases):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(4, 1, figsize=(6.4, 6.4), sharex=True)
    cols = ["#c0392b", "#1f5fa8", "#2e8b57", "#7f8c8d"]
    for j, (n, x) in enumerate(GAUGES.items()):
        ax = axs[j]
        e = read_csv(os.path.join(data, "Experiments", f"Grilli2017_{n}.csv"))
        ax.plot(e[:, 0], e[:, 1], "o", ms=2.5, mfc="none", color="k", lw=0.5, label="measured")
        s = read_csv(os.path.join(data, "Digitized", f"sedInterFoam_{n}.csv"))
        ax.plot(s[:, 0], s[:, 1], color="#e0a030", lw=1.0, ls="--", label="sedInterFoam")
        for k, case in enumerate(cases):
            d = np.loadtxt(os.path.join(case, "postProcessing", "gauges", "0", "eta.dat"), comments="#")
            ax.plot(d[:, 0] + SHIFT, 1000 * d[:, 1 + j], color=cols[k % len(cols)], lw=0.9,
                    label=f"NHFOAM, {os.path.basename(os.path.normpath(case))}")
        ax.set_ylabel(r"$\eta$ [mm]")
        ax.set_title(f"{n}, $x = {x:g}$ m", fontsize=8, loc="left", pad=2)
        ax.grid(alpha=0.3)
    axs[0].legend(frameon=False, fontsize=7, ncol=2)
    axs[-1].set_xlabel(r"$t$ [s]")
    axs[-1].set_xlim(0, 5)
    fig.tight_layout()
    save(fig, out)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "build":
        build(sys.argv[2], sys.argv[3], *[int(sys.argv[4])] if len(sys.argv) > 4 else [],
              **({"dx": float(sys.argv[5])} if len(sys.argv) > 5 else {}))
    elif cmd == "wedge":
        wedge(sys.argv[2])
    elif cmd == "plot":
        plot(sys.argv[2], sys.argv[3], sys.argv[4:])
