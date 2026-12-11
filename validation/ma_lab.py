#!/usr/bin/env python3
"""Vegetation and porous structures against the laboratory tests of the
NHWAVE papers, with the measurements and the NHWAVE results read from their
figures (digitize_ma2013_2014.py; directory $MA_DATA).

Ma et al. (2013), vegetation:
    dubi_<case>     random waves over 9.3 m of artificial kelp on a flat bed
                    (Dubi & Torum 1997; six cases of Table 1)
    lovas_<run>[_nokelp]  random waves breaking on a 1:30 slope with and
                    without kelp (Lovas & Torum 2001; three runs)
Ma et al. (2014), porous structures:
    liu25, liu35    dam break through a dam of crushed rock (Liu et al. 1999)
    hieu            regular waves breaking over a submerged rubble breakwater
                    (Hieu & Tanimoto 2006)

The canopies take the drag coefficients of the paper and its form of the
drag (on the vertical velocity as well).  Not run: the open-channel flow
through stems (needs the k-epsilon closure with canopy terms), the 3D
solitary wave of Lara et al. (2012) (3.8 million cells) and the solitary
wave over a block of spheres of Wu & Hsiao (2013) (velocities in a vortex).

usage: ma_lab.py build <dir>
       ma_lab.py plot_vegetation <out.png> <dir>
       ma_lab.py plot_porous <out.png> <dir>
"""
import os
import sys
import math
import numpy as np
import swash_flumes as sf
import wetdry
import structures

G = 9.81
DATA = os.environ.get("MA_DATA", "/home/claude/data_ma")
# Table 1 of Ma et al. (2013): H_rms at the start of the canopy, T_p, depth, C_D
DUBI = {
    "IR5WD63": (0.114, 1.58, 0.6, 0.30),
    "IR8WD57": (0.150, 2.53, 0.5, 0.12),
    "IR12WD44": (0.084, 3.79, 0.4, 0.18),
    "IR7WD68": (0.131, 2.21, 0.6, 0.18),
    "IR6WD75": (0.161, 1.89, 0.7, 0.17),
    "IR8WD104": (0.187, 2.53, 1.0, 0.10),
}
KELP = dict(hv=0.2, bv=0.025, N=1200.0)
DUBI_X0, DUBI_LV = 8.0, 9.3              # start and length of the canopy
# Fig. 11: H_m0 offshore, T_p, C_D
LOVAS = {"1": (0.125, 3.5, 0.15), "2": (0.22, 2.5, 0.20), "3": (0.20, 3.5, 0.12)}
LIU = {"liu25": (0.25, 0.025, [0.2 * k for k in range(12)]),
       "liu35": (0.35, 0.022, [0.0, 0.35, 0.75, 1.15, 1.55, 1.95])}
HIEU = dict(h=0.376, H=0.092, T=1.6, n=0.45, D50=0.025, x0=-9.0, x1=7.3, sponge=6.0,
            gauges=[-1.90, -0.60, -0.10, 0.75, 1.44, 2.04])


def load(name):
    return np.loadtxt(os.path.join(DATA, name), ndmin=2)


def kelp(x0, x1, Cd, vertical=True):
    return f"""
vegetation
{{
    kelp
    {{
        xRange    ({x0:g} {x1:g});
        height    {KELP['hv']:g};
        density   {KELP['N']:g};
        diameter  {KELP['bv']:g};
        Cd        {Cd:g};
        vertical  {'yes' if vertical else 'no'};
    }}
}}
"""


def irregular(Hs, Tp, n=600, seed=1):
    return f"""theory      irregular;
        Hs          {Hs:g};
        Tp          {Tp:g};
        gamma       3.3;
        nFrequencies {n};
        seed        {seed};
        rampTime    {2 * Tp:g};"""


def dubi(case, name, nz=6, dx=0.04, dt=0.01, periods=(30, 150), factor=1.0, Cd=None, vertical=True,
         brk="default", conv="Gauss localBlended filteredLinear2V 0.2 0 limitedLinearV 1"):
    """Flat flume: 8 m in front of the canopy, the canopy, 3 m behind it and
    a sponge.  factor scales the incident height."""
    Hrms, Tp, h, cd = DUBI[name]
    Cd = cd if Cd is None else Cd
    L, sponge = DUBI_X0 + DUBI_LV + 3.0, 4 * math.sqrt(G * h) * Tp / 2
    zones = f"""    outlet
    {{
        type        sponge;
        relaxEta    false;
        start       ({L:g} 0 0);
        end         ({L + sponge:g} 0 0);
        sigmaMax    3;
        exponent    2;
    }}
"""
    xs = np.arange(0.0, L + sponge + dx / 2, dx)
    sf.flume(case, xs, np.full(len(xs), h), irregular(factor * math.sqrt(2) * Hrms, Tp), h, nz=nz, dx=dx, dt=dt,
             endTime=sum(periods) * Tp, tStat=periods[0] * Tp, film=0.005, brk=brk, stations=[],
             gauge_dx=0.2, zones=zones, conv=conv,
             nh_extra=kelp(DUBI_X0, DUBI_X0 + DUBI_LV, Cd, vertical),
             meta=f"test dubi {name}\nTp {Tp:g}\nHm0 {math.sqrt(2) * Hrms:g}\n")


def lovas(case, run, with_kelp=True, nz=4, dx=0.05, dt=0.01, periods=(30, 150), factor=1.0, brk="default"):
    Hm0, Tp, Cd = LOVAS[run]
    bed = load("lovas_bed.txt")
    top = load("lovas_canopy.txt")
    xs = np.arange(0.0, 21.0 + dx / 2, dx)
    z = np.interp(xs, bed[:, 0], bed[:, 1])
    # the beach is carried on above the still water with its last slope
    m = (bed[-8, 1] - bed[-40, 1]) / (bed[-8, 0] - bed[-40, 0])
    i = xs > bed[-8, 0]
    z[i] = bed[-8, 1] + m * (xs[i] - bed[-8, 0])
    extra = kelp(top[:, 0].min(), top[:, 0].max(), Cd) if with_kelp else ""
    sf.flume(case, xs, -z, irregular(factor * Hm0, Tp), -z[0], nz=nz, dx=dx, dt=dt,
             endTime=sum(periods) * Tp, tStat=periods[0] * Tp, film=0.005, brk=brk, stations=[],
             gauge_dx=0.25, nh_extra=extra, meta=f"test lovas {run}\nTp {Tp:g}\nHm0 {Hm0:g}\n")


def liu(case, name, dx=0.005, nz=10, dt=0.0005, alpha=200.0, beta=1.1, hydrostatic=False):
    h0, hR, times = LIU[name]
    wetdry.dambreak(case, h0=h0, L=0.892, x0=0.28, dx=dx, nz=nz, dt=dt, tend=max(times) + 0.05, hR=hR,
                    hydrostatic=hydrostatic, writeEvery=1.0)
    ts = " ".join(f"{max(t, dt):g}" for t in times)
    structures.append(case, f"""
porosity
{{
    dam
    {{
        xRange    (0.30 0.59);
        n         0.49;
        D50       0.0159;
        alpha     {alpha:g};
        beta      {beta:g};
        period    1;
    }}
}}
surfaceSnapshots ({ts});
""")


def hieu(case, nz=5, dx=0.02, dt=0.004, endTime=40.0, tStat=24.0, brk="default", porous=True,
         gauge_dx=0.05, nh_more=""):
    p = HIEU
    bw = load("hieu_breakwater.txt")
    bw = bw[np.argsort(bw[:, 0])]
    prof = " ".join(f"({x:.4f} {z:.4f})" for x, z in bw)
    extra = f"""
porosity
{{
    breakwater
    {{
        profile   ({prof});
        n         {p['n']:g};
        D50       {p['D50']:g};
        alpha     200;
        beta      1.1;
        period    {p['T']:g};
    }}
}}
""" if porous else ""
    from stream_function import fenton, foam_entries
    wave = (foam_entries(fenton(p["H"], p["T"], p["h"], N=16), indent="        ").strip()
            + f"\n        rampTime    {2 * p['T']:g};")
    L = p["x1"] - p["x0"]
    zones = f"""    outlet
    {{
        type        sponge;
        relaxEta    false;
        start       ({L:g} 0 0);
        end         ({L + p['sponge']:g} 0 0);
        sigmaMax    3;
        exponent    2;
    }}
"""
    xs = np.arange(0.0, L + p["sponge"] + dx / 2, dx)
    # the flume starts at x0: the regions are given in flume coordinates
    extra = extra.replace(prof, " ".join(f"({x - p['x0']:.4f} {z:.4f})" for x, z in bw))
    sf.flume(case, xs, np.full(len(xs), p["h"]), wave, p["h"], nz=nz, dx=dx, dt=dt, endTime=endTime,
             tStat=tStat, film=0.005, brk=brk, stations=[], gauge_dx=gauge_dx, zones=zones,
             nh_extra=extra + nh_more,
             meta=f"test hieu\nTp {p['T']:g}\nHm0 {p['H']:g}\n")


# -------------------------------------------------------------------------
def gauges(case):
    import conical_island as ci
    t, v = ci.read_nhfoam_gauges(case)
    root = os.path.join(case, "postProcessing", "gauges")
    fn = os.path.join(root, sorted(os.listdir(root), key=float)[0], "eta.dat")
    if not os.path.exists(fn):
        fn += ".gz"
    with ci.open_text(fn) as fh:
        pos = {l.split()[1]: float(l.split("(")[1].split()[0]) for l in fh if l.startswith("# G")}
    names = sorted(pos, key=pos.get)
    return t, np.array([pos[n] for n in names]), np.array([v[n] for n in names])


def sigma(case):
    """x and the standard deviation of the surface over tStat..end."""
    pr = sf.params(case)
    t, x, e = gauges(case)
    s = t >= pr["tStat"]
    return x, e[:, s].std(axis=1), e[:, s].mean(axis=1)


def rms_error(x, y, xl, yl):
    d = np.interp(xl, x, y) - yl
    return float(np.sqrt(np.mean(d * d))), float(np.mean(d))


def plot_vegetation(out, root):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(3, 3, figsize=(12.6, 8.4))
    print("Dubi & Torum: rms and mean difference to the measured H_rms [mm]; H_rms at the last gauge over the first")
    for a, name in zip(ax[:2].ravel(), DUBI):
        lab, nhw = load(f"dubi_{name}_lab.txt"), load(f"dubi_{name}_nhwave.txt")
        a.plot(lab[:, 0], lab[:, 1], "ko", mfc="none", ms=5, label="measured")
        a.plot(nhw[:, 0], nhw[:, 1], "C0--", label="NHWAVE (Ma et al. 2013)")
        line = f"  {name:9s} NHWAVE {1000 * rms_error(nhw[:, 0], nhw[:, 1], lab[:, 0], lab[:, 1])[0]:5.1f}"
        for tag, style, lbl in (("", "C3-", "NHFOAM"), ("_h", "C2:", "NHFOAM, horizontal drag")):
            c = os.path.join(root, f"dubi_{name}{tag}")
            if not os.path.isdir(c):
                continue
            x, s, _ = sigma(c)
            x, H = x - DUBI_X0, 2 * math.sqrt(2) * s
            m = (x >= 0) & (x <= 9.3)
            a.plot(x[m], H[m], style, label=lbl)
            r, b = rms_error(x, H, lab[:, 0], lab[:, 1])
            line += (f" | {lbl}: {1000 * r:5.1f} ({1000 * b:+5.1f}), H(0) {np.interp(0, x, H):.3f}, "
                     f"ratio {np.interp(lab[-1, 0], x, H) / np.interp(lab[0, 0], x, H):.3f} "
                     f"(lab {lab[-1, 1] / lab[0, 1]:.3f}, NHWAVE "
                     f"{np.interp(lab[-1, 0], nhw[:, 0], nhw[:, 1]) / np.interp(lab[0, 0], nhw[:, 0], nhw[:, 1]):.3f})")
        print(line)
        Hrms, Tp, h, Cd = DUBI[name]
        a.set_title(f"{name}: $h = {h:g}$ m, $T_p = {Tp:g}$ s, $C_D = {Cd:g}$", fontsize=8)
        a.set_ylim(0, 1.25 * max(lab[:, 1].max(), nhw[:, 1].max()))
        a.set_ylabel(r"$H_{rms}$ [m]")
    ax[0, 0].legend(fontsize=7, loc="lower left")
    print("Lovas & Torum: rms and mean difference to the measured H_m0 [mm]")
    for a, run in zip(ax[2], LOVAS):
        for kind, col in (("kelp", "C3"), ("nokelp", "C0")):
            fl = os.path.join(DATA, f"lovas_{run}_{kind}_lab.txt")
            if not os.path.isfile(fl):
                continue
            lab, nhw = load(f"lovas_{run}_{kind}_lab.txt"), load(f"lovas_{run}_{kind}_nhwave.txt")
            a.plot(lab[:, 0], lab[:, 1], "o" if kind == "kelp" else "+", color="k", mfc="none", ms=5,
                   label=f"measured, {'kelp' if kind == 'kelp' else 'no kelp'}")
            a.plot(nhw[:, 0], nhw[:, 1], "--", color=col, lw=1, label="NHWAVE" if kind == "kelp" else None)
            line = (f"  run {run} {kind:6s} NHWAVE {1000 * rms_error(nhw[:, 0], nhw[:, 1], lab[:, 0], lab[:, 1])[0]:5.1f}")
            c = os.path.join(root, f"lovas_{run}" + ("" if kind == "kelp" else "_nokelp"))
            if os.path.isdir(c):
                x, s, _ = sigma(c)
                a.plot(x, 4 * s, "-", color=col, label="NHFOAM" if kind == "kelp" else None)
                r, b = rms_error(x, 4 * s, lab[:, 0], lab[:, 1])
                line += f" | NHFOAM {1000 * r:5.1f} ({1000 * b:+5.1f}), H at 1.2 m {np.interp(1.2, x, 4 * s):.3f} (lab {lab[0, 1]:.3f})"
            print(line)
        Hm0, Tp, Cd = LOVAS[run]
        a.set_title(f"slope, $H_{{m0}} = {Hm0:g}$ m, $T_p = {Tp:g}$ s, $C_D = {Cd:g}$", fontsize=8)
        a.set_xlim(0, 20)
        a.set_ylim(0, 0.27)
        a.set_xlabel(r"$x$ [m]")
        a.set_ylabel(r"$H_{m0}$ [m]")
    ax[2, 0].legend(fontsize=7, loc="lower left")
    for a in ax.ravel():
        a.grid(alpha=0.3)
    for a in ax[1]:
        a.set_xlabel(r"$x$ from the start of the canopy [m]")
    fig.tight_layout()
    save(fig, out)


def liu_profiles(case, name):
    sdir = os.path.join(case, "postProcessing", "surface")
    out = {}
    for n in os.listdir(sdir):
        s = np.loadtxt(os.path.join(sdir, n))
        out[float(n[:-4])] = (s[:, 0], s[:, 3] - s[:, 2].min())
    ts = sorted(out)
    return [out[ts[int(np.argmin(np.abs(np.array(ts) - t)))]] for t in LIU[name][2]]


def plot_porous(out, root):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(12.6, 10.5))
    gs = fig.add_gridspec(5, 6)
    print("Liu et al.: rms difference to the measured surface [mm], frame by frame (NHWAVE in brackets)")
    frames = [("liu25", k) for k in (1, 2, 3, 5, 7, 9, 11)] + [("liu35", k) for k in (1, 2, 3, 4, 5)]
    stats = {}
    for name in LIU:
        c = os.path.join(root, name)
        if not os.path.isdir(c):
            continue
        prof = liu_profiles(c, name)
        for k, t in enumerate(LIU[name][2]):
            if k == 0:
                continue
            lab = load(f"{name}_{k}_lab.txt")
            nhw = load(f"{name}_{k}_nhwave.txt")
            x, e = prof[k]
            stats[(name, k)] = (rms_error(x, e, lab[:, 0], lab[:, 1])[0], rms_error(nhw[:, 0], nhw[:, 1], lab[:, 0], lab[:, 1])[0])
        v = [stats[(name, k)] for k in range(1, len(LIU[name][2]))]
        print(f"  {name}: " + " ".join(f"{1000 * a:.0f} ({1000 * b:.0f})" for a, b in v)
              + f"; mean {1000 * np.mean([a for a, b in v]):.1f} ({1000 * np.mean([b for a, b in v]):.1f})")
    for i, (name, k) in enumerate(frames):
        a = fig.add_subplot(gs[i // 6, i % 6])
        c = os.path.join(root, name)
        lab, nhw = load(f"{name}_{k}_lab.txt"), load(f"{name}_{k}_nhwave.txt")
        a.axvspan(0.30, 0.59, color="0.88")
        a.plot(lab[:, 0], lab[:, 1], "ko", mfc="none", ms=2.5, label="measured")
        a.plot(nhw[:, 0], nhw[:, 1], "C0--", lw=1, label="NHWAVE")
        if os.path.isdir(c):
            x, e = liu_profiles(c, name)[k]
            a.plot(x, e, "C3-", lw=1, label="NHFOAM")
        a.set_title(f"$h_0 = {LIU[name][0]:g}$ m, $t = {LIU[name][2][k]:g}$ s", fontsize=7)
        a.set_xlim(0, 0.892)
        a.set_ylim(0, 0.4)
        a.tick_params(labelsize=6)
        if i == 0:
            a.legend(fontsize=6)
    # Hieu & Tanimoto
    p = HIEU
    c = os.path.join(root, "hieu")
    if os.path.isdir(c):
        t, x, e = gauges(c)
        x = x + p["x0"]
        pr = sf.params(c)
        # the time origin of the paper is not known: one shift for all
        # gauges, from the first gauge
        lab1 = load("hieu_g1_lab.txt")
        e1 = e[int(np.argmin(np.abs(x - p["gauges"][0])))]
        shifts = np.arange(0, p["T"], 0.01)
        tb = pr["tStat"] + 2 * p["T"]
        err = [np.sqrt(np.mean((np.interp(lab1[:, 0] - lab1[0, 0] + tb + s, t, e1) - lab1[:, 1]) ** 2)) for s in shifts]
        sh = shifts[int(np.argmin(err))]
        print("Hieu & Tanimoto: rms difference to the measured elevation [mm] at the six gauges (NHWAVE in brackets)")
        line = "  "
        for k, xg in enumerate(p["gauges"], 1):
            a = fig.add_subplot(gs[2 + (k - 1) // 3, 2 * ((k - 1) % 3): 2 * ((k - 1) % 3) + 2])
            lab, nhw = load(f"hieu_g{k}_lab.txt"), load(f"hieu_g{k}_nhwave.txt")
            eg = e[int(np.argmin(np.abs(x - xg)))]
            tm = lab[:, 0] - lab1[0, 0] + tb + sh
            a.plot(lab[:, 0], lab[:, 1], "ko", mfc="none", ms=2.5, label="measured")
            a.plot(nhw[:, 0], nhw[:, 1], "C0--", lw=1, label="NHWAVE")
            tt = np.linspace(lab[0, 0], lab[-1, 0], 400)
            a.plot(tt, np.interp(tt - lab1[0, 0] + tb + sh, t, eg), "C3-", lw=1, label="NHFOAM")
            r = np.sqrt(np.mean((np.interp(tm, t, eg) - lab[:, 1]) ** 2))
            rn = rms_error(nhw[:, 0], nhw[:, 1], lab[:, 0], lab[:, 1])[0]
            own = [np.sqrt(np.mean((np.interp(lab[:, 0] - lab1[0, 0] + tb + q, t, eg) - lab[:, 1]) ** 2)) for q in shifts]
            dq = (shifts[int(np.argmin(own))] - sh + p["T"] / 2) % p["T"] - p["T"] / 2
            line += f"x {xg:+.2f}: {1000 * r:.1f} ({1000 * rn:.1f}; own shift {dq:+.2f} s: {1000 * min(own):.1f})  "
            a.set_title(f"$x = {xg:g}$ m", fontsize=7)
            a.set_ylim(-0.1, 0.1)
            a.tick_params(labelsize=6)
            a.set_ylabel(r"$\eta$ [m]", fontsize=7)
            if k > 3:
                a.set_xlabel(r"$t$ [s]", fontsize=7)
        print(line)
        # wave heights
        a = fig.add_subplot(gs[4, :])
        k0 = 2 * math.pi / p["T"]
        kk = k0 * k0 / G
        for _ in range(100):
            kk = k0 * k0 / (G * math.tanh(kk * p["h"]))
        Lw = 2 * math.pi / kk
        s = (t >= pr["tStat"]) & (t < pr["tStat"] + round((t[-1] - pr["tStat"]) / p["T"] - 0.5) * p["T"])
        nper = int(round((t[s][-1] - t[s][0]) / p["T"]))
        idx = np.array_split(np.where(s)[0], nper)
        H = np.mean([e[:, i].max(axis=1) - e[:, i].min(axis=1) for i in idx], axis=0)
        lab, nhw = load("hieu_height_lab.txt"), load("hieu_height_nhwave.txt")
        a.plot(lab[:, 0], lab[:, 1], "ko", mfc="none", ms=4, label="measured")
        a.plot(nhw[:, 0], nhw[:, 1], "C0--", lw=1, label="NHWAVE")
        a.plot(x / Lw, H / p["H"], "C3-", lw=1, label="NHFOAM")
        bw = load("hieu_breakwater.txt")
        bw = bw[np.argsort(bw[:, 0])]
        a.fill_between(bw[:, 0] / Lw, 0, (bw[:, 1] + p["h"]), color="0.8")
        r, b = rms_error(x / Lw, H / p["H"], lab[:, 0], lab[:, 1])
        rn = rms_error(nhw[:, 0], nhw[:, 1], lab[:, 0], lab[:, 1])[0]
        lee = lab[:, 0] > 0.3
        print(f"  H/H_i: rms difference {r:.3f} ({rn:.3f}), mean {b:+.3f}; L = {Lw:.3f} m; behind the breakwater "
              f"(x/L > 0.3) measured {lab[lee, 1].mean():.3f}, NHFOAM {np.interp(lab[lee, 0], x / Lw, H / p['H']).mean():.3f}, "
              f"NHWAVE {np.interp(lab[lee, 0], nhw[:, 0], nhw[:, 1]).mean():.3f}")
        a.set_xlim(-0.7, 0.7)
        a.set_ylim(0, 1.6)
        a.set_xlabel(r"$x/L$")
        a.set_ylabel(r"$H/H_i$")
        a.legend(fontsize=7, ncol=3)
        a.grid(alpha=0.3)
    fig.tight_layout()
    save(fig, out)


def build(root):
    # IR8WD57 (H_rms/h = 0.3) runs without the breaking model: with it the
    # waves lose a fifth of their height before the canopy
    for name in DUBI:
        dubi(os.path.join(root, f"dubi_{name}"), name, brk="none" if name == "IR8WD57" else "default")
    for run in LOVAS:
        lovas(os.path.join(root, f"lovas_{run}"), run)
    for run in ("1", "2"):
        lovas(os.path.join(root, f"lovas_{run}_nokelp"), run, with_kelp=False)
    # with ten layers and columns of 5 mm the deeper dam break fails in the
    # first steps (a step of 0.35 m beside 0.022 m of water): five layers
    liu(os.path.join(root, "liu25"), "liu25")
    liu(os.path.join(root, "liu35"), "liu35", nz=5)
    hieu(os.path.join(root, "hieu"), nz=10)


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build(sys.argv[2])
    elif sys.argv[1] == "plot_vegetation":
        plot_vegetation(sys.argv[2], sys.argv[3])
    else:
        plot_porous(sys.argv[2], sys.argv[3])
