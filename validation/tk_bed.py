#!/usr/bin/env python3
"""The bed of Ting & Kirby's beach and the breaking point on two beaches
(README 6.31).

(a) still-water depth: the 1:35 slope from x_TK = 0 (the bed of the runs
    up to README 6.29), from x_TK = -0.79 m (wetdry.TK_TOE), and the depths
    measured at the stations (Table 1 of Ting & Kirby 1994)
(b) wave height on Ting & Kirby's beach
(c) wave height on Hansen & Svendsen's beach (test 061071)

usage: tk_bed.py <fig4.dat> <hs.txt> <out.png> tk:<case>:<label> ...
                 hs:<case>:<label> ...
    fig4.dat: Ting & Kirby's Fig. 4 (x_TK, mean level, crest, trough in cm)
    hs.txt: x, H, mean level of Hansen & Svendsen's test 061071
    tk cases: runs of wetdry.tingkirby (gauges), hs cases: runs of
    make_case.hansen_svendsen_case
(also writes out.pdf)
"""
import os
import sys
import numpy as np
from latex_style import use_latex, save
use_latex()
import matplotlib.pyplot as plt
import wetdry

fig4, hsfile, out = sys.argv[1:4]
runs = [a.split(":", 2) for a in sys.argv[4:]]


def gauges(case):
    f = os.path.join(case, "postProcessing", "gauges")
    subs = sorted(os.listdir(f), key=float)
    xs, ts, es = None, [], []
    for s in subs:
        p = os.path.join(f, s, "eta.dat")
        if xs is None:
            xs = np.array([float(l.split("(")[1].split()[0]) for l in open(p) if l.startswith("# G")])
        d = np.loadtxt(p, comments="#")
        ts.append(d[:, 0]); es.append(d[:, 1:])
    t = np.concatenate(ts); e = np.concatenate(es)
    t, k = np.unique(t, return_index=True)
    return xs, t, e[k]


def height(case, T, nper=10):
    x, t, e = gauges(case)
    H = np.mean([np.ptp(e[(t > t[-1] - (p + 1) * T) & (t <= t[-1] - p * T)], axis=0)
                 for p in range(nper)], axis=0)
    return x, H


fig, axs = plt.subplots(3, 1, figsize=(6.6, 7.6),
                        gridspec_kw=dict(height_ratios=[0.8, 1, 1]))
ax = axs[0]
x = np.linspace(-2, 14, 400)
ax.plot(x, -wetdry.tk_depth(x, 0.0), color="0.55", lw=1.2, ls="--",
        label=r"1:35 from $x = 0$ (runs before)")
ax.plot(x, -wetdry.tk_depth(x), color="k", lw=1.2, label=r"1:35 from $x = -0.79$ m")
t1 = np.array(wetdry.TK_TABLE1)
ax.plot(t1[:, 0], -t1[:, 1], "o", ms=4, mfc="none", color="#c0392b",
        label="measured (Table 1)")
ax.plot([6.4], [-0.196], "s", ms=4, mfc="none", color="#c0392b",
        label=r"measured at breaking")
ax.set_xlim(4.5, 11.5); ax.set_ylim(-0.26, -0.05)
ax.set_ylabel(r"bed [m]")
ax.set_xlabel(r"$x$ [m] (Ting \& Kirby)" if plt.rcParams["text.usetex"] else "x [m] (Ting & Kirby)")
ax.legend(fontsize=7, frameon=False, loc="lower right")
ax.text(0.01, 0.92, "(a)", transform=ax.transAxes, fontsize=9)

lab = np.loadtxt(fig4, comments="#")
cols = ["0.55", "#1f5fa8", "#e67e22", "#2e8b57", "#8e44ad"]
ax = axs[1]
ax.plot(lab[:, 0], (lab[:, 2] - lab[:, 3]), "o", ms=3.5, mfc="none", color="#c0392b",
        label="Ting \\& Kirby (1994)" if plt.rcParams["text.usetex"] else "Ting & Kirby (1994)")
k = 0
for kind, case, label in runs:
    if kind != "tk":
        continue
    xg, H = height(case, wetdry.TK_T)
    ax.plot(xg, 100 * H, color=cols[k % len(cols)], lw=1.1,
            ls="--" if k == 0 else "-", label=label)
    k += 1
ax.set_xlim(-1.5, 12); ax.set_ylim(0, 19)
ax.set_ylabel(r"$H$ [cm]")
ax.axvline(6.4, color="k", ls=":", lw=0.7)
ax.legend(fontsize=7, frameon=False, loc="lower left")
ax.text(0.01, 0.92, "(b)", transform=ax.transAxes, fontsize=9)

hs = np.loadtxt(hsfile)
ax = axs[2]
ax.plot(hs[:, 0], 100 * hs[:, 1], "o", ms=3.5, mfc="none", color="#c0392b",
        label="Hansen \\& Svendsen (1979)" if plt.rcParams["text.usetex"] else "Hansen & Svendsen (1979)")
k = 0
for kind, case, label in runs:
    if kind != "hs":
        continue
    T = float(dict(l.split() for l in open(os.path.join(case, "params.txt")))["T"])
    xg, H = height(case, T)
    ax.plot(xg, 100 * H, color=cols[k % len(cols)], lw=1.1,
            ls="--" if k == 0 else "-", label=label)
    k += 1
ax.set_xlim(0, 10.5); ax.set_ylim(0, 12)
ax.set_ylabel(r"$H$ [cm]")
ax.set_xlabel(r"$x$ [m] from the toe of the 1:34.26 slope")
ax.axvline(8.22, color="k", ls=":", lw=0.7)
ax.legend(fontsize=7, frameon=False, loc="lower left")
ax.text(0.01, 0.92, "(c)", transform=ax.transAxes, fontsize=9)
fig.tight_layout()
save(fig, out)
