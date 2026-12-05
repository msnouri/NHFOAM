#!/usr/bin/env python3
"""Ting & Kirby's spilling breakers: wave height, turbulence and the
vertical eddy viscosity along the beach (README 6.32).

(a) wave height
(b) depth-mean turbulent kinetic energy (k/gh)^(1/2): Ting & Kirby's Fig. 7
    and the time mean kMean of runs with a turbulence closure
(c) depth-mean vertical eddy viscosity nu/(h sqrt(gh)), h the mean depth:
    nutMean of a closure, or nuBreakingVMean of verticalViscosity

usage: tk_roller.py <fig4.dat> <fig7.dat> <out.png> H:<case>:<label> ...
                    k:<case>:<label> ... nu:<case>:<field>:<label> ...
    fig4.dat: Ting & Kirby's Fig. 4 (x_TK, mean level, crest, trough in cm)
    fig7.dat: Ting & Kirby's Fig. 7 ((k/gh)^(1/2) below the trough)
    H cases: runs of wetdry.tingkirby (gauges); k and nu cases: runs with
    averaging (kMean, nutMean or nuBreakingVMean, and etaMean)
(also writes out.pdf)
"""
import os
import sys
import numpy as np
from latex_style import use_latex, save
use_latex()
import matplotlib.pyplot as plt
import longshore as ls
import wetdry

G = 9.81
fig4, fig7, out = sys.argv[1:4]
runs = [a.split(":") for a in sys.argv[4:]]
tex = plt.rcParams["text.usetex"]
amp = "\\&" if tex else "&"


def gauges(case):
    f = os.path.join(case, "postProcessing", "gauges")
    subs = sorted(os.listdir(f), key=float)
    xs, ts, es = None, [], []
    for s in subs:
        p = os.path.join(f, s, "eta.dat")
        if xs is None:
            xs = np.array([float(l.split("(")[1].split()[0])
                           for l in open(p) if l.startswith("# G")])
        d = np.loadtxt(p, comments="#")
        ts.append(d[:, 0]); es.append(d[:, 1:])
    t = np.concatenate(ts); e = np.concatenate(es)
    t, k = np.unique(t, return_index=True)
    return xs, t, e[k]


def height(case, T=wetdry.TK_T, nper=10):
    x, t, e = gauges(case)
    H = np.mean([np.ptp(e[(t > t[-1] - (p + 1) * T) & (t <= t[-1] - p * T)], axis=0)
                 for p in range(nper)], axis=0)
    return x, H


def column_means(case, field):
    """x, depth mean of a time-mean field, and the mean depth h of each
    column"""
    t = ls.latest_time(case)
    C = ls.cell_centres(case, t)
    f = ls._read_field(os.path.join(case, t, field))
    em = ls._read_field(os.path.join(case, t, "etaMean"))
    xr = np.round(C[:, 0], 6)
    xs = np.unique(xr)
    fm, h = [], []
    for x in xs:
        m = xr == x
        fm.append(f[m].mean())
        h.append(em[m][0] + float(wetdry.tk_depth(np.array(x), wetdry.tk_toe(case))))
    return xs, np.array(fm), np.array(h)


cols = ["0.55", "#1f5fa8", "#e67e22", "#2e8b57", "#8e44ad"]
fig, axs = plt.subplots(3, 1, figsize=(6.6, 7.8), sharex=True)

lab = np.loadtxt(fig4, comments="#")
ax = axs[0]
ax.plot(lab[:, 0], lab[:, 2] - lab[:, 3], "o", ms=3.5, mfc="none", color="#c0392b",
        label="Ting %s Kirby (1994)" % amp)
k = 0
for r in runs:
    if r[0] != "H":
        continue
    xg, H = height(r[1])
    ax.plot(xg, 100 * H, color=cols[k % len(cols)], lw=1.1,
            ls="--" if k == 0 else "-", label=r[2])
    k += 1
ax.set_ylim(0, 19)
ax.set_ylabel(r"$H$ [cm]")
ax.legend(fontsize=7, frameon=False, loc="lower left")
ax.text(0.01, 0.9, "(a)", transform=ax.transAxes, fontsize=9)

ax = axs[1]
d7 = np.loadtxt(fig7, comments="#")
xk = sorted(set(d7[:, 1]))
ax.plot(xk, [d7[d7[:, 1] == x, 5].mean() for x in xk], "o", ms=4, mfc="none",
        color="#c0392b", label="Ting %s Kirby (1994), below the trough" % amp)
k = 0
for r in runs:
    if r[0] != "k":
        continue
    x, km, h = column_means(r[1], "kMean")
    ax.plot(x, np.sqrt(np.maximum(km, 0) / (G * h)), color=cols[(k + 1) % len(cols)],
            lw=1.1, label=r[2])
    k += 1
ax.set_ylim(0, 0.09)
ax.set_ylabel(r"$(k/gh)^{1/2}$")
ax.legend(fontsize=7, frameon=False, loc="upper left")
ax.text(0.97, 0.9, "(b)", transform=ax.transAxes, fontsize=9, ha="right")

ax = axs[2]
k = 0
for r in runs:
    if r[0] != "nu":
        continue
    x, nm, h = column_means(r[1], r[2])
    ax.plot(x, nm / (h * np.sqrt(G * h)), color=cols[(k + 1) % len(cols)], lw=1.1,
            label=r[3])
    k += 1
ax.set_ylim(0, 0.012)
ax.set_xlim(3.5, 11.5)
ax.set_ylabel(r"$\nu/(h\sqrt{gh})$")
ax.set_xlabel(r"$x$ [m] (Ting %s Kirby)" % amp)
ax.legend(fontsize=7, frameon=False, loc="upper left")
ax.text(0.97, 0.9, "(c)", transform=ax.transAxes, fontsize=9, ha="right")
for ax in axs:
    ax.axvline(6.4, color="k", ls=":", lw=0.7)
fig.tight_layout()
save(fig, out)
