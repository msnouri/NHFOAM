#!/usr/bin/env python3
"""The open points of the surf zone on Ting & Kirby's beach (README 6.33).

(a) crest and trough before breaking against the measured ones
(b) wave height with two horizontal grids
(c) wave height with a hydrostatic front that grows after the onset (test
    build, not in the solver)

usage: tk_open.py <fig4.dat> <out.png> a:<case>:<label> ... b:<case>:<label> ...
                  c:<case>:<label> ...
    fig4.dat: Ting & Kirby's Fig. 4 (x_TK, mean level, crest, trough in cm)
    cases: runs of wetdry.tingkirby (gauges); a label may hold a line style
    after a second colon in the case part, e.g. b:<case>|--:<label>
(also writes out.pdf)
"""
import os
import sys
import numpy as np
from latex_style import use_latex, save
use_latex()
import matplotlib.pyplot as plt

T = 2.0
fig4, out = sys.argv[1:3]
runs = [a.split(":", 2) for a in sys.argv[3:]]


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


def crest_trough(case, nper=10):
    """Means over the last nper periods of the largest and the smallest
    elevation in each period."""
    x, t, e = gauges(case)
    per = [(t > t[-1] - (p + 1) * T) & (t <= t[-1] - p * T) for p in range(nper)]
    return x, np.mean([e[m].max(0) for m in per], 0), np.mean([e[m].min(0) for m in per], 0)


lab = np.loadtxt(fig4, comments="#")
lx, lc, lt = lab[:, 0], lab[:, 2], lab[:, 3]
fig, axs = plt.subplots(3, 1, figsize=(6.6, 8.4), gridspec_kw=dict(height_ratios=[1.1, 1, 1]))
cols = {"a": iter(["C0", "C1", "C2", "C3"]), "b": iter(["C0", "C0", "C1", "C1"]),
        "c": iter(["C0", "C0", "C1", "C1"])}
for panel, spec, label in runs:
    case, _, ls = spec.partition("|")
    ls = ls or "-"
    x, c, tr = crest_trough(case)
    col = next(cols[panel])
    if panel == "a":
        ax = axs[0]
        ax.plot(x, 100 * c, color=col, ls=ls, lw=1.1, label=label)
        ax.plot(x, 100 * tr, color=col, ls=ls, lw=1.1)
    else:
        ax = axs[1] if panel == "b" else axs[2]
        ax.plot(x, 100 * (c - tr), color=col, ls=ls, lw=1.1, label=label)
ax = axs[0]
ax.plot(lx, lc, "ko", ms=4, mfc="k", label="measured crest")
ax.plot(lx, lt, "ko", ms=4, mfc="w", label="measured trough")
ax.set_xlim(-2, 6.6); ax.set_ylim(-6, 16)
ax.set_ylabel(r"$\eta$ [cm]")
ax.legend(loc="upper left", ncol=2, fontsize=9, frameon=False)
for ax, lim in ((axs[1], (4, 9.5)), (axs[2], (4, 9.5))):
    m = (lx >= lim[0]) & (lx <= lim[1])
    ax.plot(lx[m], lc[m] - lt[m], "ko", ms=4, label="measured")
    ax.axvline(6.40, color="0.6", ls=":", lw=1)
    ax.set_xlim(*lim); ax.set_ylim(6, 19)
    ax.set_ylabel(r"$H$ [cm]")
    ax.legend(loc="upper right", fontsize=9, frameon=False)
axs[2].set_xlabel(r"$x$ [m]")
for ax, s in zip(axs, "abc"):
    ax.set_title(f"({s})", loc="left")
    ax.grid(alpha=0.3)
fig.tight_layout()
save(fig, out)
print("wrote", out)
