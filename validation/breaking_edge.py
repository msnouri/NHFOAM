#!/usr/bin/env python3
"""Where the breaking region starts on Ting & Kirby's (1994) spilling
breakers with the whole-wave set (README 6.27).

(a) the seaward edge of the breaking columns in every wave period, from the
    lines "Breaking columns: n in (x ...) - (...)" of the logs: the rules
    before 6.27 (newWave no) and the present ones
(b) wave height against the measurements for a number of runs
(c) the largest d(eta)/dt over sqrt(g D) of a period at the gauges of the
    same runs, i.e. the quantity that the onset tests

usage: breaking_edge.py <fig4.dat> <out.png> <old case> <new case>
                        <case>:<label> ...
    old case, new case: runs of wetdry.tingkirby with their log.NHFOAM
        wetdry.tingkirby("old_L3", nz=3, brk_model="hybrid",
                         brk_defaults=True, brk_extra="\\n    newWave     no;")
    the other cases need their gauges only
(also writes out.pdf)
"""
import os
import sys
import numpy as np
from latex_style import use_latex, save
use_latex()
import matplotlib.pyplot as plt
import wetdry

T = wetdry.TK_T
labfile, out, old, new = sys.argv[1:5]
runs = [a.split(":", 1) for a in sys.argv[5:]]
lab = np.loadtxt(labfile)
xl, Hl = lab[:, 0], lab[:, 2] - lab[:, 3]


def edge(case):
    """Period number and the smallest x of a breaking column in it."""
    t, per = None, {}
    for l in open(os.path.join(case, "log.NHFOAM")):
        if l.startswith("Time ="):
            t = float(l.split()[2])
        elif l.startswith("Breaking columns:") and " in (" in l:
            p = int(t // T)
            per[p] = min(per.get(p, 1e9), float(l.split("in (")[1].split()[0]))
    k = sorted(per)
    return np.array(k), np.array([per[i] for i in k])


def gauges(case):
    f = os.path.join(case, "postProcessing", "gauges", "0", "eta.dat")
    xs = [float(l.split("(")[1].split()[0]) for l in open(f) if l.startswith("# G")]
    d = np.loadtxt(f, comments="#")
    return np.array(xs), d[:, 0], d[:, 1:]


def profile(case, nper=10):
    x, t, e = gauges(case)
    H = np.mean([np.ptp(e[(t > t[-1] - (p + 1) * T) & (t <= t[-1] - p * T)], axis=0)
                 for p in range(nper)], axis=0)
    s = t > t[-1] - nper * T
    h = wetdry.TK_D - wetdry.TK_SLOPE * np.maximum(x, 0)
    r = (np.gradient(e[s], t[1] - t[0], axis=0) / np.sqrt(9.81 * np.maximum(h + e[s], 1e-3))).max(axis=0)
    return x, 100 * H, r


fig, axs = plt.subplots(1, 3, figsize=(7.6, 3.0))
ax = axs[0]
for case, lab_, c in ((old, "rules before", "#c0392b"), (new, "present rules", "#1f5fa8")):
    k, xe = edge(case)
    ax.plot(k, xe, "o-", color=c, ms=2.5, lw=0.9, label=lab_)
    print(f"{case}: edge in periods " + ", ".join(f"{i}: {v:.2f}" for i, v in zip(k[::4], xe[::4]))
          + f"; last ten: {xe[-10:].min():.2f} to {xe[-10:].max():.2f} m")
ax.axhline(6.4, color="k", ls=":", lw=0.8)
ax.text(30, 6.39, "measured", fontsize=6.5, va="top", ha="right")
ax.set_xlabel("wave period"); ax.set_ylabel("seaward edge of breaking [m]")
ax.legend(frameon=False, fontsize=7)

cols = plt.cm.viridis(np.linspace(0.05, 0.85, max(len(runs), 1)))
axs[1].plot(xl, Hl, "ko", ms=3.5, mfc="none", label="measured")
for (case, lab_), c in zip(runs, cols):
    x, H, r = profile(case)
    ls = "--" if "before" in lab_ else "-"
    axs[1].plot(x, H, color=c, lw=1.0, ls=ls, label=lab_)
    axs[2].plot(x, r, color=c, lw=1.0, ls=ls, label=lab_)
    Hi = np.interp(xl, x, H)
    e = Hi - Hl
    print(f"{lab_}: largest H {H.max():.1f} cm at {x[np.argmax(H)]:.2f} m, H at 6.40 m "
          f"{np.interp(6.4, x, H):.1f}, at 6.99 m {np.interp(6.99, x, H):.1f}; rms over the 21 stations "
          f"{np.sqrt(np.mean(e ** 2)):.2f} cm, before 6 m {np.sqrt(np.mean(e[xl < 6] ** 2)):.2f}, "
          f"mean 6-7 m {e[(xl >= 6) & (xl <= 7)].mean():+.2f}, mean after 7 m {e[xl > 7].mean():+.2f}; "
          f"d(eta)/dt/sqrt(gD) at 6.4 m {np.interp(6.4, x, r):.2f}")
axs[1].set_xlim(3, 10); axs[1].set_ylim(4, 19)
axs[1].set_xlabel(r"$x$ [m]"); axs[1].set_ylabel(r"$H$ [cm]")
axs[2].axvline(6.4, color="k", ls=":", lw=0.8)
axs[2].set_xlim(3, 10); axs[2].set_ylim(0, 1.0)
axs[2].plot([], [], "ko", ms=3.5, mfc="none", label="measured")
axs[2].legend(frameon=False, fontsize=5.8, loc="upper left")
axs[2].set_xlabel(r"$x$ [m]"); axs[2].set_ylabel(r"largest $\partial\eta/\partial t\,/\sqrt{gD}$")
for a in axs:
    a.grid(alpha=0.3)
fig.tight_layout()
save(fig, out)
