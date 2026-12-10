#!/usr/bin/env python3
"""Test B of Haller et al. (2002) from haller.py against the measurements
and SWASH's curves, both read from Figs. 24-27 of Zijlema et al. (2011).

usage: plot_haller.py <waves.png> <currents.png> <case> [<label>]
    waves: wave height and set-up along y = 11.23 m (bar) and 13.68 m
    (channel) and the mean current over the bed; currents: U and V along
    x = 10, 11.2, 12.2, 13 and 14 m.  Also writes the pdfs and prints the
    numbers.
"""
import sys
import numpy as np
from latex_style import use_latex, save
use_latex()
import matplotlib.pyplot as plt
import haller as ha
import swash_flumes as sf

out, out_cur, case = sys.argv[1:4]
label = sys.argv[4] if len(sys.argv) > 4 else "NHFOAM"
CM = "#1f5fa8"

ln, rec = ha.lines(case)
x, y, U, V, eta, time = ha.means(case)
pr = ha.params(case)
print(f"gauges over {rec[0]:g}-{rec[1]:g} s; means at t = {time:g} s (from {pr['tStat']:g} s)")


def rms(a, b):
    k = np.isfinite(a) & np.isfinite(b)
    return np.sqrt(np.mean((a[k] - b[k]) ** 2)), np.mean(a[k] - b[k])


fig = plt.figure(figsize=(8.6, 5.6))
gs = fig.add_gridspec(4, 2, width_ratios=[1, 1.15], hspace=0.12, wspace=0.2)
axs = [fig.add_subplot(gs[i, 0]) for i in range(4)]
for k, yl in enumerate(ha.Y_LINES):
    xg, dep, H, su = ln[yl]
    for ax, q, name, unit in ((axs[k], H, "H", "H [cm]"), (axs[2 + k], su, "setup", "set-up [cm]")):
        lab = sf.load(f"haller_B_{name}_{yl:g}.txt")
        sw = sf.load(f"haller_B_{name}_{yl:g}_swash.txt")
        ax.plot(lab[:, 0], lab[:, 1], "ko", mfc="none", ms=4, label="measured")
        ax.plot(sw[:, 0], sw[:, 1], color="0.45", lw=1.0, label="SWASH (Zijlema et al.)")
        ax.plot(xg, 100 * q, color=CM, lw=1.3, label=label)
        ax.set_xlim(7.5, 14.5)
        ax.set_ylim((0, 8) if name == "H" else (-0.6, 1.2))
        ax.set_ylabel(unit)
        ax.grid(alpha=0.3)
        ax.text(0.03, 0.12, f"({'abcd'[2 * (name != 'H') + k]}) $y$ = {yl:g} m "
                + ("(bar)" if k == 0 else "(channel)"), transform=ax.transAxes, fontsize=8)
        e = rms(100 * np.interp(lab[:, 0], xg, q), lab[:, 1])
        es = rms(np.interp(lab[:, 0], sw[:, 0], sw[:, 1], left=np.nan, right=np.nan), lab[:, 1])
        print(f"{name:5s} y = {yl:5.2f} m: {label} rms {e[0]:.2f} cm, mean {e[1]:+.2f} cm; "
              f"SWASH rms {es[0]:.2f}, mean {es[1]:+.2f} cm ({len(lab)} points)")
for ax in axs[:3]:
    ax.set_xticklabels([])
axs[3].set_xlabel(r"$x$ [m]")
axs[0].legend(frameon=False, fontsize=7, loc="upper right")
am = fig.add_subplot(gs[:, 1])
X, Y = np.meshgrid(x, y)
zbm = ha.zb(X, Y)
cf = am.contourf(Y, X, -zbm, levels=np.arange(0, 0.4, 0.02), cmap="Blues", extend="both")
wet = zbm < -0.004
sp = np.hypot(U, V)
ky, kx = slice(1, None, 2), slice(2, None, 8)
m = wet[ky, kx]
qv = am.quiver(Y[ky, kx][m], X[ky, kx][m], V[ky, kx][m], U[ky, kx][m], scale=2.2, width=0.004,
               color="k")
am.quiverkey(qv, 0.82, 1.03, 0.2, "20 cm/s", labelpos="E", fontproperties=dict(size=8))
am.set_xlim(0, ha.LY); am.set_ylim(15.2, 7.0)
am.set_xlabel(r"$y$ [m]"); am.set_ylabel(r"$x$ [m]")
am.set_title("(e) mean current and still-water depth", fontsize=9, loc="left")
fig.colorbar(cf, ax=am, label="depth [m]", shrink=0.8, pad=0.02)
fig.subplots_adjust(left=0.07, right=0.98, top=0.94, bottom=0.09)
save(fig, out)

fig, axs = plt.subplots(5, 2, figsize=(8.4, 7.4), sharex=True, sharey=True)
tot = {"U": [], "V": []}
for r, xl in enumerate(ha.X_LINES[::-1]):
    i = int(np.argmin(np.abs(x - xl)))
    for c, (name, q) in enumerate((("U", U), ("V", V))):
        ax = axs[r, c]
        lab = sf.load(f"haller_B_{name}_{xl:g}.txt")
        sw = sf.load(f"haller_B_{name}_{xl:g}_swash.txt")
        ax.plot(lab[:, 0], lab[:, 1], "ko", mfc="none", ms=4, label="measured")
        ax.plot(sw[:, 0], sw[:, 1], color="0.45", lw=1.0, label="SWASH (Zijlema et al.)")
        ax.plot(y, 100 * q[:, i], color=CM, lw=1.3, label=label)
        ax.set_xlim(6, 16); ax.set_ylim(-30, 30); ax.grid(alpha=0.3)
        ax.text(0.02, 0.08, f"$x$ = {xl:g} m", transform=ax.transAxes, fontsize=8)
        mod = 100 * np.interp(lab[:, 0], y, q[:, i])
        e = rms(mod, lab[:, 1])
        es = rms(np.interp(lab[:, 0], sw[:, 0], sw[:, 1], left=np.nan, right=np.nan), lab[:, 1])
        tot[name].append((mod, lab[:, 1], np.interp(lab[:, 0], sw[:, 0], sw[:, 1])))
        print(f"{name} x = {xl:4.1f} m: {label} rms {e[0]:.1f} cm/s, mean {e[1]:+.1f}; SWASH rms "
              f"{es[0]:.1f}, mean {es[1]:+.1f} cm/s ({len(lab)} points; measured "
              f"{lab[:, 1].min():.1f} to {lab[:, 1].max():.1f}, model {mod.min():.1f} to {mod.max():.1f})")
        if r == 0:
            ax.set_title(("cross-shore, $U$" if name == "U" else "alongshore, $V$") + " [cm/s]",
                         fontsize=9)
for name, v in tot.items():
    a, b = np.concatenate([p[0] for p in v]), np.concatenate([p[1] for p in v])
    c = np.concatenate([p[2] for p in v])
    print(f"{name} all lines: rms {rms(a, b)[0]:.1f} cm/s, correlation {np.corrcoef(a, b)[0, 1]:.2f}; "
          f"SWASH rms {rms(c, b)[0]:.1f} cm/s, correlation {np.corrcoef(c, b)[0, 1]:.2f} "
          f"({len(a)} points)")
for ax in axs[-1]:
    ax.set_xlabel(r"$y$ [m]")
# above the panels, so that a long label of the model does not run out of them
fig.legend(*axs[0, 0].get_legend_handles_labels(), frameon=False, fontsize=8,
           loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.0))
fig.subplots_adjust(left=0.07, right=0.985, top=0.915, bottom=0.07, hspace=0.12, wspace=0.06)
save(fig, out_cur)
