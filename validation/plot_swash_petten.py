#!/usr/bin/env python3
"""The foreshore of the Petten sea defence (Van Gent & Doorn 2000, tests
1.04 and 2.51, prototype scale) of swash_flumes.py against the measured
spectra and those of SWASH, both read from Figs. 21 and 22 of Zijlema et
al. (2011) (digitize_zijlema2011.py).

usage: plot_swash_petten.py <out.png> <spectra.png> <dir> [<suffix>:<label> ...]
    <dir> holds the runs p104_<suffix> and p251_<suffix> (default: L2,
    L2_wv, L1_wv, L2_wv_open, L2_wvl_open; runs that are not there are left
    out; the runs with "open" end on a shelf with a sponge and are shown up
    to the shelf); also writes the pdfs and prints the numbers
"""
import os
import sys
import numpy as np
from latex_style import use_latex, save
use_latex()
import matplotlib.pyplot as plt
import swash_flumes as sf

out, out_spec, root = sys.argv[1:4]
runs = [a.split(":", 1) for a in sys.argv[4:]] or [
    ["L2", "NHFOAM, 2 layers, front only"],
    ["L2_wv", "NHFOAM, 2 layers, whole wave + mixing length"],
    ["L1_wv", "NHFOAM, 1 layer, whole wave + mixing length"],
    ["L2_wv_open", "2 layers, whole wave + mixing length, no structure"],
    ["L2_wvl_open", "the same with SWASH's limit on the viscosity"]]
COL = ["#1f5fa8", "#2e8b57", "#8e44ad", "#c0392b", "#e67e22"]
LS = ["-", "-.", ":", "--", (0, (5, 1))]
NAMES = list(sf.PETTEN_X)
XS = np.array(list(sf.PETTEN_X.values()))
TESTS = (("104", "test 1.04"), ("251", "test 2.51"))
x0 = sf.load("petten_profile.txt")[0, 0]


def heights(test, sfx=""):
    """Hm0 over the bands of the short and the long waves from the spectra
    of the paper at the six stations."""
    o = []
    for n in NAMES:
        f, S = sf.load(f"petten_{test}_spec_{n}{sfx}.txt").T
        o.append((sf.band_hm0(f, S, *sf.PETTEN_BAND), sf.band_hm0(f, S, *sf.PETTEN_LOW)))
    return np.array(o)


fig, axs = plt.subplots(3, 2, figsize=(8.4, 7.0), sharex=True,
                        gridspec_kw=dict(height_ratios=[1.3, 1, 0.8], hspace=0.1, wspace=0.2))
figs, axsp = plt.subplots(4, 3, figsize=(8.4, 8.6))
for c, (test, title) in enumerate(TESTS):
    lab, sw = heights(test), heights(test, "_swash")
    xb, db = sf.petten_profile(test)
    a, b, d = axs[:, c]
    for ax, k in ((a, 0), (b, 1)):
        ax.plot(XS, lab[:, k], "ks", ms=4.5, label="measured", zorder=6)
        ax.plot(XS, sw[:, k], "o", mfc="none", mec="0.35", ms=5.5, mew=0.9,
                label="SWASH (Zijlema et al.)", zorder=5)
    e = sw - lab
    print(f"{title}: measured Hm0 0.04-0.3 Hz " + " ".join(f"{v:.2f}" for v in lab[:, 0])
          + " m; long waves " + " ".join(f"{v:.2f}" for v in lab[:, 1]) + " m")
    print(f"   SWASH as published: short {' '.join(f'{v:+.2f}' for v in e[:, 0])} m "
          f"(rms {np.sqrt(np.mean(e[1:, 0] ** 2)):.2f}, mean {e[1:, 0].mean():+.2f}); long "
          f"{' '.join(f'{v:+.2f}' for v in e[:, 1])} m (rms {np.sqrt(np.mean(e[1:, 1] ** 2)):.2f}, "
          f"mean {e[1:, 1].mean():+.2f})")
    d.fill_between(xb + x0, -db + sf.PETTEN[test]["level"], -30, color="0.85", lw=0)
    d.plot(xb + x0, -db + sf.PETTEN[test]["level"], "k", lw=0.8)
    d.axhline(sf.PETTEN[test]["level"], color="0.4", lw=0.5, ls=(0, (4, 3)))
    for n, xs in zip(NAMES, XS):
        d.plot([xs, xs], [sf.PETTEN[test]["level"], sf.PETTEN[test]["level"] + 2.5], "k", lw=0.6)
        d.text(xs - (25 if n == "mp6" else 0) + (25 if n == "toe" else 0),
               sf.PETTEN[test]["level"] + 4, n, ha="center", fontsize=7)
    for r in range(2):
        for k, n in enumerate(NAMES):
            ax = axsp[2 * c + k // 3, k % 3]
            f, S = sf.load(f"petten_{test}_spec_{n}.txt").T
            fs, Ss = sf.load(f"petten_{test}_spec_{n}_swash.txt").T
            if r == 0:
                ax.plot(fs, Ss, color="0.5", lw=0.8, label="SWASH (Zijlema et al.)")
                ax.plot(f, S, "k", lw=1.5, label="measured")
    for k, (suf, label) in enumerate(runs):
        case = os.path.join(root, f"p{test}_{suf}")
        if not os.path.exists(os.path.join(case, "ok")) or os.path.exists(
                os.path.join(case, "log.NHFOAM")):
            continue
        s = sf.finish(case)
        x = s["x"] + x0
        wet = np.isfinite(s["hm0"]) & (s["depth"] > 0)
        if "open" in suf:
            wet &= x <= -60.0
        a.plot(x[wet], s["hm0"][wet], color=COL[k], ls=LS[k], lw=1.2, label=label)
        b.plot(x[wet], s["hlow"][wet], color=COL[k], ls=LS[k], lw=1.2)
        d.plot(x[wet], sf.PETTEN[test]["level"] + 10 * s["setup"][wet], color=COL[k], ls=LS[k], lw=1.0)
        ist = [int(np.nanargmin(np.abs(x - v))) for v in XS]
        df = s["spec_f"][1] - s["spec_f"][0]
        nb = max(int(round(0.007 / df)), 1)
        for kk in range(6):
            axsp[2 * c + kk // 3, kk % 3].plot(
                s["spec_f"], np.convolve(s[f"spec_{kk + 1}"], np.ones(nb) / nb, "same"),
                color=COL[k], ls=LS[k], lw=1.0, label=label)
        eh, el = s["hm0"][ist] - lab[:, 0], s["hlow"][ist] - lab[:, 1]
        print(f"   {label}: short {' '.join(f'{v:+.2f}' for v in eh)} m (rms "
              f"{np.sqrt(np.mean(eh[1:] ** 2)):.2f}, mean {eh[1:].mean():+.2f}); long "
              f"{' '.join(f'{v:+.2f}' for v in el)} m (rms {np.sqrt(np.mean(el[1:] ** 2)):.2f}, "
              f"mean {el[1:].mean():+.2f}); Hm0 at deep {s['hm0'][ist[0]]:.2f} m; mean level at "
              f"the stations {' '.join(f'{v:+.2f}' for v in s['setup'][ist])} m; "
              + open(os.path.join(case, "summary.txt")).read().replace("\n", "; "))
    a.set_title(f"{title}: $H_{{m0}}$ = {lab[0, 0]:.1f} m, $T_p$ = {sf.PETTEN[test]['Tp']:g} s, "
                f"level {sf.PETTEN[test]['level']:g} m", fontsize=9)
    a.set_ylim(0, 7); b.set_ylim(0, 2.6); d.set_ylim(-26, 12); d.set_xlim(-1300, 0)
    for ax, l in zip((a, b, d), ("ab"[c], "cd"[c], "ef"[c])):
        ax.grid(alpha=0.3)
        ax.text(0.03, 0.1, f"({l})", transform=ax.transAxes)
    d.set_xlabel(r"$x$ [m] from the crest of the dike")
    for k, n in enumerate(NAMES):
        ax = axsp[2 * c + k // 3, k % 3]
        ax.set_xlim(0, 0.3); ax.set_ylim(0, None); ax.grid(alpha=0.3)
        ax.set_title(f"{title}, {n}", fontsize=9, pad=3)
axs[0, 0].set_ylabel(r"$H_{m0}$, 0.04--0.3 Hz [m]")
axs[1, 0].set_ylabel(r"$H_{m0}$ below 0.04 Hz [m]")
axs[2, 0].set_ylabel(r"$z$ [m]; level + $10\,\overline{\eta}$")
def handles(*axes):
    d = {}
    for ax in axes:
        for hh, ll in zip(*ax.get_legend_handles_labels()):
            d.setdefault(ll, hh)
    order = ["measured", "SWASH (Zijlema et al.)"] + [r[1] for r in runs]
    return [d[k] for k in order if k in d], [k for k in order if k in d]


h, l = handles(axs[0, 0], axs[0, 1])
fig.legend(h, l, frameon=False, fontsize=8, loc="upper center", ncol=2)
fig.subplots_adjust(left=0.08, right=0.985, top=0.84, bottom=0.075)
save(fig, out)
for ax in axsp[-1]:
    ax.set_xlabel(r"$f$ [Hz]")
for ax in axsp[:, 0]:
    ax.set_ylabel(r"$E$ [m$^2$/Hz]")
h, l = handles(axsp[0, 0], axsp[2, 0])
figs.legend(h, l, frameon=False, fontsize=8, loc="upper center", ncol=2)
figs.subplots_adjust(left=0.075, right=0.985, top=0.9, bottom=0.055, hspace=0.38, wspace=0.22)
save(figs, out_spec)
