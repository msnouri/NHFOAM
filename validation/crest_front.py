#!/usr/bin/env python3
"""The crest at the start of breaking with hydrostaticDelay (README 6.39):
crest elevation on the beach of Ting & Kirby (1994) and wave height on that
of Hansen & Svendsen (1979), with the whole breaking region hydrostatic
(dashed) and with the rising front of a young breaker non-hydrostatic
(solid).

usage: crest_front.py <out.png> <tk94_fig4.dat> <hs_061071.txt>
           tk:<case>:<style>:<label> ... hs:<case>:<style>:<label> ...
    style: matplotlib colour and line, e.g. "#1f5fa8-" or "0.5--"
    cases as for onset_layers.py (gauges in postProcessing/gauges/<t>/eta.dat
    or eta.dat.gz)
(also writes out.pdf)
"""
import sys
import numpy as np
from latex_style import use_latex, save
from onset_layers import gauges

use_latex()
import matplotlib.pyplot as plt


def crest_height(case, T, nper=10):
    x, t, e = gauges(case)
    win = [(t > t[-1] - (p + 1) * T) & (t <= t[-1] - p * T) for p in range(nper)]
    crest = np.mean([e[w].max(axis=0) for w in win], axis=0)
    height = np.mean([np.ptp(e[w], axis=0) for w in win], axis=0)
    return x, crest, height


def main(argv):
    out, tkf, hsf = argv[:3]
    runs = [a.split(":", 3) for a in argv[3:]]
    fig, axs = plt.subplots(2, 1, figsize=(6.6, 5.8))
    tk = np.loadtxt(tkf, comments="#")
    hs = np.loadtxt(hsf)
    tex = plt.rcParams["text.usetex"]
    ax = axs[0]
    ax.plot(tk[:, 0], tk[:, 2], "o", ms=3.5, mfc="none", color="#c0392b",
            label="measured", zorder=5)
    ax.axvline(6.40, color="0.6", lw=0.6, ls=":")
    ax.set_xlim(4.5, 9.0)
    ax.set_ylabel("crest elevation [cm]")
    ax.set_title("Ting \\& Kirby (1994), spilling breakers" if tex else
                 "Ting & Kirby (1994), spilling breakers", fontsize=9)
    ax = axs[1]
    ax.plot(hs[:, 0], 100 * hs[:, 1], "o", ms=3.5, mfc="none", color="#c0392b",
            label="measured", zorder=5)
    ax.axvline(8.22, color="0.6", lw=0.6, ls=":")
    ax.set_xlim(6.0, 11.0)
    ax.set_ylabel("$H$ [cm]")
    ax.set_title("Hansen \\& Svendsen (1979), test 061071" if tex else
                 "Hansen & Svendsen (1979), test 061071", fontsize=9)
    for k, case, style, label in runs:
        col = style.rstrip("-:.")
        ls = style[len(col):] or "-"
        if k == "tk":
            x, c, _ = crest_height(case, 2.0)
            axs[0].plot(x, 100 * c, ls, color=col, lw=1.1, label=label)
        else:
            x, _, h = crest_height(case, 1.667)
            axs[1].plot(x, 100 * h, ls, color=col, lw=1.1, label=label)
    for ax in axs:
        ax.legend(fontsize=7, frameon=False, ncol=2)
        ax.grid(alpha=0.3)
    axs[1].set_xlabel("$x$ [m] (as in the papers)")
    fig.tight_layout()
    save(fig, out)


if __name__ == "__main__":
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    main(sys.argv[1:])
