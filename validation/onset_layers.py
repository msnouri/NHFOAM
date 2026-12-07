#!/usr/bin/env python3
"""The onset with five and ten layers (README 6.38): wave height on the
beaches of Ting & Kirby (1994) and Hansen & Svendsen (1979) with the old
onset (alpha 0.6) and the default that grows with the layers (0.7 with
five, 1.0 with ten).

usage: onset_layers.py <out.png> <tk94_fig4.dat> <hs_061071.txt>
           tk:<case>:<style>:<label> ... hs:<case>:<style>:<label> ...
    style: matplotlib colour and line, e.g. "#1f5fa8-" or "0.5--"
    tk cases: wetdry.tingkirby runs; hs cases: make_case.hansen_svendsen_case
    runs (gauges in postProcessing/gauges/<t>/eta.dat or eta.dat.gz)
(also writes out.pdf)
"""
import gzip
import os
import sys
import numpy as np
from latex_style import use_latex, save

use_latex()
import matplotlib.pyplot as plt


def gauges(case):
    f = os.path.join(case, "postProcessing", "gauges")
    xs, ts, es = None, [], []
    for s in sorted(os.listdir(f), key=float):
        p = os.path.join(f, s, "eta.dat")
        if not os.path.exists(p):
            p += ".gz"
        op = gzip.open if p.endswith(".gz") else open
        if xs is None:
            with op(p, "rt") as fh:
                xs = np.array([float(l.split("(")[1].split()[0])
                               for l in fh if l.startswith("# G")])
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


def main(argv):
    out, tkf, hsf = argv[:3]
    runs = [a.split(":", 3) for a in argv[3:]]
    fig, axs = plt.subplots(2, 1, figsize=(6.6, 5.8))
    tk = np.loadtxt(tkf, comments="#")
    hs = np.loadtxt(hsf)
    for ax, kind, T in ((axs[0], "tk", 2.0), (axs[1], "hs", 1.667)):
        if kind == "tk":
            ax.plot(tk[:, 0], tk[:, 2] - tk[:, 3], "o", ms=3.5, mfc="none",
                    color="#c0392b", label="measured", zorder=5)
            ax.axvline(6.40, color="0.6", lw=0.6, ls=":")
            ax.set_xlim(-1.0, 11.5)
            ax.set_title("Ting \\& Kirby (1994), spilling breakers" if
                         plt.rcParams["text.usetex"] else
                         "Ting & Kirby (1994), spilling breakers", fontsize=9)
        else:
            ax.plot(hs[:, 0], 100 * hs[:, 1], "o", ms=3.5, mfc="none",
                    color="#c0392b", label="measured", zorder=5)
            ax.axvline(8.22, color="0.6", lw=0.6, ls=":")
            ax.set_xlim(4.0, 11.0)
            ax.set_title("Hansen \\& Svendsen (1979), test 061071" if
                         plt.rcParams["text.usetex"] else
                         "Hansen & Svendsen (1979), test 061071", fontsize=9)
        for k, case, style, label in runs:
            if k != kind:
                continue
            x, H = height(case, T)
            col = style.rstrip("-:.")
            ls = style[len(col):] or "-"
            ax.plot(x, 100 * H, ls, color=col, lw=1.1, label=label)
        ax.set_ylabel("$H$ [cm]")
        ax.legend(fontsize=7, frameon=False, ncol=2)
    axs[1].set_xlabel("$x$ [m] (as in the papers)")
    fig.tight_layout()
    save(fig, out)


if __name__ == "__main__":
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    main(sys.argv[1:])
