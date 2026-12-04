#!/usr/bin/env python3
"""The waves behind the leading wave of the 3D rigid slide (Enet & Grilli
2007, NTHMP landslide benchmark 2) for a set of runs (README 6.29).

Lab records: the files of the benchmark, d61g1234.txt and d120g124.txt
(columns t, g<n>r1, g<n>r2, g<n>ave in mm, two replicates and their mean;
from the benchmark web page or the repository
rjleveque/nthmp-benchmark-problems, BP03).  A running mean over 0.05 s is
applied to them.

usage: landslide_tail.py <labFile> <out.png> <case>:<label> ...
(cases of make_case.enet_grilli_case, or runs of NHWAVE's example
landslide_benchmarks/BM2_enet_grilli with their results/probe_000<n>; also
writes out.pdf)
"""
import os
import sys
import numpy as np


def load_lab(fn):
    raw = open(fn, "rb").read().replace(b"\r", b"\n").decode("latin1")
    lines = [l for l in raw.split("\n") if l.strip()]
    head = lines[0].split("\t")
    rows = []
    for l in lines[1:]:
        try:
            r = [float(v) for v in l.split("\t")]
        except ValueError:
            continue
        if len(r) == len(head):
            rows.append(r)
    A = np.array(rows)
    return {h: A[:, i] for i, h in enumerate(head)}


def smooth(y, n=25):
    return np.convolve(y, np.ones(n) / n, mode="same")


def crests(t, e, n=3, tmax=3.95):
    """The first large crest after 1.2 s (at least 0.6 of the largest of the
    first three) and the n - 1 after it (height in mm and time): the maxima
    between zero up-crossings."""
    m = t < tmax
    t, e = t[m], e[m]
    up = np.where((e[:-1] < 0) & (e[1:] >= 0))[0]
    seg = [(t[a:b], e[a:b]) for a, b in zip(up[:-1], up[1:])] + [(t[up[-1]:], e[up[-1]:])]
    seg = [s for s in seg if len(s[1]) > 2 and s[1].max() > 0.5 and s[0][0] > 1.2]
    mx = [(s[1].max(), s[0][np.argmax(s[1])]) for s in seg]
    if not mx:
        return []
    top = max(v for v, _ in mx[:3])
    k = next(i for i, (v, _) in enumerate(mx) if v >= 0.6 * top)
    return mx[k:k + n]


def model(case):
    if os.path.isfile(os.path.join(case, "results", "probe_0001")):
        # NHWAVE: probes 1 to 4 are g1 to g4; on a common time axis
        pr = [np.loadtxt(os.path.join(case, "results", f"probe_{j:04d}")) for j in range(1, 5)]
        t = pr[0][:, 0]
        return t, {f"g{j + 1}": 1000 * np.interp(t, q[:, 0], q[:, 1]) for j, q in enumerate(pr)}
    f = os.path.join(case, "postProcessing", "gauges", "0", "eta.dat")
    names = [l.split()[1] for l in open(f) if l.startswith("# g")]
    d = np.loadtxt(f, comments="#")
    return d[:, 0], {n: 1000 * d[:, i + 1] for i, n in enumerate(names)}


if __name__ == "__main__":
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    labfile, out = sys.argv[1:3]
    runs = [a.split(":", 1) for a in sys.argv[3:]]
    lab = load_lab(labfile)
    tl = lab["t"]
    gs = [g for g in ("g1", "g2", "g3", "g4") if g + "ave" in lab]
    fig, axs = plt.subplots(len(gs), 1, figsize=(6.6, 1.9 * len(gs) + 0.6), sharex=True)
    cols = ["#1f5fa8", "#c0392b", "#2e8b57", "#e67e22", "#8e44ad", "#7f8c8d"]
    for g, ax in zip(gs, axs):
        el = smooth(lab[g + "ave"])
        ax.fill_between(tl, smooth(lab[g + "r1"]), smooth(lab[g + "r2"]), color="0.75", lw=0)
        ax.plot(tl, el, "k", lw=0.9, label="measured (grey: the two replicates)")
        m = tl < 3.95
        txt = f"lab {g}: trough {el[m].min():.1f} mm"
        if g != "g1":
            txt += "; crests " + ", ".join(f"{v:.1f} at {tt:.2f} s" for v, tt in crests(tl, el))
            txt += "; replicates " + " and ".join(
                "/".join(f"{v:.1f}" for v, _ in crests(tl, smooth(lab[g + r]))) for r in ("r1", "r2"))
        print(txt)
        ax.set_ylabel(rf"$\eta$ at $g_{g[1]}$ [mm]")
        ax.grid(alpha=0.3)
    for (case, label), c in zip(runs, cols):
        t, E = model(case)
        for g, ax in zip(gs, axs):
            e = E[g]
            ax.plot(t, e, color=c, lw=0.9, ls="--", label=label)
            el = np.interp(t, tl, smooth(lab[g + "ave"]))
            m = (t > 0.3) & (t < 3.95)
            late = (t > 2.3) & (t < 3.95)
            txt = f"{label}, {g}: trough {e.min():.1f} mm"
            if g != "g1":
                txt += "; crests " + ", ".join(f"{v:.1f} at {tt:.2f} s" for v, tt in crests(t, e))
            print(txt + f"; rms difference {np.sqrt(np.mean((e - el)[m] ** 2)):.2f} mm, after 2.3 s "
                        f"{np.sqrt(np.mean((e - el)[late] ** 2)):.2f} mm")
    axs[0].legend(frameon=False, fontsize=6.5, ncol=2)
    axs[-1].set_xlabel(r"$t$ [s]")
    axs[-1].set_xlim(0, 4)
    fig.tight_layout()
    save(fig, out)
