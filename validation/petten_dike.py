#!/usr/bin/env python3
"""Run-up and overtopping on the dike of the Petten foreshore (tests 1.04
and 2.51 of Van Gent & Doorn 2000, set-up of swash_flumes.petten).

    ru104      test 1.04, the slope of the dike (1:4.7) carried up to +22 m
    ov251_c12  test 2.51, crest at +12 m (the sketch of Zijlema et al. 2011),
               3 m wide, with a basin behind it
    ov251_c10  the same with the crest at +10 m
    ov251_c8   the same with the crest at +8 m
    ru104_f2, ov251_c10_f2   with a film of 0.02 m instead of 0.1 m

No run-up or overtopping of these two tests is in the papers at hand, so
the runs are set against the design formulas, which were fitted to tests of
this kind: the 2% run-up of Van Gent (2001) and of EurOtop (2018, Eq. 5.1
and 5.2) and the mean overtopping discharge of EurOtop (2018, Eq. 5.10 and
5.11), with H_m0 and T_m-1,0 at the toe from the measured spectrum between
0.04 and 0.3 Hz.

usage: petten_dike.py build <dir>
       petten_dike.py plot <out.png> <dir> [<run without structure, 1.04> <the same, 2.51>]
"""
import os
import sys
import glob
import numpy as np
import swash_flumes as sf

G = 9.81
TAN = 1.0 / 4.7
BAND = (0.04, 0.3)
CASES = {
    "ru104": dict(test="104", top=22.0),
    "ov251_c12": dict(test="251", crest=12.0),
    "ov251_c10": dict(test="251", crest=10.0),
    "ov251_c8": dict(test="251", crest=8.0),
    "ru104_f2": dict(test="104", top=22.0, film=0.02),
    "ov251_c10_f2": dict(test="251", crest=10.0, film=0.02),
}


def build(root):
    for name, kw in CASES.items():
        kw = dict(kw)
        sf.petten(os.path.join(root, name), kw.pop("test"), brk="default", **kw)


def spectral(f, S, lo=BAND[0], hi=BAND[1]):
    """H_m0 and T_m-1,0 of a spectrum between lo and hi."""
    fi = np.linspace(max(lo, f.min()), hi, 6001)
    Si = np.interp(fi, f, S)
    m0 = np.trapezoid(Si, fi)
    return 4 * np.sqrt(m0), np.trapezoid(Si / fi, fi) / m0


def toe_lab(test, lo=BAND[0], hi=BAND[1]):
    a = sf.load(f"petten_{test}_spec_toe.txt")
    return spectral(a[:, 0], a[:, 1], lo, hi)


def toe_model(case, lo=BAND[0], hi=BAND[1]):
    """From the cached statistics of a run of swash_flumes.petten."""
    z = np.load(glob.glob(os.path.join(case, "stats_*.npz"))[0])
    return spectral(z["spec_f"], z["spec_6"], lo, hi)


def xi(H, T):
    return TAN / np.sqrt(2 * np.pi * H / (G * T * T))


def runup_vangent(H, T):
    c0, c1 = 1.35, 4.7
    c2, p = 0.25 * c1 * c1 / c0, 0.5 * c1 / c0
    x = xi(H, T)
    return H * (c0 * x if x <= p else c1 - c2 / x)


def runup_eurotop(H, T):
    x = xi(H, T)
    return H * min(1.65 * x, 4.0 - 1.5 / np.sqrt(x))


def q_eurotop(H, T, Rc, a=0.023, b=2.7):
    """Mean overtopping discharge [m2/s], smooth slope, Eq. 5.10 and 5.11."""
    x = xi(H, T)
    q1 = a / np.sqrt(TAN) * x * np.exp(-(b * Rc / (x * H)) ** 1.3)
    q2 = 0.09 * np.exp(-(1.5 * Rc / H) ** 1.3)
    return np.minimum(q1, q2) * np.sqrt(G * H ** 3)


def runup(case, test):
    """Run-up record (highest wet bed above the still water), its peaks
    between the upcrossings of its mean, and the level exceeded by 2% of
    the waves (duration over T_m02 at the toe)."""
    pr = sf.params(case)
    fn = glob.glob(os.path.join(case, "postProcessing", "wettingDrying", "*", "shoreline.dat"))[0]
    d = np.loadtxt(fn)
    s = d[:, 0] >= pr["tStat"]
    t, r = d[s, 0], d[s, 2]
    up = np.where((r[:-1] < r.mean()) & (r[1:] >= r.mean()))[0]
    peaks = np.sort([r[a:b].max() for a, b in zip(up[:-1], up[1:])])[::-1]
    st = sf.stats(case, band=BAND)
    Tm = float(np.interp(-80.0 + 1300.0, st["x"], st["tm02"]))
    n = (t[-1] - t[0]) / Tm
    k = max(int(round(0.02 * n)) - 1, 0)
    return dict(t=t, r=r, peaks=peaks, nWaves=n, z2=peaks[k], zmax=peaks[0], Tm=Tm)


def overtopping(case):
    pr = sf.params(case)
    fn = glob.glob(os.path.join(case, "postProcessing", "discharge", "*", "discharge.dat"))[0]
    d = np.loadtxt(fn)
    w = pr["dx"]
    t, Q, V = d[:, 0], d[:, 1] / w, d[:, 2] / w
    s = t >= pr["tStat"]
    q = (V[s][-1] - V[s][0]) / (t[s][-1] - t[s][0])
    wet = Q[s] > 1e-4
    events = int(((~wet[:-1]) & wet[1:]).sum())
    back = -np.minimum(Q[s], 0).sum() * (t[1] - t[0])
    return dict(t=t, V=V, q=q, events=events, qmax=Q[s].max(), back=back)


def plot(out, root, opens=()):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(12.6, 3.5))
    lev = {t: sf.PETTEN[t]["level"] for t in ("104", "251")}
    toe = {t: toe_lab(t) for t in ("104", "251")}
    for t in toe:
        H, T = toe[t]
        Hf, Tf = toe_lab(t, 0.0038, 0.3)
        print(f"test {t}: toe, measured spectrum 0.04-0.3 Hz: Hm0 {H:.2f} m, Tm-1,0 {T:.1f} s, xi {xi(H, T):.2f};"
              f" from 0.0038 Hz: {Hf:.2f} m, {Tf:.1f} s")
        print(f"   2% run-up: Van Gent {runup_vangent(H, T):.2f} m, EurOtop {runup_eurotop(H, T):.2f} m"
              f" (with the long waves: {runup_vangent(Hf, Tf):.2f}, {runup_eurotop(Hf, Tf):.2f})")
    for o, t in zip(opens, ("104", "251")):
        H, T = toe_model(o)
        print(f"   model without structure, test {t}: Hm0 {H:.2f} m, Tm-1,0 {T:.1f} s")
    # run-up
    for name, t, col in (("ru104", "104", "C0-"), ("ru104_f2", "104", "C0--"), ("ov251_c12", "251", "C1-")):
        c = os.path.join(root, name)
        if not os.path.isdir(c):
            continue
        r = runup(c, t)
        H, T = toe[t]
        p = (np.arange(len(r["peaks"])) + 1) / r["nWaves"]
        ax[0].semilogx(100 * p, r["peaks"], col,
                       label=f"test {t[0]}.{t[1:]}, NHFOAM" + (", film 0.02 m" if name.endswith("_f2") else ""))
        ax[0].plot(2, runup_vangent(H, T), col[:2] + "s", ms=6, mfc="none")
        ax[0].plot(2, runup_eurotop(H, T), col[:2] + "^", ms=6, mfc="none")
        print(f"{name}: {len(r['peaks'])} run-up peaks, {r['nWaves']:.0f} waves (Tm02 {r['Tm']:.2f} s): "
              f"z2% {r['z2']:.2f} m, highest {r['zmax']:.2f} m; Van Gent {runup_vangent(H, T):.2f}, "
              f"EurOtop {runup_eurotop(H, T):.2f}; z2%/Hm0 {r['z2'] / H:.2f}")
    ax[0].plot([], [], "ks", mfc="none", label="Van Gent (2001)")
    ax[0].plot([], [], "k^", mfc="none", label="EurOtop (2018)")
    ax[0].axhline(12.0 - lev["251"], color="C1", ls=":", lw=0.8)
    ax[0].set_xlim(0.1, 100)
    ax[0].set_xlabel(r"exceeded by [\% of the waves]")
    ax[0].set_ylabel("run-up above the still water [m]")
    ax[0].legend(fontsize=7)
    # overtopping
    H, T = toe["251"]
    rc = np.linspace(0.6, 2.6, 60)
    qs = np.sqrt(G * H ** 3)
    ax[1].semilogy(rc, q_eurotop(H, T, rc * H) / qs, "k-", lw=1, label="EurOtop (2018), mean")
    ax[1].fill_between(rc, q_eurotop(H, T, rc * H, 0.023 - 1.64 * 0.003, 2.7 + 1.64 * 0.2) / qs,
                       q_eurotop(H, T, rc * H, 0.023 + 1.64 * 0.003, 2.7 - 1.64 * 0.2) / qs,
                       color="0.85", label="90\\% band")
    for name in ("ov251_c12", "ov251_c10", "ov251_c8", "ov251_c10_f2", "ov251_c8_f2"):
        c = os.path.join(root, name)
        if not os.path.isdir(c):
            continue
        Rc = float(name.split("_c")[1].split("_")[0]) - lev["251"]
        o = overtopping(c)
        thin = name.endswith("_f2")
        if o["q"] > 0:
            ax[1].plot(Rc / H, o["q"] / qs, "C0s" if thin else "C3o", mfc="none" if thin else "C3", ms=8 if thin else 5,
                       label={"ov251_c10": "NHFOAM, film 0.1 m", "ov251_c10_f2": "NHFOAM, film 0.02 m"}.get(name))
        ax[2].plot(o["t"], o["V"], "--" if thin else "-",
                   label=f"crest $+{Rc + lev['251']:g}$ m" + (", film 0.02 m" if thin else ""))
        print(f"{name}: Rc {Rc:.1f} m, Rc/Hm0 {Rc / H:.2f}: q {1000 * o['q']:.2f} l/s/m "
              f"(EurOtop {1000 * q_eurotop(H, T, Rc):.2f}, band "
              f"{1000 * q_eurotop(H, T, Rc, 0.023 - 1.64 * 0.003, 2.7 + 1.64 * 0.2):.2f}-"
              f"{1000 * q_eurotop(H, T, Rc, 0.023 + 1.64 * 0.003, 2.7 - 1.64 * 0.2):.2f}), "
              f"{o['events']} events, peak {o['qmax']:.2f} m2/s, flow back {o['back']:.3f} m2")
    ax[1].set_xlabel(r"$R_c/H_{m0}$")
    ax[1].set_ylabel(r"$q/\sqrt{gH_{m0}^3}$")
    ax[1].legend(fontsize=7)
    ax[2].set_xlabel(r"$t$ [s]")
    ax[2].set_ylabel(r"volume over the crest [m$^3$/m]")
    ax[2].set_yscale("symlog", linthresh=1.0)
    ax[2].legend(fontsize=7, loc="lower right", bbox_to_anchor=(1.0, 0.08))
    for a, tl in zip(ax, "abc"):
        a.set_title(f"({tl})", loc="left", fontsize=9)
        a.grid(alpha=0.3)
    fig.tight_layout()
    save(fig, out)


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build(sys.argv[2])
    else:
        plot(sys.argv[2], sys.argv[3], sys.argv[4:])
