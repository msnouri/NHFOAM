#!/usr/bin/env python3
"""The bed under the k-omega closure on Ting & Kirby's beach (README 6.45):
the bed shear stress of a slip bed with the quadratic friction and of the
wall functions on a no-slip bed, next to the laminar boundary layer under
the same near-bed velocity, and the breaking point against the friction.

All runs are wetdry.tingkirby on the measured bed with the present default
breaking set and the closure kOmegaLF, 60 s, means from 40 s, with the
velocity and the bed shear stress of the solver at 15 stations
(gaugeVelocity, gaugeBedStress). Runs (five uniform layers unless noted):

    sl0, sl15, sl30, sl, sl120   slip bed, Cd = 0, 0.0015, 0.003, 0.006, 0.012
    ns        wall functions on a no-slip bed
    nscd      ns with the quadratic friction Cd = 0.006 as well
    nsg       ns with the lowest fifth of the depth in five cells that grow
              by a factor 8 from the bed, four uniform layers above
    sl0_10, sl10, ns10   sl0, sl and ns with ten layers
    set_sl, set_ns   the set of 6.42 (kSurfaceFlux 0.05 and the roller with
              its mass flux, stress and momentum flux) on the slip bed with
              Cd = 0.006 and on the no-slip bed
    hs10_kw_cd, hs10_set_cd   Hansen & Svendsen's beach, ten layers, the
              closure alone and the set on a slip bed with Cd = 0.006

usage: bed_stress.py build <dir>      the cases and <dir>/Allrun
       bed_stress.py table <dir> [hs.txt]    the tables of 6.45; hs.txt: x,
                    H, mean level of Hansen & Svendsen's test 061071, for
                    the two runs on that beach
       bed_stress.py plot <dir> <stress.png> <edge.png>
"""
import gzip
import os
import re
import sys

import numpy as np

import wetdry
import make_case as mc

T, NU, G, KAPPA = wetdry.TK_T, 1e-6, 9.81, 0.41
STATIONS = [1.0, 2.0, 3.0, 4.0, 5.0, 5.5, 5.945, 6.2, 6.4, 6.665, 7.275,
            7.885, 8.495, 9.11, 9.725]
# name: (no-slip bed, Cd, layers (0: the graded ones), set of 6.42)
RUNS = {
    "sl0": (False, 0.0, 5, False),
    "sl15": (False, 0.0015, 5, False),
    "sl30": (False, 0.003, 5, False),
    "sl": (False, 0.006, 5, False),
    "sl120": (False, 0.012, 5, False),
    "ns": (True, 0.0, 5, False),
    "nscd": (True, 0.006, 5, False),
    "nsg": (True, 0.0, 0, False),
    "sl0_10": (False, 0.0, 10, False),
    "sl10": (False, 0.006, 10, False),
    "ns10": (True, 0.0, 10, False),
    "set_sl": (False, 0.006, 5, True),
    "set_ns": (True, 0.0, 5, True),
}
HS_RUNS = {"hs10_kw_cd": "kw", "hs10_set_cd": "kwrk"}
GRADING = "((0.2 5 8) (0.8 4 1))"
ALLRUN = """
runApplication blockMesh
NHFOAM 2>&1 | grep -E '^(Time = |Breaking columns:|Bottom friction|End)|FATAL' > log.NHFOAM
gzip -f postProcessing/gauges/0/*.dat
touch done
"""


def build(top):
    import kflux_beaches as kb
    os.makedirs(top, exist_ok=True)
    for name, (noslip, Cd, nz, full) in RUNS.items():
        case = os.path.join(top, name)
        extra = (kb.KFLUX + kb.ROLLER) if full else ""
        wetdry.tingkirby(case, nz=nz or 9, nPeriods=30,
                         brk_model="hybrid", brk_defaults=True, alpha=None,
                         Cd=Cd, rans=dict(noslip_bottom=noslip), averaging=40,
                         avg_fields=["k", "nut", "omega"], brk_extra=extra,
                         gauges=STATIONS, records=True,
                         zgrade=1.0 if nz else GRADING)
        mc.allrun(case, ALLRUN)
    for name, run in HS_RUNS.items():
        case = os.path.join(top, name)
        mc.hansen_svendsen_case(case, nLayers=10, theory="streamFunction",
                                brk_text=kb.BRK[run])
        mc.rans_files(case, noslip_bottom=False)
        f = os.path.join(case, "constant", "NHFOAMProperties")
        with open(f, "a") as fh:
            fh.write("\nbottomFriction\n{\n    Cd          0.006;\n}\n")
        mc.allrun(case, ALLRUN)
    names = list(RUNS) + list(HS_RUNS)
    with open(os.path.join(top, "Allrun"), "w") as f:
        f.write("#!/bin/sh\ncd \"${0%/*}\" || exit 1\nfor c in " + " ".join(names)
                + "\ndo\n    (cd $c && ./Allrun)\ndone\n")
    os.chmod(os.path.join(top, "Allrun"), 0o755)
    print("built", len(names), "cases in", top)


# ---------------------------------------------------------------- records
def _open(p):
    return gzip.open(p + ".gz", "rt") if os.path.exists(p + ".gz") else open(p)


def _table(p):
    with _open(p) as f:
        rows = [l.split() for l in f if not l.startswith("#")]
    n = len(rows[0])
    return np.array([r for r in rows if len(r) == n], float)


def gauge_x(case):
    txt = open(os.path.join(case, "constant", "NHFOAMProperties")).read()
    blk = txt[txt.index("gauges"):]
    blk = blk[:blk.index("}")]
    return np.array([float(m.group(1))
                     for m in re.finditer(r"G\d+\s+\(([-\d.e]+)", blk)])


def layers(case):
    """number of layers and the share of the depth of the bottom cell"""
    txt = open(os.path.join(case, "system", "blockMeshDict")).read()
    m = re.search(r"\(\d+ \d+ (\d+)\) simpleGrading \(1 [\d.]+ (.+)\)\n", txt)
    nz, g = int(m.group(1)), m.group(2).strip()
    if g.startswith("(("):
        frac = 0.0
        for share, n, ratio in re.findall(r"\(([\d.]+) (\d+) ([\d.]+)\)", g):
            share, n, ratio = float(share), int(n), float(ratio)
            r = ratio ** (1.0 / (n - 1)) if n > 1 else 1.0
            first = share / n if abs(r - 1) < 1e-12 else share * (r - 1) / (r ** n - 1)
            frac = first
            break
        return nz, frac
    return nz, 1.0 / nz


def load(case):
    d = os.path.join(case, "postProcessing", "gauges", "0")
    e = _table(os.path.join(d, "eta.dat"))
    u = _table(os.path.join(d, "U.dat"))
    s = _table(os.path.join(d, "tauBed.dat"))
    n = min(len(e), len(u), len(s))
    x = gauge_x(case)
    return dict(t=e[:n, 0], x=x, eta=e[:n, 1:1 + len(x)], um=u[:n, 1::6],
                ut=u[:n, 3::6], ub=u[:n, 5::6], tau=s[:n, 1::2],
                h=wetdry.tk_depth(x, wetdry.tk_toe(case)), case=case)


def laminar(t, u, nu=NU):
    """Bed shear stress over the density of the laminar boundary layer under
    the velocity u(t) above it, periodic over the record: each harmonic
    U cos(wt) carries sqrt(nu w) U cos(wt + pi/4), the mean nothing"""
    n = len(u)
    w = 2 * np.pi * np.fft.rfftfreq(n, d=(t[-1] - t[0]) / (n - 1))
    return np.fft.irfft(np.sqrt(1j * w * nu) * np.fft.rfft(u), n)


def last(r, nper=10):
    t = r["t"]
    return (t > t[-1] - nper * T + 1e-9) & (t <= t[-1] + 1e-9)


def _ext(t, y, f, nper):
    k = np.minimum(((t - t[0]) / T).astype(int), nper - 1)
    return np.mean([f(y[k == i]) for i in range(nper)])


def station(r, j, nper=10):
    """means over the last periods at station j: the velocity of the bottom
    cell (mean, crest, trough), the bed shear stress of the run and of the
    laminar boundary layer under that velocity (crest, trough, mean)"""
    m = last(r, nper)
    t, ub, tau, eta = r["t"][m], r["ub"][m, j], r["tau"][m, j], r["eta"][m, j]
    lam = laminar(t, ub)
    e = lambda y, f: _ext(t, y, f, nper)
    return dict(x=r["x"][j], h=float(r["h"][j]), H=e(eta, np.max) - e(eta, np.min),
                ubar=ub.mean(), uc=e(ub, np.max), ut=e(ub, np.min),
                tbar=tau.mean(), tc=e(tau, np.max), tt=e(tau, np.min),
                lc=e(lam, np.max), lt=e(lam, np.min),
                etabar=eta.mean())


def phase(r, j, nper=10, nb=200):
    """averages over the last waves at station j, each wave taken from its
    own upward zero crossing of the surface over one period: phase, eta,
    u_b, tau and the laminar tau"""
    m = last(r, nper + 2)
    t, ub, tau, eta = r["t"][m], r["ub"][m, j], r["tau"][m, j], r["eta"][m, j]
    lam = laminar(t, ub)
    d = eta - eta.mean()
    # the crossing ahead of each crest
    k = np.where((d[:-1] < 0) & (d[1:] >= 0))[0]
    crest = [np.argmax(np.where((t >= t[0] + i * T) & (t < t[0] + (i + 1) * T), eta, -np.inf))
             for i in range(1, nper + 1)]
    ph = (np.arange(nb) + 0.5) / nb
    out = np.zeros((4, nb))
    n = 0
    for c in crest:
        up = k[k < c]
        if not len(up) or t[up[-1]] + T > t[-1]:
            continue
        t0 = t[up[-1]]
        for i, y in enumerate((eta, ub, tau, lam)):
            out[i] += np.interp(t0 + ph * T, t, y)
        n += 1
    out /= max(n, 1)
    return ph, out[0], out[1], out[2], out[3]


def edges(case, period=T):
    """seaward edge of the breaking columns in each wave period"""
    per, tt = {}, None
    with _open(os.path.join(case, "log.NHFOAM")) as f:
        for l in f:
            if l.startswith("Time ="):
                tt = float(l.split()[2])
            elif l.startswith("Breaking columns:") and " in (" in l:
                p = int(tt // period)
                per[p] = min(per.get(p, 1e9), float(l.split("in (")[1].split()[0]))
    k = sorted(per)
    return np.array(k), np.array([per[i] for i in k])


# ---------------------------------------------------- friction factors
def fw_soulsby(Uw, d50=None, nu=NU, period=T):
    """Wave friction factor after Soulsby (1997) and Soulsby & Clarke
    (2005): the larger of the rough one, 1.39 (A/z0)^-0.52 with z0 = d50/12,
    and the smooth one, 2 Re^-0.5 for Re = Uw A/nu up to 1.5e5 (laminar) and
    0.0521 Re^-0.187 above; d50 None: the smooth one alone"""
    A = Uw * period / (2 * np.pi)
    Re = Uw * A / nu
    fs = np.where(Re <= 1.5e5, 2 * Re ** -0.5, 0.0521 * Re ** -0.187)
    if d50 is None:
        return fs
    return np.maximum(1.39 * (A / (d50 / 12.0)) ** -0.52, fs)


def cd_log(z1, ks):
    """drag coefficient of the log law at the height z1, [kappa/ln(30 z1/ks)]^2,
    as the sediment module and bottomFriction ks take it at the centre of
    the bottom cell"""
    return (KAPPA / np.maximum(np.log(30 * z1 / ks), 1.0)) ** 2


# ------------------------------------------------------------------ tables
def hs_table(top, labfile):
    """Hansen & Svendsen's beach: largest height, seaward edge of breaking
    and the rms difference of the wave height before 7 m and after 8.3 m"""
    import kflux_beaches as kb
    lab = np.loadtxt(labfile)
    lx, lH = lab[:, 0], lab[:, 1]
    pre, post = lx < 7.0, lx > 8.3
    for name in HS_RUNS:
        case = os.path.join(top, name)
        if not os.path.exists(os.path.join(case, "done")):
            continue
        xs, H = kb.hs_heights(case)
        d = np.interp(lx, xs, H) - lH
        i = np.argmax(np.where(xs < 9.5, H, 0))
        e0, e1 = kb.hs_edge(case)
        print(f"{name}: largest H {100 * H[i]:.1f} cm at {xs[i]:.2f} m (lab 10.4 at"
              f" 8.22); edge {e0:.2f}-{e1:.2f} m; rms < 7 m"
              f" {100 * np.sqrt(np.mean(d[pre] ** 2)):.2f} ({100 * d[pre].mean():+.2f}),"
              f" > 8.3 m {100 * np.sqrt(np.mean(d[post] ** 2)):.2f}"
              f" ({100 * d[post].mean():+.2f}) cm")


def table(top):
    have = [n for n in RUNS if os.path.exists(os.path.join(top, n, "done"))]
    R = {n: load(os.path.join(top, n)) for n in have}
    S = {n: [station(R[n], j) for j in range(len(STATIONS))] for n in have}

    print("seaward edge of breaking in the last ten periods [m], and in the"
          " first two breaking periods")
    for n in have:
        k, e = edges(os.path.join(top, n))
        print(f"  {n:8s} {e[-10:].min():.2f}-{e[-10:].max():.2f}  (first {e[0]:.2f} {e[1]:.2f})")

    for n in have:
        nz, frac = layers(os.path.join(top, n))
        print(f"\n{n}: {nz} layers, bottom cell {100 * frac:.2f}% of the depth")
        print("     x     h     H | u_b mean crest trough [cm/s] | tau/rho crest trough"
              " mean [1e-4 m2/s2] | laminar crest trough | tau_c/u_c^2 tau_t/u_t^2"
              " | laminar/u_c^2 | tau/laminar crest trough")
        for d in S[n]:
            cc = d["tc"] / d["uc"] ** 2 if d["tc"] else 0
            ct = -d["tt"] / d["ut"] ** 2 if d["tt"] else 0
            print(f"  {d['x']:6.3f} {d['h']:5.3f} {100 * d['H']:5.1f} | {100 * d['ubar']:6.2f}"
                  f" {100 * d['uc']:6.1f} {100 * d['ut']:6.1f} | {1e4 * d['tc']:6.2f}"
                  f" {1e4 * d['tt']:6.2f} {1e4 * d['tbar']:7.3f} | {1e4 * d['lc']:6.2f}"
                  f" {1e4 * d['lt']:6.2f} | {cc:.4f} {ct:.4f} | {d['lc'] / d['uc'] ** 2:.4f}"
                  f" | {d['tc'] / d['lc']:.2f} {d['tt'] / d['lt']:.2f}")

    # the log law of the sediment module at the centre of the bottom cell
    # against the wave friction factor, with the velocities of the slip bed
    ref = "set_sl" if "set_sl" in S else ("sl" if "sl" in S else None)
    if ref:
        print(f"\nskin friction on sand under the velocities of {ref}: half the wave"
              " friction factor of Soulsby (1997) against the log law at the"
              " centre of the bottom cell, [0.41/ln(30 z1/ks)]^2, ks = 2.5 d50")
        print("     x     h   U_w [cm/s]  Re     f_w/2 smooth | d50 0.2 mm: A/ks f_w/2,"
              " log law with 5, 10, 20 layers and with z1 = 2 mm (ratio to f_w/2)")
        for d in S[ref]:
            Uw = 0.5 * (d["uc"] - d["ut"])
            A = Uw * T / (2 * np.pi)
            D = d["h"] + d["etabar"]
            d50 = 2e-4
            fr = 0.5 * float(fw_soulsby(Uw, d50))
            row = (f"  {d['x']:6.3f} {d['h']:5.3f} {100 * Uw:6.1f} {Uw * A / NU:8.0f}"
                   f" {0.5 * float(fw_soulsby(Uw)):.4f} | {A / (2.5 * d50):5.0f} {fr:.4f}")
            for z1 in (D / 10, D / 20, D / 40, 0.002):
                c = float(cd_log(z1, 2.5 * d50))
                row += f"  {c:.4f} ({c / fr:.2f})"
            print(row)


# ------------------------------------------------------------------- plots
def plot(top, out_stress, out_edge):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt

    have = [n for n in RUNS if os.path.exists(os.path.join(top, n, "done"))]
    R = {n: load(os.path.join(top, n)) for n in have}

    # (1) velocity of the bottom cell and bed shear stress over a period
    xs = [4.0, 6.665, 8.495]
    runs = [("sl", "C0", "-", r"slip bed, $C_d = 0.006$"),
            ("ns", "C3", "--", "no-slip bed, wall functions"),
            ("nsg", "C2", "-.", "no-slip bed, bottom cell 1.1\\% of the depth")]
    runs = [r for r in runs if r[0] in R]
    fig, ax = plt.subplots(2, len(xs), figsize=(10.5, 5.9), sharex=True)
    for i, x0 in enumerate(xs):
        j = int(np.argmin(abs(np.array(STATIONS) - x0)))
        for n, c, ls, lab in runs:
            ph, e, u, s, l = phase(R[n], j)
            ax[0, i].plot(ph, 100 * u, color=c, ls=ls, lw=1.3, label=lab)
            ax[1, i].plot(ph, 1e4 * s, color=c, ls=ls, lw=1.3, label=lab)
            if n == "sl":
                ax[1, i].plot(ph, 1e4 * l, color="k", lw=0.9,
                              label="laminar boundary layer, velocity of the slip bed")
        ax[0, i].set_title(f"$x$ = {x0:g} m, $h$ = {100 * float(R[runs[0][0]]['h'][j]):.1f} cm")
        ax[1, i].set_xlabel("$t/T$ from the upward zero crossing")
        for a in ax[:, i]:
            a.axhline(0, color="0.6", lw=0.6)
            a.set_xlim(0, 1)
    ax[0, 0].set_ylabel("velocity of the bottom cell $u_b$ [cm/s]")
    ax[1, 0].set_ylabel(r"$\tau_b/\rho$ [$10^{-4}$ m$^2$/s$^2$]")
    h, l = ax[1, 0].get_legend_handles_labels()
    fig.legend(h, l, fontsize=8, ncol=4, loc="lower center", frameon=False)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    save(fig, out_stress)
    plt.close(fig)

    # (2) the breaking point against the friction, the crest stress and the
    # mean velocity of the bottom cell along the beach
    S = {n: [station(R[n], j) for j in range(len(STATIONS))] for n in have}
    E = {n: edges(os.path.join(top, n)) for n in have}
    fig, ax = plt.subplots(2, 2, figsize=(9.6, 6.6))
    ax = ax.ravel()
    sty = {"sl0": ("C4", ":", r"slip, $C_d = 0$"),
           "sl15": ("C1", "-.", r"slip, $C_d = 0.0015$"),
           "ns": ("C3", "--", "no-slip, wall functions"),
           "sl": ("C0", "-", r"slip, $C_d = 0.006$"),
           "nscd": ("C5", "--", r"no-slip and $C_d = 0.006$"),
           "nsg": ("C2", "-.", "no-slip, thin bottom cell")}
    for n, (c, ls, lab) in sty.items():
        if n not in R:
            continue
        k, e = E[n]
        ax[0].plot((k + 1) * T, e, color=c, ls=ls, lw=1.2, label=lab)
        x = np.array([d["x"] for d in S[n]])
        cc = np.array([d["tc"] / d["uc"] ** 2 for d in S[n]])
        if n != "sl0":
            ax[2].plot(x, 1e3 * cc, color=c, ls=ls, lw=1.2, marker="o", ms=2.5)
        ax[3].plot(x, 100 * np.array([d["ubar"] for d in S[n]]), color=c, ls=ls,
                   lw=1.2, marker="o", ms=2.5)
    ax[0].axhline(6.40, color="k", lw=0.7)
    ax[0].text(61.5, 6.415, "measured", fontsize=8, ha="right")
    ax[0].set_xlabel("$t$ [s]")
    ax[0].set_ylabel("seaward edge of breaking [m]")
    ax[0].set_ylim(5.7, 7.25)
    ax[0].legend(fontsize=7.5, ncol=2, loc="upper left")

    # the edge of the last ten periods against the friction coefficient: the
    # slip beds at their Cd, the wall functions at their stress over the
    # square of the velocity at the crest before breaking
    cds, lo, hi, mid = [], [], [], []
    for n in ("sl0", "sl15", "sl30", "sl", "sl120"):
        if n in E:
            e = E[n][1][-10:]
            cds.append(RUNS[n][1]); lo.append(e.min()); hi.append(e.max()); mid.append(e.mean())
    cds, lo, hi, mid = map(np.array, (cds, lo, hi, mid))
    ax[1].errorbar(1e3 * cds, mid, yerr=[mid - lo, hi - mid], color="C0", marker="o",
                   ms=4, lw=1.2, capsize=2.5, label="slip bed")
    for n, c, mk, lab in (("ns", "C3", "s", "no-slip, wall functions"),
                          ("nscd", "C5", "D", r"no-slip and $C_d = 0.006$")):
        if n in E:
            e = E[n][1][-10:]
            cc = np.mean([d["tc"] / d["uc"] ** 2 for d in S[n] if d["x"] <= 5.0])
            ax[1].errorbar([1e3 * cc], [e.mean()], yerr=[[e.mean() - e.min()], [e.max() - e.mean()]],
                           color=c, marker=mk, ms=4, capsize=2.5, ls="none", label=lab)
    ax[1].axhline(6.40, color="k", lw=0.7)
    ax[1].text(12.2, 6.415, "measured", fontsize=8, ha="right")
    ax[1].set_xlabel(r"$10^3\,\tau_b/(\rho u_b^2)$ at the crest before breaking")
    ax[1].set_ylabel("seaward edge, last ten periods [m]")
    ax[1].set_xlim(-0.5, 12.5)
    ax[1].legend(fontsize=7.5, loc="lower right")

    if "sl" in S:
        x = np.array([d["x"] for d in S["sl"]])
        ax[2].plot(x, 1e3 * np.array([d["lc"] / d["uc"] ** 2 for d in S["sl"]]),
                   color="k", lw=0.9, marker="s", ms=2.5,
                   label="laminar boundary layer under the\nvelocity of the slip bed")
        ax[2].legend(fontsize=7.5, loc="upper left")
    ax[2].set_xlabel("$x$ [m]")
    ax[2].set_ylabel(r"$10^3\,\tau_b/(\rho u_b^2)$ at the crest")
    ax[2].set_ylim(0, 18)
    ax[3].set_xlabel("$x$ [m]")
    ax[3].set_ylabel("mean velocity of the bottom cell [cm/s]")
    for a, l in zip(ax, "abcd"):
        a.set_title(f"({l})", loc="left", fontsize=9)
    fig.tight_layout()
    save(fig, out_edge)
    plt.close(fig)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "build":
        build(os.path.abspath(sys.argv[2]))
    elif len(sys.argv) in (3, 4) and sys.argv[1] == "table":
        table(os.path.abspath(sys.argv[2]))
        if len(sys.argv) == 4:
            print()
            hs_table(os.path.abspath(sys.argv[2]), sys.argv[3])
    elif len(sys.argv) == 5 and sys.argv[1] == "plot":
        plot(os.path.abspath(sys.argv[2]), sys.argv[3], sys.argv[4])
    else:
        sys.exit(__doc__)
