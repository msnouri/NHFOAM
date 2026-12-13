#!/usr/bin/env python3
"""The skin friction of the sediment under waves (README 6.46): the log law
at the centre of the bottom cell (skinFriction bottomCell, the default)
against the log law at the edge of the wave boundary layer (skinFriction
wave).

On Ting & Kirby's beach, wetdry.tingkirby on the measured bed with the set
of 6.42 on a slip bed with Cd = 0.006 (README 6.45), 60 s, means from 40 s,
over sand of 0.2 mm that does not change the bed (pick-up function of van
Rijn two grains above the bed, his bedload, bedChange no), with the skin
friction of the sediment and the velocity of the bottom cell at 16 stations
(gaugeBedStress with sediment: tauSkin.dat):

    log5, wave5      five layers, skinFriction bottomCell and wave
    log10, wave10    ten layers

In a steady current (the flume of sediment.entrain, 10 m, 0.4 m deep, ten
layers, 0.5 m/s after a ramp of 5 s, 90 s):

    steady/log, steady/wave

usage: sand_waves.py build <dir> [names]   the cases and <dir>/Allrun
       sand_waves.py table <dir>           the tables of 6.46
       sand_waves.py plot <dir> <out.png>
       sand_waves.py trial <dir>           the weighting that was tried first,
                                           replayed on the records of <dir>
"""
import math
import os
import re
import sys

import numpy as np

import wetdry
import make_case as mc
import bed_stress as bs
import sediment as sd

T, NU, G, KAPPA = wetdry.TK_T, 1e-6, 9.81, 0.41
D50, S = 2e-4, 2.65
KS = 2.5 * D50
SGD = (S - 1) * G * D50
STATIONS = [-2.0] + bs.STATIONS
RUNS = {"log5": (5, "bottomCell"), "wave5": (5, "wave"),
        "log10": (10, "bottomCell"), "wave10": (10, "wave")}
STEADY = dict(sd.ENT, L=10.0, x0=2.0, endTime=90.0, ramp=5.0)
STEADY_NZ = 10
ALLRUN = """
runApplication blockMesh
NHFOAM 2>&1 | grep -E '^(Time = |Breaking columns:|Sediment:|End)|FATAL' > log.NHFOAM
gzip -f postProcessing/gauges/0/*.dat
touch done
"""


def sand(skin):
    d = dict(d50=D50, pickupHeight=2 * D50, bedload="vanRijn", bedChange="no")
    if skin != "bottomCell":
        d.update(skinFriction=skin, wavePeriod=T)
    return d


def build(top, names=None):
    import kflux_beaches as kb
    os.makedirs(top, exist_ok=True)
    for name, (nz, skin) in RUNS.items():
        if names and name not in names:
            continue
        case = os.path.join(top, name)
        wetdry.tingkirby(case, nz=nz, nPeriods=30, brk_model="hybrid",
                         brk_defaults=True, alpha=None, Cd=0.006,
                         rans=dict(noslip_bottom=False), averaging=40,
                         avg_fields=["k", "nut", "C", "shields"],
                         brk_extra=kb.KFLUX + kb.ROLLER, gauges=STATIONS,
                         records=True, sediment=sand(skin))
        mc.allrun(case, ALLRUN)
    for name in ("log", "wave"):
        if names and "steady/" + name not in names:
            continue
        case = os.path.join(top, "steady", name)
        p = STEADY
        sd.entrain(case, p, Nz=STEADY_NZ)
        if name == "wave":
            sd.edit(case, "constant/NHFOAMProperties", "    pickup           vanRijn;",
                    "    pickup           vanRijn;\n    skinFriction     wave;\n"
                    f"    wavePeriod       {T:g};")
        f = os.path.join(case, "system", "controlDict")
        txt = re.sub(r"\nwriteInterval\s+[^;]+;",
                     f"\nwriteInterval   {int(round(10 / p['dt']))};", open(f).read())
        open(f, "w").write(txt)
    with open(os.path.join(top, "Allrun"), "w") as f:
        f.write("#!/bin/sh\ncd \"${0%/*}\" || exit 1\nfor c in " + " ".join(RUNS)
                + " steady/log steady/wave\ndo\n    (cd $c && ./Allrun)\ndone\n")
    os.chmod(os.path.join(top, "Allrun"), 0o755)
    print("built", len(names or RUNS) + (0 if names else 2), "cases in", top)


# ---------------------------------------------------------------- records
def load(case):
    """the skin friction of the sediment over the density and the velocity of
    the bottom cell at the gauges (x components)"""
    d = os.path.join(case, "postProcessing", "gauges", "0")
    e = bs._table(os.path.join(d, "eta.dat"))
    s = bs._table(os.path.join(d, "tauSkin.dat"))
    n = min(len(e), len(s))
    x = bs.gauge_x(case)
    return dict(t=s[:n, 0], x=x, eta=e[:n, 1:1 + len(x)], tau=s[:n, 1::4],
                ub=s[:n, 3::4], h=wetdry.tk_depth(x, wetdry.tk_toe(case)),
                case=case, nz=bs.layers(case)[0])


def z1_of(r, j):
    """centre of the bottom cell above the bed at station j"""
    return np.maximum(r["h"][j] + r["eta"][:, j], 1e-6) / (2 * r["nz"])


def replay(r, j, law=sd.wave_skin_friction, **kw):
    """the law of skinFriction wave on the recorded velocity of the bottom
    cell at station j: the skin friction (x) and, with full, the rest"""
    return law(r["t"], r["ub"][:, j], z1_of(r, j), T, KS, **kw)


def weighted_skin_friction(t, u, z1, T, ks, periods=5.0, fmax=0.3):
    """The law that was tried first and is not in the solver: the friction
    factor weighted between the log law at the cell centre and the wave
    friction factor by the share of the mean in the velocity, as van der A
    et al. (2013) weigh theirs, on the velocity of the bottom cell,
    tau/rho = f_cw |u| u/2, f_cw = a f_c + (1 - a) f_w, a = |<u>|/(|<u>| +
    U_w), with U_w not below |u - <u>|/sqrt(2).  x components."""
    t, u = np.asarray(t, float), np.asarray(u, float)
    z1 = np.broadcast_to(np.asarray(z1, float), (len(t),))
    um, var, tw = 0.0, 0.0, 0.0
    tau = np.zeros(len(t))
    for n in range(len(t)):
        dt = t[n] - t[n - 1] if n else t[0]
        w = dt / min(tw + dt, periods * T)
        um += w * (u[n] - um)
        ut = u[n] - um
        var += w * (ut * ut - var)
        Uw = max(math.sqrt(2 * max(var, 0.0)), abs(ut) / math.sqrt(2.0))
        fc = 2 * (KAPPA / max(math.log(30 * z1[n] / ks), 1.0)) ** 2
        a = abs(um) / (abs(um) + Uw) if abs(um) + Uw > 1e-15 else 1.0
        fcw = a * fc + (1 - a) * sd.wave_friction_factor(Uw, T, ks, fmax=fmax)
        tau[n] = 0.5 * fcw * abs(u[n]) * u[n]
        tw += dt
    return tau


def bedload(tau):
    """bedload of van Rijn (1984) [m2/s] for the skin friction tau/rho, as
    the module takes it: 0.053 sqrt((s-1) g d50) d50 T^2.1/D*^0.3 along the
    stress, T = theta/theta_cr - 1"""
    dstar = D50 * ((S - 1) * G / NU ** 2) ** (1.0 / 3)
    thcr = 0.30 / (1 + 1.2 * dstar) + 0.055 * (1 - np.exp(-0.020 * dstar))
    Ts = np.maximum(np.abs(tau) / SGD / thcr - 1, 0)
    return np.sign(tau) * 0.053 * np.sqrt(SGD) * D50 * Ts ** 2.1 / dstar ** 0.3


def station(r, j, nper=10, tau=None):
    """means over the last periods at station j; tau: a skin friction in
    place of the recorded one"""
    m = bs.last(r, nper)
    tau = r["tau"][:, j] if tau is None else tau
    t, ub, tau, eta = r["t"][m], r["ub"][m, j], tau[m], r["eta"][m, j]
    e = lambda y, f: bs._ext(t, y, f, nper)
    Uw = 0.5 * (e(ub, np.max) - e(ub, np.min))
    rms = np.sqrt(2 * np.var(ub))
    return dict(x=r["x"][j], h=float(r["h"][j]), ubar=ub.mean(), uc=e(ub, np.max),
                ut=e(ub, np.min), Uw=Uw, rms=rms,
                thc=e(tau, np.max) / SGD, tht=-e(tau, np.min) / SGD,
                thbar=np.mean(np.abs(tau)) / SGD, qb=bedload(tau).mean(),
                fwh=0.5 * sd.wave_friction_factor(rms, T, KS), etabar=eta.mean(),
                z1=float(z1_of(r, j)[m].mean()))


def phase(r, j, nper=10, nb=200):
    """the Shields number with its sign and the velocity of the bottom cell
    over the last waves, each from its own upward zero crossing"""
    ph, e, u, s, l = bs.phase(r, j, nper, nb)
    return ph, u, s / SGD


def fields(case):
    """bottom cells: x, the running mean and amplitude of the velocity of
    the bottom cell at the end (skinFriction wave), the mean Shields number;
    columns: the mean suspended load [m], the depth-integrated volume
    concentration"""
    import longshore as ls
    t = ls.latest_time(case)
    C = ls.cell_centres(case, t)
    xr = np.round(C[:, 0], 6)
    ux = np.unique(xr)
    out = dict(x=ux)
    cm = ls._read_field(os.path.join(case, t, "CMean"))
    sm = ls._read_field(os.path.join(case, t, "shieldsMean"))
    em = ls._read_field(os.path.join(case, t, "etaMean"))
    nz, frac = bs.layers(case)
    h = wetdry.tk_depth(ux, wetdry.tk_toe(case))
    load_, shm, um, uw = (np.zeros(len(ux)) for _ in range(4))
    have = os.path.exists(os.path.join(case, t, "uBedVar"))
    if have:
        uv = ls._read_field(os.path.join(case, t, "uBedVar"))
        umf = ls._read_field(os.path.join(case, t, "uBedMean"))
    for i, x in enumerate(ux):
        m = np.where(xr == x)[0]
        b = m[np.argmin(C[m, 2])]
        D = max(em[b] + h[i], 0.0)
        load_[i] = cm[m].sum() * D / nz        # uniform layers
        shm[i] = sm[b]
        if have:
            uw[i] = np.sqrt(2 * max(uv[b], 0.0))
            um[i] = umf[b, 0]
    out.update(load=load_, shields=shm, um=um, uw=uw)
    return out


def steady(top):
    """Shields number of the bottom cells of the steady flume between 2 and
    8 m every 10 s: the option over the log law of the run without it"""
    import longshore as ls
    a, b = os.path.join(top, "steady", "log"), os.path.join(top, "steady", "wave")
    if not (os.path.isdir(os.path.join(a, "90")) and os.path.isdir(os.path.join(b, "90"))):
        return None
    C = ls.cell_centres(a, "90")
    xr = np.round(C[:, 0], 6)
    ux = np.unique(xr)
    bot = np.array([np.where(xr == x)[0][np.argmin(C[xr == x, 2])] for x in ux])
    m = (ux > 2.0) & (ux < 8.0)
    out = []
    for t in range(10, 100, 10):
        ref = ls._read_field(os.path.join(a, str(t), "shields"))[bot][m]
        sh = ls._read_field(os.path.join(b, str(t), "shields"))[bot][m]
        uv = ls._read_field(os.path.join(b, str(t), "uBedVar"))[bot][m]
        um = ls._read_field(os.path.join(b, str(t), "uBedMean"))[bot, 0][m]
        out.append((t, ref.mean(), sh.min(), sh.max(), (sh / ref).min(), (sh / ref).max(),
                    um.mean(), np.sqrt(2 * np.maximum(uv, 0)).max()))
    return out


def table(top):
    have = [n for n in RUNS if os.path.exists(os.path.join(top, n, "done"))]
    R = {n: load(os.path.join(top, n)) for n in have}
    S_ = {n: [station(R[n], j) for j in range(len(STATIONS))] for n in have}
    for n in have:
        k, e = bs.edges(os.path.join(top, n))
        nz, skin = RUNS[n]
        print(f"\n{n}: {nz} layers, skinFriction {skin}; seaward edge of breaking"
              f" {e[-10:].min():.2f}-{e[-10:].max():.2f} m")
        print("     x     h   z1[mm] | u_b mean crest trough [cm/s] half-range sqrt(2)rms |"
              " Shields crest trough mean|.| | crest sgd/u_c^2 | f_w/2 (sqrt(2)rms) |"
              " crest/(f_w/2 u_c^2) trough/(f_w/2 u_t^2) | bedload [1e-6 m2/s]")
        for d in S_[n]:
            cf = d["thc"] * SGD / d["uc"] ** 2
            tf = d["tht"] * SGD / d["ut"] ** 2
            print(f"  {d['x']:6.3f} {d['h']:5.3f} {1e3 * d['z1']:5.1f} | {100 * d['ubar']:6.2f}"
                  f" {100 * d['uc']:6.1f} {100 * d['ut']:6.1f} {100 * d['Uw']:5.1f}"
                  f" {100 * d['rms']:5.1f} | {d['thc']:.3f} {d['tht']:.3f} {d['thbar']:.3f} |"
                  f" {cf:.4f} | {d['fwh']:.4f} | {cf / d['fwh']:.2f} {tf / d['fwh']:.2f} |"
                  f" {1e6 * d['qb']:8.3f}")
    # the law on the velocity of the run without it: the two runs have the
    # same flow, so the replay must give the record of the run with it
    for a, b in (("log5", "wave5"), ("log10", "wave10")):
        if a not in R or b not in R:
            continue
        worst, dz, ratio = 0.0, [], []
        for j in range(len(STATIONS)):
            tau, more = replay(R[a], j, full=True)
            worst = max(worst, np.abs(tau[:, 0] - R[b]["tau"][:, j]).max()
                        / np.abs(R[b]["tau"][:, j]).max())
            m = bs.last(R[a], 10)
            L1 = np.log(30 * z1_of(R[a], j)[m] / KS)
            dz.append(1e3 * KS / 30 * np.exp(more[m, 2] * L1).mean())
            ratio.append(more[m, 2].mean())
        print(f"\nthe law replayed on the velocity of {a} against the record of {b}:"
              f" largest difference {worst:.1e} of the largest skin friction")
        print("   edge of the wave boundary layer z_d [mm] at the stations: "
              + " ".join(f"{v:.1f}" for v in dz))
        print("   L_d/L_1, the share of the mean velocity kept there:         "
              + " ".join(f"{v:.2f}" for v in ratio))
    # the two options and the two layer counts next to each other
    if all(n in S_ for n in RUNS):
        print("\ncrest Shields number: log law 5 / 10 layers, wave 5 / 10 layers;"
              " 10 over 5 layers for each; trough the same; mean bedload"
              " [1e-6 m2/s] the same four")
        for j in range(len(STATIONS)):
            a = [S_[n][j] for n in ("log5", "log10", "wave5", "wave10")]
            print(f"  {a[0]['x']:6.3f} | " + " ".join(f"{d['thc']:.3f}" for d in a)
                  + f" | {a[1]['thc'] / a[0]['thc']:.2f} {a[3]['thc'] / a[2]['thc']:.2f} | "
                  + " ".join(f"{d['tht']:.3f}" for d in a)
                  + f" | {a[1]['tht'] / a[0]['tht']:.2f} {a[3]['tht'] / a[2]['tht']:.2f} | "
                  + " ".join(f"{1e6 * d['qb']:8.3f}" for d in a))
    for n in have:
        f = fields(os.path.join(top, n))
        row = []
        for x0 in (2.0, 4.0, 5.945, 6.665, 7.275, 7.885, 8.495, 9.11, 9.725):
            i = int(np.argmin(abs(f["x"] - x0)))
            row.append(f"{x0:g}: {1e6 * f['load'][i]:.3f} ({f['shields'][i]:.3f})")
        print(f"\n{n}: mean suspended load [1e-6 m] (mean Shields number) at "
              + ", ".join(row))
        if RUNS[n][1] == "wave":
            row = []
            for x0 in (2.0, 4.0, 5.945, 6.665, 7.885, 9.11):
                i = int(np.argmin(abs(f["x"] - x0)))
                row.append(f"{x0:g}: U_w {100 * f['uw'][i]:.1f} mean {100 * f['um'][i]:.1f} cm/s")
            print("   running values at the end: " + "; ".join(row))
        for line in open(os.path.join(top, n, "log.NHFOAM")):
            if line.startswith("Sediment: suspended"):
                last = line
        print("   " + last.strip())
    # the start of the run and the guard on U_w, on the velocity of log5
    if "log5" in R:
        r = R["log5"]
        m = bs.last(r, 10)
        print("\nlog5 replayed: largest |Shields| of the run over the larger of crest and"
              " trough of the last 10 waves: U_w not below 0.5 |u - <u>| (the option),"
              " no bound; the same of the log law | crest of the last 10 waves, bound"
              " over no bound")
        for j in range(len(STATIONS)):
            row, cr = [], []
            for g in (0.5, 0.0):
                tau = replay(r, j, guard=g)[:, 0]
                c = bs._ext(r["t"][m], tau[m], np.max, 10)
                big = max(c, -bs._ext(r["t"][m], tau[m], np.min, 10))
                row.append(np.abs(tau).max() / big)
                cr.append(c)
            tl = r["tau"][:, j]
            bl = max(bs._ext(r["t"][m], tl[m], np.max, 10), -bs._ext(r["t"][m], tl[m], np.min, 10))
            print(f"  {r['x'][j]:6.3f} | {row[0]:5.2f} {row[1]:5.2f} {np.abs(tl).max() / bl:5.2f}"
                  f" | {cr[0] / cr[1]:.3f}")
    st = steady(top)
    if st:
        print("\nsteady current: t [s] | Shields log law | wave min max | over the log law"
              " min max | running mean [m/s] | U_w [mm/s]")
        for row in st:
            print(f"  {row[0]:3d} | {row[1]:.4f} | {row[2]:.4f} {row[3]:.4f} | {row[4]:.3f}"
                  f" {row[5]:.3f} | {row[6]:.4f} | {1e3 * row[7]:.2f}")


def trial(top):
    """the weighting that was tried first, by its law in Python"""
    z1 = 0.5 * STEADY["h"] / STEADY_NZ
    fc = 2 * (KAPPA / math.log(30 * z1 / KS)) ** 2
    print(f"friction factor weighted by the share of the current: f_c = {fc:.5f} at"
          f" z1 = {100 * z1:g} cm, T = {T:g} s, sand of {1e3 * D50:g} mm")
    for Uc in (0.5, 0.1):
        print(f"  current {Uc:g} m/s: U_w/U_c | f_w | f_cw/f_c | the edge law: largest"
              " stress over the log law of the current, mean stress over it")
        for q in (0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0):
            Uw = q * Uc
            fw = sd.wave_friction_factor(Uw, T, KS)
            a = Uc / (Uc + Uw)
            L1 = math.log(30 * z1 / KS)
            Ld = min(L1, KAPPA * math.sqrt(2 / fw))
            ph = np.linspace(0, 2 * np.pi, 721)[:-1]
            ud = Uc * Ld / L1 + Uw * np.cos(ph)
            tau = (KAPPA / Ld) ** 2 * np.abs(ud) * ud
            print(f"    {q:6.3f} | {fw:.4f} | {(a * fc + (1 - a) * fw) / fc:5.2f} |"
                  f" {tau.max() / (0.5 * fc * Uc ** 2):6.2f} {tau.mean() / (0.5 * fc * Uc ** 2):6.2f}")
    t = 0.02 * np.arange(1, 12001)
    u = STEADY["U"] * np.minimum(t / STEADY["ramp"], 1.0)
    a = weighted_skin_friction(t, u, z1, T, KS)
    b = sd.wave_skin_friction(t, u, z1, T, KS)[:, 0]
    print("a current of 0.5 m/s after a ramp of 5 s, over the log law: t [s] | weighted |"
          " the edge law")
    for tt in (10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 130, 150, 180, 240):
        n = int(round(tt / 0.02)) - 1
        ref = 0.5 * fc * u[n] ** 2
        print(f"  {tt:4d} | {a[n] / ref:.3f} | {b[n] / ref:.3f}")
    for name in ("log5", "log10"):
        if not os.path.exists(os.path.join(top, name, "done")):
            continue
        r = load(os.path.join(top, name))
        print(f"\nthe velocity of {name}: Shields crest trough of the weighting | crest over"
              " f_w/2 u_c^2 | mean bedload [1e-6 m2/s] | the edge law the same")
        for j in range(len(STATIONS)):
            w = station(r, j, tau=replay(r, j, law=weighted_skin_friction))
            e = station(r, j, tau=replay(r, j)[:, 0])
            f = lambda d: (f"{d['thc']:.3f} {d['tht']:.3f} |"
                           f" {d['thc'] * SGD / d['uc'] ** 2 / d['fwh']:.2f} | {1e6 * d['qb']:7.3f}")
            print(f"  {r['x'][j]:6.3f} | {f(w)} | {f(e)}")


def plot(top, out):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    have = [n for n in RUNS if os.path.exists(os.path.join(top, n, "done"))]
    R = {n: load(os.path.join(top, n)) for n in have}
    S_ = {n: [station(R[n], j) for j in range(len(STATIONS))] for n in have}
    sty = {"log5": ("C3", "--", "log law at the cell centre, 5 layers"),
           "log10": ("C1", ":", "log law at the cell centre, 10 layers"),
           "wave5": ("C0", "-", "edge of the wave boundary layer, 5 layers"),
           "wave10": ("C2", "-.", "edge of the wave boundary layer, 10 layers")}
    fig, ax = plt.subplots(2, 3, figsize=(11.0, 6.2))
    for i, x0 in enumerate((4.0, 7.885)):
        j = int(np.argmin(abs(np.array(STATIONS) - x0)))
        for n in have:
            c, ls_, lab = sty[n]
            ph, u, th = phase(R[n], j)
            ax[0, i].plot(ph, th, color=c, ls=ls_, lw=1.3, label=lab)
        ax[0, i].axhline(0, color="0.6", lw=0.6)
        ax[0, i].set_xlim(0, 1)
        ax[0, i].set_xlabel("$t/T$ from the upward zero crossing")
        ax[0, i].set_title(f"({'ab'[i]}) $x$ = {x0:g} m", loc="left", fontsize=9)
    ax[0, 0].set_ylabel(r"Shields number, signed")
    x = np.array(STATIONS)
    for n in have:
        c, ls_, lab = sty[n]
        ax[0, 2].plot(x, [d["thc"] for d in S_[n]], color=c, ls=ls_, lw=1.3, marker="o", ms=2.5)
        ax[1, 0].plot(x, [d["thc"] * SGD / d["uc"] ** 2 / d["fwh"] for d in S_[n]],
                      color=c, ls=ls_, lw=1.3, marker="o", ms=2.5)
        ax[1, 1].plot(x, [1e6 * d["qb"] for d in S_[n]], color=c, ls=ls_, lw=1.3,
                      marker="o", ms=2.5)
        f = fields(os.path.join(top, n))
        m = (f["x"] > -2.5) & (f["x"] < 10.5)
        ax[1, 2].plot(f["x"][m], 1e6 * f["load"][m], color=c, ls=ls_, lw=1.3)
    ax[0, 2].set_ylabel(r"Shields number at the crest")
    ax[0, 2].set_title("(c)", loc="left", fontsize=9)
    ax[1, 0].axhline(1, color="0.6", lw=0.6)
    ax[1, 0].set_ylabel(r"crest skin friction over $\frac{1}{2} f_w u_c^2$")
    ax[1, 0].set_ylim(0, 1.8)
    ax[1, 0].set_title("(d)", loc="left", fontsize=9)
    ax[1, 1].axhline(0, color="0.6", lw=0.6)
    ax[1, 1].set_ylabel(r"mean bedload [$10^{-6}$ m$^2$/s]")
    ax[1, 1].set_title("(e)", loc="left", fontsize=9)
    ax[1, 2].set_ylabel(r"mean suspended load [$10^{-6}$ m]")
    ax[1, 2].set_title("(f)", loc="left", fontsize=9)
    for a in (ax[0, 2], ax[1, 0], ax[1, 1], ax[1, 2]):
        a.set_xlabel("$x$ [m]")
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, fontsize=8, ncol=4, loc="lower center", frameon=False)
    fig.tight_layout(rect=(0, 0.045, 1, 1))
    save(fig, out)
    plt.close(fig)


if __name__ == "__main__":
    if len(sys.argv) >= 3 and sys.argv[1] == "build":
        build(os.path.abspath(sys.argv[2]), sys.argv[3:])
    elif len(sys.argv) == 3 and sys.argv[1] == "table":
        table(os.path.abspath(sys.argv[2]))
    elif len(sys.argv) == 3 and sys.argv[1] == "trial":
        trial(os.path.abspath(sys.argv[2]))
    elif len(sys.argv) == 4 and sys.argv[1] == "plot":
        plot(os.path.abspath(sys.argv[2]), sys.argv[3])
    else:
        sys.exit(__doc__)
