#!/usr/bin/env python3
"""The suspended load under waves with the near-bed mixing of the waves
(waveMixing; README 6.47).

Settings of the sediment, all with skinFriction wave and a bed that does
not change:

    roff    reference concentration of van Rijn (1984) at 1 cm, without
            waveMixing
    ref     the same with waveMixing and van Rijn's limits of the mixing
            layer (0.1 m, half the depth at most)
    rthin   the same with a layer of twice the wave boundary layer
            (waveMixingLayerMin 0)
    off     pick-up function of van Rijn (1984) two grains above the bed,
            without waveMixing (the module of 6.46)
    pick    that pick-up function with waveMixing

Runs:

    f_<set>_<nz>   regular waves of 2 s and 0.12 m in a flat flume of 0.4 m
                   depth, no turbulence model, 40 s, 5 to 40 layers
    b_<set>_<nz>   Ting & Kirby's beach as in 6.46 (sand_waves.py), 60 s
    s_<name>       the pick-up flume of van Rijn (1986) of 6.24, a steady
                   current: r_ref, r_mean, r_mix with the reference
                   concentration at 5 mm and p_ref, p_mean, p_mix with the
                   pick-up function at 2 d50, each as the module was, with
                   waveMixing and waveMixingCoeff 0 (the bottom cell with
                   the load of its profile alone) and with waveMixing

usage: wave_mixing.py build <dir> [names]   the cases and <dir>/Allrun
       wave_mixing.py table <dir>           the tables of 6.47
       wave_mixing.py plot <dir> <out.png> [<dir of sand_waves.py>]
                                            (its runs wave5 and wave10, the
                                            beach without the mixing)
"""
import math
import os
import sys

import numpy as np

import wetdry
import make_case as mc
import bed_stress as bs
import sediment as sd
import sand_waves as sw

T, NU, G = wetdry.TK_T, 1e-6, 9.81
D50, S = sw.D50, sw.S
KS, SGD = sw.KS, sw.SGD
A_PICK, A_REF = 2 * D50, 0.01
DSTAR = D50 * ((S - 1) * G / NU ** 2) ** (1.0 / 3)
THCR = 0.30 / (1 + 1.2 * DSTAR) + 0.055 * (1 - math.exp(-0.020 * DSTAR))
WS = NU / D50 * (math.sqrt(10.36 ** 2 + 1.049 * DSTAR ** 3) - 10.36)      # Soulsby (1997)
REF = dict(pickup="reference", referenceHeight=A_REF)
PICK = dict(pickupHeight=A_PICK)
SETS = {"roff": dict(REF),
        "ref": dict(REF, waveMixing="yes"),
        "rthin": dict(REF, waveMixing="yes", waveMixingLayerMin=0),
        "off": dict(PICK),
        "pick": dict(PICK, waveMixing="yes")}
LABEL = {"roff": "ref. concentration at 1 cm, no wave mixing",
         "ref": "wave mixing, van Rijn's limits",
         "rthin": r"wave mixing, $\delta_s = 2\delta_w$",
         "off": "pick-up at $2d_{50}$, no wave mixing",
         "pick": "pick-up at $2d_{50}$, wave mixing"}
FLUME = dict(H=0.12, h=0.4, L=24.0, dx=0.05, dt=0.01, endTime=40.0, zone=8.0, x=[10.0, 12.0, 14.0])
F_RUNS = ([("roff", n) for n in (5, 10, 20)] + [("ref", n) for n in (5, 10, 20, 30, 40)]
          + [("rthin", n) for n in (5, 10, 20, 30, 40)] + [("off", 5), ("off", 10)]
          + [("pick", n) for n in (5, 10, 20)])
B_RUNS = [(s, n) for s in ("ref", "rthin") for n in (5, 10)]
WAVE = dict(waveMixing="yes", wavePeriod=T)
S_RUNS = {"s_r_ref": ("reference", {}), "s_r_mean": ("reference", dict(WAVE, waveMixingCoeff=0)),
          "s_r_mix": ("reference", WAVE),
          "s_p_ref": ("vanRijn", {}), "s_p_mean": ("vanRijn", dict(WAVE, waveMixingCoeff=0)),
          "s_p_mix": ("vanRijn", WAVE)}
ALLRUN = sw.ALLRUN


def sand(setting, **kw):
    d = dict(d50=D50, bedload="vanRijn", bedChange="no", skinFriction="wave", wavePeriod=T)
    d.update(SETS[setting])
    d.update(kw)
    return d


def flume(case, setting, nz, p=FLUME):
    """flat flume with a wave-making zone and a sponge (make_case.flume_case)
    over sand, with the records of the sediment at three gauges"""
    Nx = int(round(p["L"] / p["dx"]))
    dy = p["dx"]
    gtxt = "\n".join(f"    G{i:03d}    ({x + p['dx'] / 2:g} {dy / 2:g} 0);" for i, x in enumerate(p["x"]))
    mc.constant_files(case, nh_extra=f"""
gauges
{{
{gtxt}
}}
gaugeVelocity   yes;
gaugeBedStress  yes;

averaging
{{
    timeStart   {p['endTime'] / 2:g};
    fields      (C shields);
}}

forcingZones
{{
    inlet
    {{
        type        wave;
        start       ({p['zone']:g} 0 0);
        end         (0 0 0);
        sigmaMax    20;
        exponent    2;
        waveHeight  {p['H']:g};
        wavePeriod  {T:g};
        depth       {p['h']:g};
        direction   (1 0 0);
        rampTime    {2 * T:g};
    }}
    outlet
    {{
        type        sponge;
        start       ({p['L'] - 8:g} 0 0);
        end         ({p['L']:g} 0 0);
        sigmaMax    20;
        exponent    2;
    }}
}}
""" + sd.sed_dict(**sand(setting, bedload="none")))
    mc.system_files(case, endTime=p["endTime"], deltaT=p["dt"],
                    writeInterval=int(round(p["endTime"] / p["dt"])), nCorr=3, pTol=1e-10,
                    extraSolver=sd.SOLVER)
    sd.schemes(case)
    mc.blockmesh_flat(case, p["L"], p["h"], dy, Nx, nz)
    mc.common_fields(case)
    mc.allrun(case, ALLRUN)


def build(top, names=None):
    import kflux_beaches as kb
    import van_rijn
    os.makedirs(top, exist_ok=True)
    made = []
    for setting, nz in F_RUNS:
        name = f"f_{setting}_{nz}"
        if names and name not in names:
            continue
        flume(os.path.join(top, name), setting, nz)
        made.append(name)
    for setting, nz in B_RUNS:
        name = f"b_{setting}_{nz}"
        if names and name not in names:
            continue
        case = os.path.join(top, name)
        wetdry.tingkirby(case, nz=nz, nPeriods=30, brk_model="hybrid",
                         brk_defaults=True, alpha=None, Cd=0.006,
                         rans=dict(noslip_bottom=False), averaging=40,
                         avg_fields=["k", "nut", "C", "shields"],
                         brk_extra=kb.KFLUX + kb.ROLLER, gauges=sw.STATIONS,
                         records=True, sediment=sand(setting))
        mc.allrun(case, ALLRUN)
        made.append(name)
    for name, (model, kw) in S_RUNS.items():
        if names and name not in names:
            continue
        case = os.path.join(top, name)
        van_rijn.pickup(case, model, **kw)
        mc.allrun(case, "\nrunApplication blockMesh\nNHFOAM > log.NHFOAM 2>&1\ntouch done\n")
        made.append(name)
    with open(os.path.join(top, "Allrun"), "w") as f:
        f.write("#!/bin/sh\ncd \"${0%/*}\" || exit 1\nfor c in "
                + " ".join([f"f_{s}_{n}" for s, n in F_RUNS] + [f"b_{s}_{n}" for s, n in B_RUNS]
                           + list(S_RUNS))
                + "\ndo\n    (cd $c && ./Allrun)\ndone\n")
    os.chmod(os.path.join(top, "Allrun"), 0o755)
    print("built", " ".join(made), "in", top)


# ---------------------------------------------------------------- records
def load(case):
    """records of the sediment at the gauges: the skin friction and the
    velocity of the bottom cell (x), the suspended load, the concentration
    of the bottom cell and the suspended transport (x)"""
    d = os.path.join(case, "postProcessing", "gauges", "0")
    e = bs._table(os.path.join(d, "eta.dat"))
    s = bs._table(os.path.join(d, "tauSkin.dat"))
    q = bs._table(os.path.join(d, "sedLoad.dat"))
    n = min(len(e), len(s), len(q))
    x = bs.gauge_x(case)
    return dict(t=s[:n, 0], x=x, eta=e[:n, 1:1 + len(x)], tau=s[:n, 1::4], ub=s[:n, 3::4],
                load=q[:n, 1::4], c1=q[:n, 2::4], qs=q[:n, 3::4], case=case,
                nz=bs.layers(case)[0])


def pickup(tau, setting, depth):
    """Upward flux [m/s] at the level a for the skin friction tau/rho, as
    the module takes it: the pick-up function of van Rijn (1984) at 2 d50,
    or w_s times his reference concentration at a = min(1 cm, depth/5).
    Returns the flux and a."""
    T15 = np.maximum(np.abs(tau) / SGD / THCR - 1, 0) ** 1.5
    if "pickup" in SETS[setting]:
        a = min(A_REF, 0.2 * depth)
        return WS * np.minimum(0.015 * D50 / a * T15 / DSTAR ** 0.3, 0.05), a
    return 0.00033 * math.sqrt(SGD) * DSTAR ** 0.3 * T15, A_PICK


def reference(r, j, depth, setting, n=300):
    """the suspension of the column of station j resolved on n cells above
    the level a (sediment.suspension_1dv), with the recorded skin friction
    for the pick-up and the mixing of the waves of the recorded velocity
    of the bottom cell; the mixing of the turbulence is left out"""
    kw = SETS[setting]
    um, Uw = sd.running_amplitude(r["t"], r["ub"][:, j], T)
    eW, dS = np.zeros(len(Uw)), np.zeros(len(Uw))
    if "waveMixing" in kw:
        for k in range(len(Uw)):
            eW[k], dS[k] = sd.wave_mixing(Uw[k], T, WS, depth + r["eta"][k, j], KS,
                                          lmin=kw.get("waveMixingLayerMin", 0.1))
    E, a = pickup(r["tau"][:, j], setting, depth)
    ld = sd.suspension_1dv(r["t"], E, eW, dS, depth, a, WS, NU, n=n)
    return ld, eW, dS, Uw


def means(r, j, nper=10):
    """means of the last nper waves at station j; the suspended transport
    split in the mean load times the mean of its velocity (the transport
    over the load) and the rest, the part of the waves"""
    m = bs.last(r, nper)
    L, q = r["load"][m, j], r["qs"][m, j]
    uL = np.where(L > 1e-3 * L.mean(), q / np.maximum(L, 1e-300), r["ub"][m, j])
    return dict(load=L.mean(), lmax=L.max(), lmin=L.min(), c1=r["c1"][m, j].mean(), qs=q.mean(),
                qcur=L.mean() * uL.mean(), qwav=q.mean() - L.mean() * uL.mean(),
                ub=r["ub"][m, j].mean(), qb=sw.bedload(r["tau"][m, j]).mean())


def flume_table(top):
    p = FLUME
    j = 1
    print("flat flume, x = 12 m: mean load [1e-6 m] | over the resolved column |"
          " largest and smallest over the mean, run and resolved | mean C of the"
          " bottom cell | mean suspended transport [1e-6 m2/s]: all, with the mean"
          " velocity of the load, the rest | eps_w [1e-4 m2/s] delta_s [cm] U_w [cm/s]")
    out = {}
    for setting, nz in F_RUNS:
        case = os.path.join(top, f"f_{setting}_{nz}")
        if not os.path.exists(os.path.join(case, "done")):
            continue
        r = load(case)
        a = means(r, j)
        m = bs.last(r, 10)
        if "waveMixing" in SETS[setting]:
            ld, eW, dS, Uw = reference(r, j, p["h"], setting)
            ref = ld[m].mean()
            txt = (f"{a['load'] / ref:7.3f} | {a['lmax'] / a['load']:.2f} {a['lmin'] / a['load']:.2f},"
                   f" {ld[m].max() / ref:.2f} {ld[m].min() / ref:.2f}")
            mix = f"{1e4 * eW[m].mean():.3f} {100 * dS[m].mean():.2f} {100 * Uw[m].mean():.1f}"
        else:
            ref, ld = float("nan"), None
            txt = f"      - | {a['lmax'] / a['load']:.2f} {a['lmin'] / a['load']:.2f}, -"
            mix = "-"
        out[(setting, nz)] = (a, ref, r, ld)
        print(f"  {setting:5s} {nz:2d} layers | {1e6 * a['load']:9.4f} | {txt} | {a['c1']:.3e} |"
              f" {1e6 * a['qs']:8.4f} {1e6 * a['qcur']:8.4f} {1e6 * a['qwav']:8.4f} | {mix}")
    for setting in SETS:
        k = [nz for s, nz in F_RUNS if s == setting and (s, nz) in out]
        if len(k) > 1:
            base = out[(setting, 20 if 20 in k else k[-1])][0]["load"]
            print(f"  {setting}: load over that of {20 if 20 in k else k[-1]} layers: "
                  + ", ".join(f"{nz}: {out[(setting, nz)][0]['load'] / base:.3f}" for nz in k))
    if ("ref", 10) in out and ("pick", 10) in out:
        print("  pick-up at 2 d50 over the reference concentration at 1 cm, both with the wave"
              " mixing: " + ", ".join(f"{nz}: {out[('pick', nz)][0]['load'] / out[('ref', nz)][0]['load']:.2f}"
                                      for nz in (5, 10, 20) if ("pick", nz) in out))
    return out


def beach_table(top):
    print("\nbeach: x | mean load [1e-6 m]: ref 5, 10 layers, rthin 5, 10 layers | 10 over 5:"
          " ref, rthin | load over the resolved column: the four | mean suspended transport"
          " [1e-6 m2/s] the four | of which with the mean velocity of the load | mean bedload"
          " [1e-6 m2/s] (5 layers)")
    R = {}
    for setting, nz in B_RUNS:
        case = os.path.join(top, f"b_{setting}_{nz}")
        if os.path.exists(os.path.join(case, "done")):
            R[(setting, nz)] = load(case)
    if len(R) < len(B_RUNS):
        return R
    keys = list(B_RUNS)
    h = wetdry.tk_depth(np.array(sw.STATIONS), wetdry.tk_toe(R[keys[0]]["case"]))
    for j, x in enumerate(sw.STATIONS):
        a = [means(R[k], j) for k in keys]
        ref = []
        for k in keys:
            ld = reference(R[k], j, float(h[j]), k[0])[0]
            ref.append(ld[bs.last(R[k], 10)].mean())
        print(f"  {x:6.3f} | " + " ".join(f"{1e6 * d['load']:8.3f}" for d in a)
              + f" | {a[1]['load'] / a[0]['load']:.2f} {a[3]['load'] / a[2]['load']:.2f} | "
              + " ".join(f"{d['load'] / q:.2f}" for d, q in zip(a, ref)) + " | "
              + " ".join(f"{1e6 * d['qs']:8.3f}" for d in a) + " | "
              + " ".join(f"{1e6 * d['qcur']:8.3f}" for d in a) + f" | {1e6 * a[0]['qb']:7.3f}")
    for k in keys:
        f = sw.fields(R[k]["case"])
        row = []
        for x0 in (2.0, 4.0, 5.945, 6.665, 7.275, 7.885, 8.495, 9.11, 9.725, 10.5, 11.5):
            i = int(np.argmin(abs(f["x"] - x0)))
            row.append(f"{x0:g}: {1e6 * f['load'][i]:.2f}")
        print(f"  b_{k[0]}_{k[1]}: mean load of the mean fields [1e-6 m] at " + ", ".join(row))
    return R


def steady(case):
    """the pick-up flume at the end of a run: the fields of pickup_check,
    the suspended transport of all cells [kg/s/m] and the amplitude U_w
    that the module holds [m/s] (0 without the running values)"""
    import van_rijn
    p = van_rijn.PU
    r = van_rijn.pickup_check(case)
    Nx = int(round(p["L"] / p["dx"]))
    t = van_rijn.last(case)
    r["Uw"] = np.zeros(Nx)
    if os.path.exists(os.path.join(case, t, "uBedVar")):
        var = van_rijn.read_field(case, t, "uBedVar", Nx * r["Nz"]).reshape(Nx, r["Nz"])[:, 0]
        r["Uw"] = np.sqrt(2 * np.maximum(var, 0))
    r["qsum"] = (r["U"] * r["C"]).mean(axis=1) * r["D"] * van_rijn.RHOS
    r["i"] = [int(np.argmin(abs(r["x"] - xx))) for xx in r["xm"]]
    return r


def steady_table(top):
    import van_rijn
    have = [n for n in S_RUNS if os.path.exists(os.path.join(top, n, "done"))]
    if not have:
        return {}
    print("\npick-up flume of van Rijn (1986), stations at 4, 10, 20 and 40 depths: suspended"
          " transport above a [kg/s/m] (measured in the first row; from the profile between"
          " the cell centres for the runs as the module was, the sum of the cells for the"
          " others) | concentrations [mg/l] at 2.5, 5 and 10 cm at the last station | bottom"
          " cell there [1e-6] | U_w there [cm/s]")
    R = {n: steady(os.path.join(top, n)) for n in have}
    first = True
    for n in have:
        r = R[n]
        if first:
            print("  measured   | " + " ".join(f"{v:.4f}" for v in r["qm"]))
            first = False
        q = r["q_at"] if n.endswith("_ref") else r["qsum"][r["i"]]
        i = r["i"][-1]
        print(f"  {n:10s} | " + " ".join(f"{v:.4f}" for v in q) + " | "
              + " ".join(f"{v:7.1f}" for v in r["c_at"][1:, -1]) + f" | {1e6 * r['C'][i, 0]:8.1f} |"
              f" {100 * r['Uw'][i]:.2f}")
    for base, others in (("s_r_ref", ("s_r_mean", "s_r_mix")), ("s_p_ref", ("s_p_mean", "s_p_mix"))):
        if base not in R:
            continue
        for n in others:
            if n not in R:
                continue
            row = []
            for i in R[n]["i"]:
                d = R[n]["C"][i, 1:] / R[base]["C"][i, 1:]
                row.append(f"{d.min():.3f} to {d.max():.3f} (bottom cell"
                           f" {R[n]['C'][i, 0] / R[base]['C'][i, 0]:.3f})")
            print(f"  {n} over {base}, cells above the bottom cell at the four stations: "
                  + "; ".join(row))
    return R


def table(top):
    flume_table(top)
    beach_table(top)
    steady_table(top)


def plot(top, out, sand_dir=None):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    import van_rijn
    p = FLUME
    fig, ax = plt.subplots(2, 3, figsize=(11.0, 6.4))
    col = {5: "C3", 10: "C1", 20: "C2", 30: "C0", 40: "C4"}
    # (a, b) the load over two waves in the flume: runs and the resolved column
    for i, setting in enumerate(("ref", "rthin")):
        a = ax[0, i]
        for s, nz in F_RUNS:
            case = os.path.join(top, f"f_{s}_{nz}")
            if s != setting or nz == 40 or not os.path.exists(os.path.join(case, "done")):
                continue
            r = load(case)
            m = r["t"] > r["t"][-1] - 2 * T
            a.plot((r["t"][m] - r["t"][m][0]) / T, 1e6 * r["load"][m, 1], color=col[nz], lw=1.2,
                   label=f"{nz} layers")
            if nz == 20:
                ref = reference(r, 1, p["h"], setting)[0]
                a.plot((r["t"][m] - r["t"][m][0]) / T, 1e6 * ref[m], "k--", lw=1.0,
                       label="resolved column")
        a.set_xlabel("$t/T$")
        a.set_xlim(0, 2)
        a.set_ylim(bottom=0)
        a.set_title(f"({'ab'[i]}) flat flume, " + (r"van Rijn's limits ($\delta_s = 10$ cm)"
                                                    if setting == "ref"
                                                    else r"$\delta_s = 2\delta_w = 1.53$ cm"),
                    loc="left", fontsize=9)
        a.legend(fontsize=7, frameon=False, ncol=2)
    ax[0, 0].set_ylabel(r"suspended load [$10^{-6}$ m]")
    # (c) mean load of the flume against the layers
    a = ax[0, 2]
    for setting, mk, c in (("roff", "s", "0.5"), ("ref", "o", "C0"), ("rthin", "^", "C3"),
                           ("off", "x", "0.7"), ("pick", "d", "C2")):
        xs, ys = [], []
        for s, nz in F_RUNS:
            case = os.path.join(top, f"f_{s}_{nz}")
            if s == setting and os.path.exists(os.path.join(case, "done")):
                xs.append(nz)
                ys.append(1e6 * means(load(case), 1)["load"])
        if xs:
            a.loglog(xs, ys, marker=mk, color=c, lw=1.2, ms=4, label=LABEL[setting])
    a.set_xticks([5, 10, 20, 40])
    a.set_xticklabels(["5", "10", "20", "40"])
    a.minorticks_off()
    a.set_xlabel("layers")
    a.set_ylabel(r"mean suspended load [$10^{-6}$ m]")
    a.set_title("(c) flat flume", loc="left", fontsize=9)
    a.set_ylim(2e-3, 60)
    a.legend(fontsize=6.5, frameon=False, loc="lower left")
    # (d, e) the beach: mean load and mean transport
    sty = {("ref", 5): ("C0", "-"), ("ref", 10): ("C0", "--"), ("rthin", 5): ("C3", "-"),
           ("rthin", 10): ("C3", "--")}
    for k in B_RUNS:
        case = os.path.join(top, f"b_{k[0]}_{k[1]}")
        if not os.path.exists(os.path.join(case, "done")):
            continue
        f = sw.fields(case)
        m = (f["x"] > -2.5) & (f["x"] < 12.0)
        c, ls_ = sty[k]
        ax[1, 0].semilogy(f["x"][m], 1e6 * f["load"][m], color=c, ls=ls_, lw=1.2,
                          label=f"{LABEL[k[0]]}, {k[1]} layers")
        r = load(case)
        ax[1, 1].plot(sw.STATIONS, [1e6 * means(r, j)["qs"] for j in range(len(sw.STATIONS))],
                      color=c, ls=ls_, lw=1.2, marker="o", ms=2.5,
                      label="suspended, " + LABEL[k[0]].replace("wave mixing, ", "")
                      if k[1] == 5 else None)
        if k == ("ref", 5):
            ax[1, 1].plot(sw.STATIONS, [1e6 * means(r, j)["qb"] for j in range(len(sw.STATIONS))],
                          color="0.4", ls=":", lw=1.0, label="bedload")
    for n, c, ls_ in (("wave5", "0.6", "-"), ("wave10", "0.6", "--")):
        case = os.path.join(sand_dir or "", n)
        if sand_dir and os.path.exists(os.path.join(case, "done")):
            f = sw.fields(case)
            m = (f["x"] > -2.5) & (f["x"] < 12.0)
            ax[1, 0].semilogy(f["x"][m], 1e6 * f["load"][m], color=c, ls=ls_, lw=1.0,
                              label=f"{LABEL['off']}, {sw.RUNS[n][0]} layers")
    ax[1, 0].set_xlabel("$x$ [m]")
    ax[1, 0].set_ylabel(r"mean suspended load [$10^{-6}$ m]")
    ax[1, 0].set_title("(d) beach", loc="left", fontsize=9)
    ax[1, 0].set_ylim(4e-5, 60)
    ax[1, 0].legend(fontsize=6, frameon=False, loc="lower left")
    ax[1, 1].axhline(0, color="0.6", lw=0.6)
    ax[1, 1].set_xlabel("$x$ [m]")
    ax[1, 1].set_ylabel(r"mean transport [$10^{-6}$ m$^2$/s]")
    ax[1, 1].set_title("(e) beach, mean transport (dashed: 10 layers)", loc="left", fontsize=9)
    ax[1, 1].legend(fontsize=6.5, frameon=False, loc="upper left")
    # (f) the steady pick-up flume: concentration profiles at the last station
    a = ax[1, 2]
    names = {"s_r_ref": ("C3", "-", "o", "as the module was"),
             "s_r_mean": ("C0", "--", "^", "load of the profile, no wave mixing"),
             "s_r_mix": ("C2", ":", "s", "load of the profile, wave mixing")}
    for n, (c, ls_, mk, lb) in names.items():
        case = os.path.join(top, n)
        if not os.path.exists(os.path.join(case, "done")):
            continue
        r = steady(case)
        i = r["i"][-1]
        z = (np.arange(r["Nz"]) + 0.5) / r["Nz"] * r["D"][i]
        k0 = 0 if n.endswith("_ref") else 1          # the bottom cell of the others is a mean
        a.loglog(r["C"][i, k0:] * van_rijn.RHOS * 1e3, z[k0:], color=c, ls=ls_, lw=1.2, marker=mk,
                 ms=2.5, label=lb)
        if k0:
            a.plot(r["C"][i, 0] * van_rijn.RHOS * 1e3, z[0], marker=mk, color=c, mfc="none", ms=5,
                   ls="none")
    cm = van_rijn.conc_measured()
    for z0, (xm, c) in cm.items():
        a.plot(c[-1], z0, "kD", ms=4, label="measured" if z0 == van_rijn.ZM[0] else None)
    a.set_xlabel("concentration [mg/l]")
    a.set_ylabel("height above the bed [m]")
    a.set_title("(f) steady flume of van Rijn (1986), 40 depths", loc="left", fontsize=9)
    a.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    save(fig, out)
    plt.close(fig)


if __name__ == "__main__":
    if len(sys.argv) >= 3 and sys.argv[1] == "build":
        build(os.path.abspath(sys.argv[2]), sys.argv[3:])
    elif len(sys.argv) == 3 and sys.argv[1] == "table":
        table(os.path.abspath(sys.argv[2]))
    elif len(sys.argv) in (4, 5) and sys.argv[1] == "plot":
        plot(os.path.abspath(sys.argv[2]), sys.argv[3],
             os.path.abspath(sys.argv[4]) if len(sys.argv) == 5 else None)
    else:
        sys.exit(__doc__)
