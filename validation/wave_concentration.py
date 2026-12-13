#!/usr/bin/env python3
"""Suspended sand under irregular waves that do not break, against measured
concentrations (README 6.48): the reference concentration with the near-bed
mixing of the waves (pickup reference, waveMixing; 6.47) in flat flumes.

Measurements

    lesser      the wave flume of Delft University as Lesser et al. (2004)
                used it for DELFT3D (their Figs. 15 and 16, the experiment
                of Dekker & Jacobs 2000 without a current): 0.5 m of
                water, H_s = 15 cm, sand of 165 um, the concentration at
                ten heights.  Read from the figure (below).  The paper does
                not give the period; 2.5 s is the peak period of the other
                tests in this flume (van Rijn et al. 1993).
    df97_1a .. df97_1e, df87_2b, df87_2c, df87_2e
                the Delta Flume tests without breaking of Table 5 of van
                Rijn (2007, Part II): the concentration at the lowest
                sampling point, 3 to 6.5 cm above the bed, under waves of
                0.3 to 1.6 m on 2.1 to 4.55 m of water over sand of 160,
                210 and 330 um.

Settings of the sediment (all with skinFriction wave, k_s = 2.5 d50 and a
bed that does not change)

    a   the module as it stands for a flat bed: reference concentration at
        1 cm, the mixing layer from the grain roughness (so at its lower
        limit of 0.1 m), the amplitude sqrt(2) rms, w_s of d50
    b   the inputs of van Rijn's (2007) model for irregular waves over a
        rippled bed: the amplitude of the significant wave
        (waveMixingAmplitude significant), his ripple roughness k_s,w,r
        for the wave boundary layer (waveRoughness), the reference level
        a = max(k_s,w,r/2, 1 cm), and the settling velocity of his
        suspended size d_s where d10 is known
    c   setting b with the reference concentration of his time-averaged
        effective stress (referenceStress timeAveraged; README 6.49)

usage: wave_concentration.py build <dir> [names]   cases <case>_<setting>_<nz>
       wave_concentration.py table <dir>
       wave_concentration.py plot <dir> <out.png>       the figure of 6.48
       wave_concentration.py plotmean <dir> <out.png>   the figure of 6.49
"""
import math
import os
import sys

import numpy as np

import make_case as mc
import bed_stress as bs
import sediment as sd

G, S, RHOS = 9.81, 2.65, 2650.0
CN = "nhCrankNicolson 1 1"
BLENDED = "Gauss localBlended filteredLinear2V 0.2 0 limitedLinearV 1"
ALLRUN = """
runApplication blockMesh
NHFOAM 2>&1 | grep -E '^(Time = |Breaking columns:|Sediment:|End)|FATAL' > log.NHFOAM
gzip -f postProcessing/gauges/0/*.dat
touch done
"""

# Fig. 16 of Lesser et al. (2004), concentration panel: the centres of the
# marker clusters of the three series at the ten sampling heights, read
# from the bitmap of the figure (806 pixels wide; one pixel is 3.2 mm in z
# and 4% in c), the axes fitted to the grid lines.  The three series
# overlap below 5 cm, where the centre of each cluster stands; lo and hi
# are the outer markers of a cluster.  z [m], c [kg/m3].
LESSER_Z = [0.013, 0.025, 0.035, 0.048, 0.073, 0.104, 0.140, 0.173, 0.209, 0.261]
LESSER_C = [1.3, 0.85, 0.58, 0.30, 0.092, 0.022, 0.0037, 0.0016, 0.0017, 0.0014]
LESSER_LO = [1.1, 0.75, 0.52, 0.27, 0.070, 0.016, 0.0033, 0.0011, 0.0017, 0.0014]
LESSER_HI = [1.5, 0.95, 0.64, 0.33, 0.120, 0.030, 0.0041, 0.0025, 0.0017, 0.0014]
# the line of DELFT3D in the same panel, points between the marker clusters
DELFT3D_Z = [0.192, 0.178, 0.170, 0.159, 0.147, 0.140, 0.132, 0.120, 0.105, 0.099, 0.068]
DELFT3D_C = [0.0023, 0.0040, 0.0055, 0.0085, 0.0138, 0.0184, 0.0246, 0.0382, 0.063, 0.079, 0.209]

# h, Hs, Tp, d10, d50, d90 [m], viscosity for the water temperature of the
# table (18, 7 degrees), measured c [kg/m3] at the heights z [m]
CASES = {
    "lesser": dict(h=0.5, Hs=0.15, Tp=2.5, d10=None, d50=165e-6, d90=None, nu=1.0e-6,
                   z=LESSER_Z, c=LESSER_C, label="Lesser et al. (2004), waves alone"),
    "df97_1a": dict(h=4.55, Hs=1.0, Tp=5.0, d10=135e-6, d50=330e-6, d90=800e-6, nu=1.05e-6,
                    z=[0.065], c=[1.2], label="Delta Flume 1997, 1A"),
    "df97_1b": dict(h=4.55, Hs=1.25, Tp=5.0, d10=135e-6, d50=330e-6, d90=800e-6, nu=1.05e-6,
                    z=[0.065], c=[1.55], label="Delta Flume 1997, 1B"),
    "df97_1c": dict(h=4.5, Hs=1.0, Tp=5.0, d10=85e-6, d50=160e-6, d90=300e-6, nu=1.05e-6,
                    z=[0.065], c=[0.8], label="Delta Flume 1997, 1C"),
    "df97_1d": dict(h=4.5, Hs=1.25, Tp=5.0, d10=85e-6, d50=160e-6, d90=300e-6, nu=1.05e-6,
                    z=[0.065], c=[1.3], label="Delta Flume 1997, 1D"),
    "df97_1e": dict(h=4.5, Hs=1.6, Tp=5.0, d10=85e-6, d50=160e-6, d90=300e-6, nu=1.05e-6,
                    z=[0.065], c=[1.47], label="Delta Flume 1997, 1E", breaking=True),
    "df87_2b": dict(h=2.1, Hs=0.3, Tp=5.1, d10=155e-6, d50=210e-6, d90=280e-6, nu=1.43e-6,
                    z=[0.035], c=[0.42], label="Delta Flume 1987, 2B"),
    "df87_2c": dict(h=2.1, Hs=0.4, Tp=5.1, d10=155e-6, d50=210e-6, d90=280e-6, nu=1.43e-6,
                    z=[0.03], c=[1.1], label="Delta Flume 1987, 2C"),
    "df87_2e": dict(h=2.1, Hs=0.75, Tp=5.1, d10=155e-6, d50=210e-6, d90=280e-6, nu=1.43e-6,
                    z=[0.05], c=[1.8], label="Delta Flume 1987, 2E"),
}
EXTRA_Z = [0.01, 0.02, 0.03, 0.05, 0.065, 0.1, 0.15, 0.2, 0.3]
RUNS = ([(c, s, 5) for c in CASES for s in "ab"] + [("lesser", "a", 10), ("lesser", "b", 10),
                                                     ("df97_1c", "a", 10), ("df97_1c", "b", 10)]
        + [(c, "c", 5) for c in CASES] + [("lesser", "c", 10), ("df97_1c", "c", 10)])
NPER, NSKIP = 100, 10
# the wavemaker is given GAIN times H_s: at the gauge, two and a half peak
# wavelengths on, the first runs had 0.94 to 0.96 of the height given
GAIN = 1.05


def wavenumber(T, h):
    w2 = (2 * math.pi / T) ** 2
    k = w2 / G
    for _ in range(100):
        k = w2 / (G * math.tanh(k * h))
    return k


def soulsby_ws(d, nu):
    ds = d * ((S - 1) * G / nu ** 2) ** (1.0 / 3)
    return nu / d * (math.sqrt(10.36 ** 2 + 1.049 * ds ** 3) - 10.36)


def sand_numbers(p):
    """D*, the critical Shields number and the settling velocity of d50 as
    the module has them (Soulsby 1997; Soulsby & Whitehouse 1997)"""
    ds = p["d50"] * ((S - 1) * G / p["nu"] ** 2) ** (1.0 / 3)
    thcr = 0.30 / (1 + 1.2 * ds) + 0.055 * (1 - math.exp(-0.020 * ds))
    return ds, thcr, soulsby_ws(p["d50"], p["nu"])


def van_rijn_inputs(p):
    """The inputs of van Rijn's (2007) model for a case: the peak orbital
    velocity of the significant wave (linear theory, H_s and T_p), the
    mobility number psi, the ripple roughness k_s,w,r (Part I: 150 d50 up
    to psi = 50, 20 d50 from 250, linear between), the reference level
    a = max(k_s,w,r/2, 1 cm) and the suspended size d_s of Part II,
    [1 + 0.0006 (d50/d10 - 1)(psi - 550)] d50 for psi < 550, at least
    (d10 + d50)/2."""
    k = wavenumber(p["Tp"], p["h"])
    U = math.pi * p["Hs"] / (p["Tp"] * math.sinh(k * p["h"]))
    psi = U * U / ((S - 1) * G * p["d50"])
    f = 150.0 if psi <= 50 else (20.0 if psi >= 250 else 182.5 - 0.652 * psi)
    ksw = f * p["d50"]
    a = max(0.5 * ksw, 0.01)
    ds = p["d50"]
    if p["d10"]:
        ds = p["d50"] * (1 + 0.0006 * (p["d50"] / p["d10"] - 1) * (min(psi, 550.0) - 550.0))
        ds = max(ds, 0.5 * (p["d10"] + p["d50"]))
    return dict(k=k, U=U, psi=psi, ksw=ksw, a=a, ds=ds, ws=soulsby_ws(ds, p["nu"]))


def settings(name, setting):
    """entries of the sediment dictionary and the numbers behind them"""
    p = CASES[name]
    v = van_rijn_inputs(p)
    d = dict(d50=p["d50"], nu=p["nu"], bedload="none", bedChange="no", skinFriction="wave",
             wavePeriod=p["Tp"], pickup="reference", waveMixing="yes")
    if setting == "a":
        d.update(referenceHeight=0.01)
        num = dict(a=0.01, ksw=2.5 * p["d50"], amp=1.0, ws=sand_numbers(p)[2])
    else:
        d.update(referenceHeight=f"{v['a']:.6g}", waveRoughness=f"{v['ksw']:.6g}",
                 waveMixingAmplitude="significant", settlingVelocity=f"{v['ws']:.6g}")
        num = dict(a=v["a"], ksw=v["ksw"], amp=math.sqrt(2.0), ws=v["ws"])
    if setting == "c":
        d.update(referenceStress="timeAveraged")
    num["mean"] = setting == "c"
    return d, num


def geometry(name):
    """flume of five peak wavelengths with about 56 columns in one, a
    sponge over the last one and a half, a gauge at two and a half, steps
    of about half the Courant limit of the long waves, 110 peak periods"""
    p = CASES[name]
    Lp = 2 * math.pi / wavenumber(p["Tp"], p["h"])
    dx = float(f"{Lp / 56:.1g}")
    L = dx * round(5 * Lp / dx)
    dt = float(f"{0.5 * dx / math.sqrt(G * p['h']):.1g}")
    x = [dx * round(2.5 * Lp / dx)]
    return dict(Lp=Lp, dx=dx, L=L, dt=dt, x=x, sponge=dx * round(1.5 * Lp / dx),
                end=(NPER + NSKIP) * p["Tp"])


def heights(name):
    return sorted(set(CASES[name]["z"]) | set(EXTRA_Z))


def flume(case, name, setting, nz, periods=None):
    p, g = CASES[name], geometry(name)
    if periods:
        g["end"] = periods * p["Tp"]
    Nx = int(round(g["L"] / g["dx"]))
    dy = g["dx"]
    gtxt = "\n".join(f"    G{i:03d}    ({x + g['dx'] / 2:g} {dy / 2:g} 0);" for i, x in enumerate(g["x"]))
    zs = " ".join(f"{z:g}" for z in heights(name))
    # the waves of these tests do not break as a rule; the largest waves of
    # test 1E (H_s = 0.36 h) stop a run without a breaking model
    brk = "\nbreaking\n{\n    model       hybrid;\n}\n" if p.get("breaking") else ""
    mc.constant_files(case, nu=p["nu"], nh_extra=f"""
gauges
{{
{gtxt}
}}
gaugeBedStress  yes;
gaugeConcentrationHeights ({zs});
{brk}
forcingZones
{{
    outlet
    {{
        type        sponge;
        start       ({g['L'] - g['sponge']:g} 0 0);
        end         ({g['L']:g} 0 0);
        sigmaMax    {40 / p['Tp']:g};
        exponent    2;
    }}
}}
""" + sd.sed_dict(**settings(name, setting)[0]))
    nsteps = int(round(g["end"] / g["dt"]))
    mc.system_files(case, endTime=g["end"], deltaT=g["dt"], writeInterval=nsteps, ddt=CN,
                    conv=BLENDED, nCorr=3, pTol=1e-10, libs=True, extraSolver=sd.SOLVER)
    sd.schemes(case)
    mc.blockmesh_flat(case, g["L"], p["h"], dy, Nx, nz)
    mc.common_fields(case)
    mc.set_patch(case, "U", "left", mc.wave_bc("left", f"""
        theory      irregular;
        Hs          {GAIN * p['Hs']:g};
        Tp          {p['Tp']:g};
        gamma       3.3;
        nFrequencies 100;
        seed        1;
        depth       {p['h']:g};
        direction   (1 0 0);
        rampTime    {2 * p['Tp']:g};
"""))
    mc.allrun(case, ALLRUN)


def build(top, names=None):
    os.makedirs(top, exist_ok=True)
    made = []
    for name, setting, nz in RUNS:
        run = f"{name}_{setting}_{nz}"
        if names and run not in names:
            continue
        flume(os.path.join(top, run), name, setting, nz)
        made.append(run)
    with open(os.path.join(top, "Allrun"), "w") as f:
        f.write("#!/bin/sh\ncd \"${0%/*}\" || exit 1\nfor c in "
                + " ".join(f"{c}_{s}_{n}" for c, s, n in RUNS)
                + "\ndo\n    (cd $c && ./Allrun)\ndone\n")
    os.chmod(os.path.join(top, "Allrun"), 0o755)
    print("built", " ".join(made), "in", top)


# ---------------------------------------------------------------- records
def load(case):
    d = os.path.join(case, "postProcessing", "gauges", "0")
    e = bs._table(os.path.join(d, "eta.dat"))
    s = bs._table(os.path.join(d, "tauSkin.dat"))
    q = bs._table(os.path.join(d, "sedLoad.dat"))
    c = bs._table(os.path.join(d, "sedConc.dat"))
    n = min(len(e), len(s), len(q), len(c))
    x = bs.gauge_x(case)
    ng = len(x)
    nh = (c.shape[1] - 1) // ng
    return dict(t=s[:n, 0], x=x, eta=e[:n, 1:1 + ng], tau=s[:n, 1::4], ub=s[:n, 3::4],
                load=q[:n, 1::4], c1=q[:n, 2::4], conc=c[:n, 1:].reshape(n, ng, nh), case=case)


def analyse(top, name, setting, nz, j=0):
    """means over the last NPER peak periods at gauge j: the waves, the
    reference concentration of the recorded skin friction, the mixing of
    the recorded near-bed velocity, the concentration of the run at the
    heights of the record, and the profile of the mean reference
    concentration, <c_a> exp(-w_s (z - a)/eps_w) up to delta_s"""
    p = CASES[name]
    case = os.path.join(top, f"{name}_{setting}_{nz}")
    r = load(case)
    d, num = settings(name, setting)
    dstar, thcr, _ = sand_numbers(p)
    m = r["t"] > r["t"][-1] - NPER * p["Tp"] + 1e-9
    eta, ub = r["eta"][m, j], r["ub"][m, j]
    k = wavenumber(p["Tp"], p["h"])
    out = dict(Hm0=4 * eta.std(), urms=ub.std(), umean=ub.mean(),
               Ulin=math.pi * p["Hs"] / (p["Tp"] * math.sinh(k * p["h"])))
    sgd = (S - 1) * G * p["d50"]
    T15 = np.maximum(np.abs(r["tau"][:, j]) / sgd / thcr - 1, 0) ** 1.5
    if num["mean"]:
        z1 = 0.5 * (p["h"] + r["eta"][:, j]) / nz
        T15 = sd.mean_reference_stress(r["t"], r["ub"][:, j], z1, p["Tp"], 2.5 * p["d50"],
                                       num["ksw"], mu_w(p), num["amp"], sgd, thcr)[0]
    a = min(num["a"], 0.2 * p["h"])
    ca = np.minimum(0.015 * p["d50"] / a * T15 / dstar ** 0.3, 0.05)
    out.update(a=a, ca=ca[m].mean(), shmax=(np.abs(r["tau"][m, j]) / sgd).max(), thcr=thcr,
               T15=T15[m].mean(), T15mean=max((np.abs(r["tau"][m, j]) / sgd).mean() / thcr - 1, 0) ** 1.5)
    _, Uw = sd.running_amplitude(r["t"], r["ub"][:, j], p["Tp"])
    Um = num["amp"] * Uw[m].mean()
    eW, dS = sd.wave_mixing(Um, p["Tp"], num["ws"], p["h"], 2.5 * p["d50"], kw=num["ksw"],
                            nu=p["nu"])
    z = np.array(heights(name))
    out.update(Uw=Um, eW=eW, dS=dS, ws=num["ws"], z=z, c=RHOS * r["conc"][m, j].mean(axis=0),
               load=r["load"][m, j].mean(), zm=np.array(p["z"]), cm=np.array(p["c"]))
    prof = RHOS * out["ca"] * np.exp(-num["ws"] * np.maximum(z - a, 0) / eW)
    out["prof"] = np.where(z <= dS, prof, np.nan)
    out["cz"] = np.array([out["c"][list(z).index(zz)] for zz in p["z"]])
    return out


def mu_w(p):
    """efficiency of the wave stress of van Rijn (2007), 0.7/D* between
    0.14 and 0.35, as the default waveEfficiency"""
    return min(max(0.7 / sand_numbers(p)[0], 0.14), 0.35)


def effective_stress(o, p, diameter=False):
    """Estimate with the time-averaged effective bed shear stress of van
    Rijn (2007) in place of the skin friction of each time step: the mean
    over a sinusoid, f_w U^2/4, for the significant amplitude U of the run
    (2 rms) and the friction factor of his ripple roughness,
    f_w = exp(-6 + 5.2 (A/k_s,w,r)^-0.19) (at most 0.3), times his
    efficiency mu_w = 0.7/D* (0.14 to 0.35), with his critical Shields
    number; the reference concentration of that stress at a =
    max(k_s,w,r/2, 1 cm) and the profile with the mixing and the settling
    velocity of setting b.  A in f_w is the peak orbital excursion
    U T/2 pi, as van Rijn's notes define it (README 6.49).  Returns the
    numbers and c [kg/m3] at the heights of the record.  diameter: take
    U T/pi instead (the reading of the extracted text of Part I)."""
    dstar = sand_numbers(p)[0]
    U = 2 * o["urms"]
    psi = U * U / ((S - 1) * G * p["d50"])
    f = 150.0 if psi <= 50 else (20.0 if psi >= 250 else 182.5 - 0.652 * psi)
    ksw = f * p["d50"]
    a = max(0.5 * ksw, 0.01)
    A = U * p["Tp"] / (math.pi if diameter else 2 * math.pi)
    fw = min(math.exp(-6 + 5.2 * (A / ksw) ** -0.19), 0.3)
    mu = min(max(0.7 / dstar, 0.14), 0.35)
    th = mu * 0.25 * fw * U * U / ((S - 1) * G * p["d50"])
    thcr = 0.115 * dstar ** -0.5 if dstar <= 4 else 0.14 * dstar ** -0.64
    T = max(th / thcr - 1, 0.0)
    ca = min(0.015 * p["d50"] / a * T ** 1.5 / dstar ** 0.3, 0.05)
    c = RHOS * ca * np.exp(-o["ws"] * np.maximum(o["z"] - a, 0) / o["eW"])
    return dict(psi=psi, ksw=ksw, a=a, fw=fw, mu=mu, th=th, thcr=thcr, T=T, ca=ca,
                c=np.where(o["z"] <= o["dS"], c, np.nan))


def breaking_share(case):
    """share of the time steps of a run with breaking columns"""
    n = nb = 0
    if "Breaking columns:" not in open(os.path.join(case, "log.NHFOAM")).read(4000):
        return 0.0
    with open(os.path.join(case, "log.NHFOAM")) as f:
        for line in f:
            if line.startswith("Time = "):
                n += 1
            elif line.startswith("Breaking columns:"):
                try:
                    nb += int(line.split()[2].strip(",;")) > 0
                except (ValueError, IndexError):
                    pass
    return nb / max(n, 1)


def done(top, run):
    return os.path.exists(os.path.join(top, run, "done"))


def table(top):
    print("inputs of setting b: U of H_s [m/s], psi, k_s,w,r [cm], a [cm], d_s [um], w_s(d_s) [cm/s]"
          " | w_s(d50) [cm/s], D*, critical Shields")
    for name, p in CASES.items():
        v = van_rijn_inputs(p)
        ds, thcr, ws = sand_numbers(p)
        g = geometry(name)
        print(f"  {name:8s} {v['U']:.3f} {v['psi']:6.1f} {100 * v['ksw']:5.2f} {100 * v['a']:5.2f}"
              f" {1e6 * v['ds']:5.0f} {100 * v['ws']:5.2f} | {100 * ws:5.2f} {ds:5.2f} {thcr:.4f}"
              f" | L_p {g['Lp']:.2f} dx {g['dx']:g} L {g['L']:g} dt {g['dt']:g} end {g['end']:g}"
              f" gauges {g['x']}")
    print("\nrun | H_m0 at the gauge over H_s | 2 rms of u_b [m/s] over U of H_s | mean u_b [cm/s] |"
          " largest Shields | <T^1.5> and over T^1.5 of the mean stress | <c_a> [kg/m3] at a [cm] |"
          " U_w [m/s] delta_s [cm] eps_w [1e-4 m2/s] eps_w/w_s [cm] | z [cm]: measured, run"
          " (run/measured)")
    res = {}
    for name, setting, nz in RUNS:
        run = f"{name}_{setting}_{nz}"
        if not done(top, run):
            continue
        p = CASES[name]
        o = analyse(top, name, setting, nz)
        res[(name, setting, nz)] = o
        cmp_ = "; ".join(f"{100 * z:.1f}: {cm:.3g}, {c:.3g} ({c / cm:.2f})"
                         for z, cm, c in zip(o["zm"], o["cm"], o["cz"]))
        print(f"  {run:13s} | {o['Hm0'] / p['Hs']:.3f} | {2 * o['urms']:.3f} {2 * o['urms'] / o['Ulin']:.3f} |"
              f" {100 * o['umean']:6.2f} | {o['shmax']:.3f} | {o['T15']:.3f} {o['T15'] / max(o['T15mean'], 1e-30):.2f} |"
              f" {RHOS * o['ca']:.3f} at {100 * o['a']:.2f} | {o['Uw']:.3f} {100 * o['dS']:.1f}"
              f" {1e4 * o['eW']:.2f} {100 * o['eW'] / o['ws']:.2f} | {cmp_}")
    print("\nestimate with van Rijn's time-averaged effective stress on the records of setting b:"
          " psi | k_s,w,r a [cm] | f_w mu_w | Shields of the effective stress, critical, T |"
          " c_a [kg/m3] | z [cm]: measured, estimate (estimate/measured) | share of steps with"
          " breaking columns")
    for name, p in CASES.items():
        if (name, "b", 5) not in res:
            continue
        o = res[(name, "b", 5)]
        e = effective_stress(o, p)
        o["est"] = e
        cz = np.array([e["c"][list(o["z"]).index(zz)] for zz in p["z"]])
        cmp_ = "; ".join(f"{100 * z:.1f}: {cm:.3g}, {c:.3g} ({c / cm:.2f})"
                         for z, cm, c in zip(o["zm"], o["cm"], cz))
        ed = effective_stress(o, p, diameter=True)
        czd = np.array([ed["c"][list(o["z"]).index(zz)] for zz in p["z"]])
        print(f"  {name:8s} | {e['psi']:6.1f} | {100 * e['ksw']:.2f} {100 * e['a']:.2f} | {e['fw']:.4f}"
              f" {e['mu']:.3f} | {e['th']:.3f} {e['thcr']:.4f} {e['T']:.2f} | {RHOS * e['ca']:.3f} |"
              f" {cmp_} | {breaking_share(os.path.join(top, name + '_b_5')):.4f}"
              f" | with U T/pi: f_w {ed['fw']:.4f}, lowest {czd[0] / p['c'][0]:.2f}")
    print("\nthe run over the profile of the mean reference concentration, at the heights within"
          " the mixing layer")
    for key, o in res.items():
        ok = np.isfinite(o["prof"]) & (o["prof"] > 1e-12)
        q = o["c"][ok] / o["prof"][ok]
        print(f"  {'_'.join(map(str, key)):13s} {q.min():.3f} to {q.max():.3f}   (z {100 * o['z'][ok].min():.1f}"
              f" to {100 * o['z'][ok].max():.1f} cm)")
    print("\nfive and ten layers, the run of ten over that of five at the heights of the record")
    for name in ("lesser", "df97_1c"):
        for s in "ab":
            if (name, s, 5) in res and (name, s, 10) in res:
                q = res[(name, s, 10)]["c"] / np.maximum(res[(name, s, 5)]["c"], 1e-300)
                z = res[(name, s, 5)]["z"]
                print(f"  {name}_{s}: " + " ".join(f"{100 * zz:g}:{qq:.3f}" for zz, qq in zip(z, q)))
    return res


def plot(top, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import latex_style
    latex_style.use_latex()
    res = {}
    for name, setting, nz in RUNS:
        if done(top, f"{name}_{setting}_{nz}"):
            res[(name, setting, nz)] = analyse(top, name, setting, nz)
    fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.6))
    col = {"a": "C0", "b": "C3"}
    lab = {"a": "NHFOAM, flat-bed inputs", "b": "NHFOAM, van Rijn's inputs"}
    A = ax[0]
    A.errorbar(LESSER_C, LESSER_Z, xerr=[np.array(LESSER_C) - LESSER_LO, np.array(LESSER_HI) - LESSER_C],
               fmt="ko", ms=4, capsize=2, label="measured (read from the figure)")
    A.plot(DELFT3D_C, DELFT3D_Z, "-", color="0.5", lw=1.2, label="DELFT3D (read from the figure)")
    for s in "ab":
        for nz, ls in ((5, "-"), (10, "--")):
            if ("lesser", s, nz) in res:
                o = res[("lesser", s, nz)]
                ok = o["c"] > 1e-6
                A.plot(o["c"][ok], o["z"][ok], ls, color=col[s], marker="s" if nz == 5 else "x", ms=3,
                       label=f"{lab[s]}, {nz} layers")
    A.set_xscale("log")
    A.set_xlim(1e-3, 10)
    A.set_ylim(0, 0.3)
    A.set_xlabel(r"concentration [kg/m$^3$]")
    A.set_ylabel("height above the bed [m]")
    A.set_title(r"(a) flume of Lesser et al.\ (2004), $H_s = 15$ cm")
    A.legend(fontsize=7, loc="upper right")
    A.grid(alpha=0.3)
    A = ax[1]
    names = [n for n in CASES if n != "lesser"]
    for s in "ab":
        x, y = [], []
        for n in names:
            if (n, s, 5) in res:
                o = res[(n, s, 5)]
                x.append(o["cm"][0])
                y.append(o["cz"][0])
                A.annotate(n[-2:].upper(), (o["cm"][0], o["cz"][0]), fontsize=6, xytext=(3, 2),
                           textcoords="offset points", color=col[s])
        A.loglog(x, y, "o" if s == "a" else "s", color=col[s], label=lab[s])
    for s in "ab":
        if ("lesser", s, 5) in res:
            o = res[("lesser", s, 5)]
            ok = np.array(LESSER_Z) < 0.11
            A.loglog(np.array(LESSER_C)[ok], o["cz"][ok], "^", color=col[s], mfc="none", ms=4,
                     label=("flume of Lesser et al., below 11 cm" if s == "a" else None))
    q = np.array([0.01, 10])
    A.loglog(q, q, "k-", lw=0.8)
    A.loglog(q, 2 * q, "k:", lw=0.8)
    A.loglog(q, 0.5 * q, "k:", lw=0.8)
    A.set_xlim(0.01, 10)
    A.set_ylim(0.01, 10)
    A.set_xlabel(r"measured [kg/m$^3$]")
    A.set_ylabel(r"NHFOAM [kg/m$^3$]")
    A.set_title("(b) at the sampling heights")
    A.legend(fontsize=7, loc="upper left")
    A.grid(alpha=0.3)
    A = ax[2]
    for n in CASES:
        if (n, "b", 5) not in res:
            continue
        p = CASES[n]
        ob = res[(n, "b", 5)]
        k = 0
        e = effective_stress(ob, p)
        ce = e["c"][list(ob["z"]).index(p["z"][k])]
        psi = e["psi"]
        mk = "^" if n == "lesser" else "o"
        if (n, "a", 5) in res:
            A.semilogy(psi, res[(n, "a", 5)]["cz"][k] / p["c"][k], mk, color=col["a"], ms=6)
        A.semilogy(psi, ob["cz"][k] / p["c"][k], mk, color=col["b"], ms=6)
        A.semilogy(psi, ce / p["c"][k], mk, color="k", mfc="none", ms=7)
        A.annotate("L" if n == "lesser" else n[-2:].upper(), (psi, ob["cz"][k] / p["c"][k]),
                   fontsize=6, xytext=(4, -2), textcoords="offset points", color=col["b"])
    A.semilogy([], [], "o", color=col["a"], label=lab["a"])
    A.semilogy([], [], "o", color=col["b"], label=lab["b"])
    A.semilogy([], [], "o", color="k", mfc="none",
               label="van Rijn's time-averaged stress (estimate)")
    A.semilogy([], [], "^", color="0.4", label="Lesser et al., 1.3 cm; circles: Delta Flume")
    A.axhline(1, color="k", lw=0.8)
    A.axhline(2, color="k", lw=0.8, ls=":")
    A.axhline(0.5, color="k", lw=0.8, ls=":")
    A.set_ylim(0.03, 5)
    A.set_xlim(0, 230)
    from matplotlib.ticker import FixedLocator, FormatStrFormatter, NullLocator
    A.yaxis.set_major_locator(FixedLocator([0.05, 0.1, 0.2, 0.5, 1, 2, 5]))
    A.yaxis.set_major_formatter(FormatStrFormatter("%g"))
    A.yaxis.set_minor_locator(NullLocator())
    A.set_xlabel(r"mobility number $\psi = U^2/((s-1) g d_{50})$")
    A.set_ylabel("computed over measured, lowest sample")
    A.set_title("(c) against the mobility of the waves")
    A.legend(fontsize=7, loc="upper left")
    A.grid(alpha=0.3)
    fig.tight_layout()
    latex_style.save(fig, out)
    print("wrote", out)


def plot_mean(top, out):
    """the figure of README 6.49: setting c (the reference concentration of
    van Rijn's time-averaged effective stress) against b and a"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, FormatStrFormatter, NullLocator
    import latex_style
    latex_style.use_latex()
    res = {}
    for name, setting, nz in RUNS:
        if done(top, f"{name}_{setting}_{nz}"):
            res[(name, setting, nz)] = analyse(top, name, setting, nz)
    col = {"a": "C0", "b": "C3", "c": "C2"}
    lab = {"a": "flat-bed inputs", "b": "van Rijn's inputs",
           "c": "van Rijn's inputs, time-averaged stress"}
    fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.6))
    A = ax[0]
    A.errorbar(LESSER_C, LESSER_Z, xerr=[np.array(LESSER_C) - LESSER_LO, np.array(LESSER_HI) - LESSER_C],
               fmt="ko", ms=4, capsize=2, label="measured (read from the figure)")
    A.plot(DELFT3D_C, DELFT3D_Z, "-", color="0.5", lw=1.2, label="DELFT3D (read from the figure)")
    for s_, nz, ls in (("b", 5, "-"), ("c", 5, "-"), ("c", 10, "--")):
        if ("lesser", s_, nz) in res:
            o = res[("lesser", s_, nz)]
            ok = o["c"] > 1e-6
            A.plot(o["c"][ok], o["z"][ok], ls, color=col[s_], marker="s" if nz == 5 else "x", ms=3,
                   label=f"{lab[s_]}, {nz} layers")
    A.set_xscale("log")
    A.set_xlim(1e-3, 10)
    A.set_ylim(0, 0.3)
    A.set_xlabel(r"concentration [kg/m$^3$]")
    A.set_ylabel("height above the bed [m]")
    A.set_title(r"(a) flume of Lesser et al.\ (2004), $H_s = 15$ cm")
    A.legend(fontsize=7, loc="upper right")
    A.grid(alpha=0.3)
    A = ax[1]
    for s_, mk in (("b", "s"), ("c", "o")):
        x, y = [], []
        for n in CASES:
            if n != "lesser" and (n, s_, 5) in res:
                o = res[(n, s_, 5)]
                x.append(o["cm"][0])
                y.append(o["cz"][0])
                A.annotate(n[-2:].upper(), (o["cm"][0], o["cz"][0]), fontsize=6, xytext=(3, 2),
                           textcoords="offset points", color=col[s_])
        A.loglog(x, y, mk, color=col[s_], label=lab[s_])
        if ("lesser", s_, 5) in res:
            o = res[("lesser", s_, 5)]
            ok = np.array(LESSER_Z) < 0.11
            A.loglog(np.array(LESSER_C)[ok], o["cz"][ok], "^", color=col[s_], mfc="none", ms=4)
    A.loglog([], [], "^", color="0.4", mfc="none", label="flume of Lesser et al., below 11 cm")
    q = np.array([0.01, 10])
    A.loglog(q, q, "k-", lw=0.8)
    A.loglog(q, 2 * q, "k:", lw=0.8)
    A.loglog(q, 0.5 * q, "k:", lw=0.8)
    A.set_xlim(0.01, 10)
    A.set_ylim(0.01, 10)
    A.set_xlabel(r"measured [kg/m$^3$]")
    A.set_ylabel(r"NHFOAM [kg/m$^3$]")
    A.set_title("(b) at the sampling heights")
    A.legend(fontsize=7, loc="upper left")
    A.grid(alpha=0.3)
    A = ax[2]
    for n in CASES:
        p = CASES[n]
        mk = "^" if n == "lesser" else "o"
        for s_ in "abc":
            if (n, s_, 5) in res:
                o = res[(n, s_, 5)]
                psi = (2 * res[(n, "b", 5)]["urms"]) ** 2 / ((S - 1) * G * p["d50"])
                A.semilogy(psi, o["cz"][0] / p["c"][0], mk, color=col[s_], ms=6)
                if s_ == "c":
                    A.annotate("L" if n == "lesser" else n[-2:].upper(), (psi, o["cz"][0] / p["c"][0]),
                               fontsize=6, xytext=(4, -2), textcoords="offset points", color=col[s_])
    for s_ in "abc":
        A.semilogy([], [], "o", color=col[s_], label=lab[s_])
    A.semilogy([], [], "^", color="0.4", label="Lesser et al., 1.3 cm; circles: Delta Flume")
    A.axhline(1, color="k", lw=0.8)
    A.axhline(2, color="k", lw=0.8, ls=":")
    A.axhline(0.5, color="k", lw=0.8, ls=":")
    A.set_ylim(0.03, 5)
    A.set_xlim(0, 230)
    A.yaxis.set_major_locator(FixedLocator([0.05, 0.1, 0.2, 0.5, 1, 2, 5]))
    A.yaxis.set_major_formatter(FormatStrFormatter("%g"))
    A.yaxis.set_minor_locator(NullLocator())
    A.set_xlabel(r"mobility number $\psi = U^2/((s-1) g d_{50})$")
    A.set_ylabel("computed over measured, lowest sample")
    A.set_title("(c) against the mobility of the waves")
    A.legend(fontsize=7, loc="upper left")
    A.grid(alpha=0.3)
    fig.tight_layout()
    latex_style.save(fig, out)
    print("wrote", out)


if __name__ == "__main__":
    if len(sys.argv) >= 3 and sys.argv[1] == "build":
        build(sys.argv[2], sys.argv[3:])
    elif len(sys.argv) == 3 and sys.argv[1] == "table":
        table(sys.argv[2])
    elif len(sys.argv) == 4 and sys.argv[1] == "plot":
        plot(sys.argv[2], sys.argv[3])
    elif len(sys.argv) == 4 and sys.argv[1] == "plotmean":
        plot_mean(sys.argv[2], sys.argv[3])
    else:
        sys.exit(__doc__)
