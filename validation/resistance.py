#!/usr/bin/env python3
"""Vegetation and porous structures: tests against theory.

    veg_<Cd>   regular waves (H = 5 cm, T = 1.5 s, h = 0.45 m) over 8 m of
               rigid stems 0.25 m high (1110 per m2, 5.2 cm wide): the wave
               height against Dalrymple et al. (1984),
               H/H0 = 1/(1 + beta x)
    por_<a>    long waves (T = 5 s, h = 0.4 m, 2 mm high) through a porous
               block of 1 m (n = 0.5) with linear resistance a: reflection
               and transmission against the long-wave solution with
               n d(eta)/dt + h du/dx = 0, S du/dt = -g d(eta)/dx - a u
               (Sollitt & Cross 1972; Madsen 1974)

usage: resistance.py build <dir>
       resistance.py check <dir> [<out.png>]
"""
import os
import sys
import math
import numpy as np
import swash_flumes as sf

G = 9.81
VEG = dict(h=0.45, H=0.05, T=1.5, x0=10.0, x1=18.0, hv=0.25, N=1110.0, bv=0.052,
           L=30.0, sponge=10.0, dx=0.04, dt=0.01, nz=5, endTime=60.0, tStat=45.0)
VEG_CD = [0.1, 0.3, 1.0]
POR = dict(h=0.4, H=0.002, T=5.0, x0=30.0, x1=31.0, n=0.5, gamma=0.34,
           L=60.0, sponge=30.0, dx=0.05, dt=0.02, nz=2, endTime=120.0, tStat=80.0)
POR_A = [0.5, 2.0, 8.0]


def wavenumber(T, h):
    om = 2 * math.pi / T
    k = om * om / G
    for _ in range(100):
        k = om * om / (G * math.tanh(k * h))
    return k


def flat(case, p, nh_extra):
    wave = f"""theory      linear;
        waveHeight  {p['H']:g};
        wavePeriod  {p['T']:g};
        depth       {p['h']:g};
        rampTime    {2 * p['T']:g};"""
    zones = f"""    outlet
    {{
        type        sponge;
        relaxEta    false;
        start       ({p['L']:g} 0 0);
        end         ({p['L'] + p['sponge']:g} 0 0);
        sigmaMax    3;
        exponent    2;
    }}
"""
    xs = np.arange(0.0, p["L"] + p["sponge"] + p["dx"] / 2, p["dx"])
    sf.flume(case, xs, np.full(len(xs), p["h"]), wave, p["h"], nz=p["nz"], dx=p["dx"], dt=p["dt"],
             endTime=p["endTime"], tStat=p["tStat"], film=0.005, brk="none", stations=[], gauge_dx=0.2,
             zones=zones, conv="Gauss filteredLinear2V 0.2 0", nh_extra=nh_extra,
             meta=f"test resistance\nTp {p['T']:g}\nHm0 {p['H']:g}\n")


def vegetation(case, Cd, p=VEG):
    flat(case, p, f"""
vegetation
{{
    meadow
    {{
        xRange    ({p['x0']:g} {p['x1']:g});
        height    {p['hv']:g};
        density   {p['N']:g};
        diameter  {p['bv']:g};
        Cd        {Cd:g};
    }}
}}
""")


def porous(case, a, p=POR):
    flat(case, p, f"""
porosity
{{
    block
    {{
        xRange    ({p['x0']:g} {p['x1']:g});
        n         {p['n']:g};
        gamma     {p['gamma']:g};
        linear    {a:g};
    }}
}}
""")


LIU = {   # Liu et al. (1999): reservoir depth [m], porosity, D50 [m]
    "rock": dict(h0=0.25, n=0.49, D50=0.0159),
    "beads": dict(h0=0.15, n=0.39, D50=0.003),
}


def liu_dam(case, material="rock", dx=0.005, nz=4, dt=0.0005, tend=2.0, alpha=200.0, beta=1.1):
    """Dam break through a porous dam (Liu et al. 1999, a test of Ma et al.
    2014): a tank of 0.892 m with a porous dam of 0.29 m in its middle
    (0.30 to 0.59 m) and water behind a gate at 0.28 m.  The numbers are
    the ones usually quoted for this test and are to be checked against
    the paper before a comparison with its figures."""
    import wetdry
    import structures
    m = LIU[material]
    wetdry.dambreak(case, h0=m["h0"], L=0.892, x0=0.28, dx=dx, nz=nz, dt=dt, tend=tend)
    times = " ".join(f"{t:g}" for t in np.arange(0.2, tend + 1e-9, 0.2))
    structures.append(case, f"""
porosity
{{
    dam
    {{
        xRange    (0.30 0.59);
        n         {m['n']:g};
        D50       {m['D50']:g};
        alpha     {alpha:g};
        beta      {beta:g};
    }}
}}
surfaceSnapshots ({times});
""")


def harmonics(case, p):
    """Gauge positions and the complex amplitude of the first harmonic over
    tStat..endTime (a whole number of periods)."""
    import conical_island as ci
    t, v = ci.read_nhfoam_gauges(case)
    root = os.path.join(case, "postProcessing", "gauges")
    fn = os.path.join(root, sorted(os.listdir(root), key=float)[0], "eta.dat")
    pos = {l.split()[1]: float(l.split("(")[1].split()[0]) for l in open(fn) if l.startswith("# G")}
    names = sorted(pos, key=pos.get)
    nper = int((p["endTime"] - p["tStat"]) / p["T"])
    s = (t > p["endTime"] - nper * p["T"] + 1e-9) & (t <= p["endTime"] + 1e-9)
    e = np.exp(2j * np.pi * t[s] / p["T"])
    return np.array([pos[n] for n in names]), np.array([2 * np.mean(v[n][s] * e) for n in names])


def dalrymple_beta(Cd, H0, p=VEG):
    k = wavenumber(p["T"], p["h"])
    kh, ks = k * p["h"], k * p["hv"]
    return (4.0 / (9.0 * math.pi) * Cd * p["bv"] * p["N"] * H0 * k
            * (math.sinh(ks) ** 3 + 3 * math.sinh(ks)) / ((math.sinh(2 * kh) + 2 * kh) * math.sinh(kh)))


def vegetation_check(case, Cd, p=VEG):
    x, A = harmonics(case, p)
    H = 2 * np.abs(A)
    # incident height: mean over one wavelength in front of the canopy
    Lw = 2 * math.pi / wavenumber(p["T"], p["h"])
    H0 = H[(x >= p["x0"] - Lw) & (x <= p["x0"])].mean()
    m = (x >= p["x0"]) & (x <= p["x1"])
    xr = x[m] - p["x0"]
    # least squares for H0/H = 1 + beta x
    beta = float(np.sum(xr * (H0 / H[m] - 1)) / np.sum(xr * xr))
    bt = dalrymple_beta(Cd, H0, p)
    Hend = np.interp(p["x1"], x, H)
    return dict(x=x, H=H, H0=H0, beta=beta, beta_theory=bt, Hend=Hend / H0, Hend_theory=1 / (1 + bt * (p["x1"] - p["x0"])))


def block_theory(a, p=POR, k0=None):
    """Reflection and transmission coefficients of long waves at a porous
    block with linear resistance."""
    om = 2 * math.pi / p["T"]
    h, n, Lb = p["h"], p["n"], p["x1"] - p["x0"]
    S = (1 + p["gamma"] * (1 - n) / n) / n
    if k0 is None:
        k0 = om / math.sqrt(G * h)
    f = S + 1j * a / om
    K = k0 * np.sqrt(n * f)
    # eta and the flux u h are continuous at both faces
    r = K / (k0 * f)
    M = np.array([[-1, 1, 1, 0],
                  [1, r, -r, 0],
                  [0, np.exp(1j * K * Lb), np.exp(-1j * K * Lb), -1],
                  [0, r * np.exp(1j * K * Lb), -r * np.exp(-1j * K * Lb), -1]], dtype=complex)
    R, A, B, T = np.linalg.solve(M, np.array([1, 1, 0, 0], dtype=complex))
    return abs(R), abs(T)


def porous_check(case, a, p=POR):
    x, A = harmonics(case, p)
    k = wavenumber(p["T"], p["h"])
    # incident and reflected waves in front of the block (least squares)
    m = (x >= p["x0"] - 12.0) & (x <= p["x0"] - 2.0)
    # eta = a cos(kx - wt) has the amplitude a exp(ikx) here
    E = np.c_[np.exp(1j * k * x[m]), np.exp(-1j * k * x[m])]
    ai, ar = np.linalg.lstsq(E, A[m], rcond=None)[0]
    mt = (x >= p["x1"] + 2.0) & (x <= p["x1"] + 12.0)
    at = np.abs(A[mt]).mean()
    Rt, Tt = block_theory(a, p)
    Rd, Td = block_theory(a, p, k0=k)
    return dict(R=abs(ar) / abs(ai), T=at / abs(ai), R_theory=Rt, T_theory=Tt, R_disp=Rd, T_disp=Td,
                x=x, amp=np.abs(A) / abs(ai))


def build(root):
    for Cd in VEG_CD:
        vegetation(os.path.join(root, f"veg_{Cd:g}"), Cd)
    for a in POR_A:
        porous(os.path.join(root, f"por_{a:g}"), a)
    porous(os.path.join(root, "por_0"), 0.0)


def check(root, out=None):
    veg = {Cd: vegetation_check(os.path.join(root, f"veg_{Cd:g}"), Cd) for Cd in VEG_CD
           if os.path.isdir(os.path.join(root, f"veg_{Cd:g}"))}
    print("vegetation: beta [1/m] fitted over the canopy and of Dalrymple et al. (1984); H at its end / H0")
    for Cd, r in veg.items():
        print(f"  Cd {Cd:g}: H0 {100 * r['H0']:.2f} cm, beta {r['beta']:.4f} ({r['beta_theory']:.4f}, "
              f"ratio {r['beta'] / r['beta_theory']:.3f}), H/H0 {r['Hend']:.3f} ({r['Hend_theory']:.3f})")
    por = {a: porous_check(os.path.join(root, f"por_{a:g}"), a) for a in [0.0] + POR_A
           if os.path.isdir(os.path.join(root, f"por_{a:g}"))}
    print("porous block: reflection and transmission (long-wave theory; the same with the wavenumber of the waves outside)")
    for a, r in por.items():
        print(f"  a {a:g} 1/s: R {r['R']:.4f} ({r['R_theory']:.4f}; {r['R_disp']:.4f}), "
              f"T {r['T']:.4f} ({r['T_theory']:.4f}; {r['T_disp']:.4f})")
    if out:
        from latex_style import use_latex, save
        use_latex()
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.4))
        p = VEG
        for i, (Cd, r) in enumerate(veg.items()):
            m = (r["x"] >= 6) & (r["x"] <= 22)
            ax[0].plot(r["x"][m], r["H"][m] / r["H0"], f"C{i}-", label=f"$C_D = {Cd:g}$")
            xs = np.linspace(p["x0"], p["x1"], 50)
            ax[0].plot(xs, 1 / (1 + r["beta_theory"] * (xs - p["x0"])), "k--", lw=1,
                       label="Dalrymple et al. (1984)" if i == 0 else None)
        ax[0].axvspan(p["x0"], p["x1"], color="0.92")
        ax[0].set_xlabel(r"$x$ [m]")
        ax[0].set_ylabel(r"$H/H_0$")
        ax[0].legend(fontsize=7)
        aa = np.linspace(0, 10, 100)
        RT = np.array([block_theory(a) for a in aa])
        ax[1].plot(aa, RT[:, 0], "C0-", label="$K_R$, theory")
        ax[1].plot(aa, RT[:, 1], "C1-", label="$K_T$, theory")
        ax[1].plot(list(por), [r["R"] for r in por.values()], "C0o", label="$K_R$, NHFOAM")
        ax[1].plot(list(por), [r["T"] for r in por.values()], "C1s", label="$K_T$, NHFOAM")
        ax[1].set_xlabel(r"linear resistance $a$ [1/s]")
        ax[1].set_ylabel("reflection, transmission")
        ax[1].legend(fontsize=7)
        for a_, tl in zip(ax, "ab"):
            a_.set_title(f"({tl})", loc="left", fontsize=9)
            a_.grid(alpha=0.3)
        fig.tight_layout()
        save(fig, out)


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build(sys.argv[2])
    else:
        check(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
