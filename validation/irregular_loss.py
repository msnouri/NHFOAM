#!/usr/bin/env python3
"""Loss of irregular waves on the way: which part is the convection scheme
and which part the time scheme.

SWASH's tutorial 3 scaled by 25 to a flume of constant depth: JONSWAP waves
(gamma 3.3) of H_s = 2 cm and T_p = 1 s on 0.4 m of water (kd = 1.7 at the
peak), components every 1/80 Hz from 0.5 to 3 f_p, dx = 4 cm (37 columns
per peak wavelength), dt = 0.01 s, 70 m of flume with a sponge behind it.
The amplitudes of all frequencies are taken over 80 s (80 to 160 s), which
the components up to 1.5 f_p have reached at 40 m.

    tvd_L2        limitedLinearV 1, two layers
    tvd_L2_small  the same with waves ten times smaller
    tvd_L5        limitedLinearV 1, five layers
    filtered_L2   filteredLinear2V 0.2 0, two layers
    blended_L2    localBlended filteredLinear2V 0.2 0 limitedLinearV 1
    filtered_L2_cn, blended_L2_cn  the last two with the time scheme
                  nhCrankNicolson 1 1 in place of backward

The time scheme (backward) multiplies the amplitude of a wave of angular
frequency w by 1 - (w dt)^4/4 per step, so over a distance x
    a(x)/a(0) = exp(-(w dt)^4/4  x/(c_g dt)),
which is 390 (dt/T)^3 c/c_g per wavelength.

usage: irregular_loss.py build <dir>
       irregular_loss.py plot <out.png> <dir> [<tutorial 3 with TVD>
                         <the same blended> [<blended, half the time step>
                         [<blended, Crank-Nicolson>]]]
"""
import os
import sys
import numpy as np
import swash_flumes as sf

G = 9.81
H0, HS, TP = 0.4, 0.02, 1.0
LENGTH, SPONGE = 70.0, 50.0
T0, T1 = 80.0, 160.0
DX, DT = 0.04, 0.01
BLENDED = "Gauss localBlended filteredLinear2V 0.2 0 limitedLinearV 1"
CN = "nhCrankNicolson 1 1"
CASES = {
    "tvd_L2": dict(nz=2),
    "tvd_L2_small": dict(nz=2, scale=0.1),
    "tvd_L5": dict(nz=5),
    "filtered_L2": dict(nz=2, conv="Gauss filteredLinear2V 0.2 0"),
    "blended_L2": dict(nz=2, conv=BLENDED),
    "filtered_L2_cn": dict(nz=2, conv="Gauss filteredLinear2V 0.2 0", ddt=CN),
    "blended_L2_cn": dict(nz=2, conv=BLENDED, ddt=CN),
}
LABELS = {
    "tvd_L2": "TVD, 2 layers",
    "tvd_L2_small": "TVD, 2 layers, waves ten times smaller",
    "tvd_L5": "TVD, 5 layers",
    "filtered_L2": "filtered central, 2 layers",
    "blended_L2": "blended, 2 layers",
    "filtered_L2_cn": "filtered central, Crank--Nicolson",
    "blended_L2_cn": "blended, Crank--Nicolson",
}


def group_velocity(f, h=H0):
    om = 2 * np.pi * f
    k = om * om / G
    for _ in range(100):
        k = om * om / (G * np.tanh(k * h))
    return 0.5 * om / k * (1 + 2 * k * h / np.sinh(2 * k * h))


def time_scheme_decay(f, x, dt=DT, h=H0):
    """Amplitude ratio over the distance x from the damping of BDF2."""
    return np.exp(-(2 * np.pi * f * dt) ** 4 / 4 * x / (group_velocity(f, h) * dt))


def jonswap(Hs, Tp, gamma=3.3, seed=1):
    fp = 1 / Tp
    f = np.arange(int(round(0.5 * fp * 80)), int(round(3 * fp * 80)) + 1) / 80.0
    sg = np.where(f <= fp, 0.07, 0.09)
    S = f ** -5.0 * np.exp(-1.25 * (f / fp) ** -4) * gamma ** np.exp(-0.5 * ((f / fp - 1) / sg) ** 2)
    a = np.sqrt(2 * S / 80.0)
    a *= Hs / (4 * np.sqrt(0.5 * (a * a).sum()))
    ph = np.random.default_rng(seed).uniform(0, 2 * np.pi, len(f))
    return list(zip(a, f, ph))


def build(case, nz=2, conv="Gauss limitedLinearV 1", scale=1.0, ddt="backward 1"):
    c = "\n".join(f"            ({a:.8g} {1 / f:.10g} 0 {p:.8g})" for a, f, p in jonswap(scale * HS, TP))
    wave = f"""theory      irregular;
        rampTime    10;
        components
        (
{c}
        );"""
    zones = f"""    outlet
    {{
        type        sponge;
        relaxEta    false;
        start       ({LENGTH:g} 0 0);
        end         ({LENGTH + SPONGE:g} 0 0);
        sigmaMax    3;
        exponent    2;
    }}
"""
    xs = np.arange(0.0, LENGTH + SPONGE + DX / 2, DX)
    sf.flume(case, xs, np.full(len(xs), H0), wave, H0, nz=nz, dx=DX, dt=DT, endTime=T1, tStat=T0,
             film=0.005, brk="none", stations=[], gauge_dx=0.5, zones=zones, conv=conv, ddt=ddt,
             meta=f"test loss\nTp {TP:g}\nHm0 {scale * HS:g}\n")


def variances(case, fmax=6.0):
    """Gauge positions, the frequencies k/80 Hz and the variance of each
    frequency at each gauge."""
    import conical_island as ci
    t, v = ci.read_nhfoam_gauges(case)
    root = os.path.join(case, "postProcessing", "gauges")
    fn = os.path.join(root, sorted(os.listdir(root), key=float)[0], "eta.dat")
    pos = {l.split()[1]: float(l.split("(")[1].split()[0]) for l in open(fn) if l.startswith("# G")}
    names = sorted(pos, key=pos.get)
    s = (t >= T0 - 1e-9) & (t < T1 - 1e-9)
    f = np.arange(1, int(fmax * 80) + 1) / 80.0
    E = np.exp(2j * np.pi * np.outer(f, t[s]))
    A = np.array([2 * (E * v[n][s]).mean(axis=1) for n in names]).T
    return np.array([pos[n] for n in names]), f, 0.5 * np.abs(A) ** 2


def plot(out, root, tutorial=()):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    fp = 1 / TP
    n = 3 if tutorial else 2
    fig, ax = plt.subplots(1, n, figsize=(4.2 * n, 3.4))
    data = {}
    for name in CASES:
        if os.path.isdir(os.path.join(root, name)):
            data[name] = variances(os.path.join(root, name))
    print("peak band (0.5-1.5 fp) and band above 1.5 fp, H_m0 over its value at 2 m")
    for name, (x, f, V) in data.items():
        pk = (f >= 0.5 * fp) & (f <= 1.5 * fp)
        h = 4 * np.sqrt(V[pk].sum(0))
        hi = 4 * np.sqrt(V[f > 1.5 * fp].sum(0))
        i2 = int(np.argmin(abs(x - 2)))
        m = (x >= 2) & (x <= 40)
        ax[0].plot(x[m], h[m] / h[i2], "--" if name.startswith("blended") else "-", label=LABELS[name])
        print(f"  {name:13s}" + " ".join(f" {q:g} m {np.interp(q, x, h) / h[i2]:.3f}/{np.interp(q, x, hi) / hi[i2]:.3f}"
                                         for q in (12, 24, 40)))
    ax[0].set_xlabel(r"$x$ [m]")
    ax[0].set_ylabel(r"$H_{m0}$ of the peak band / value at 2 m")
    ax[0].legend(fontsize=7)
    fc = np.arange(0.75, 2.01, 0.125)
    for name, mk in (("tvd_L2", "s"), ("tvd_L2_small", "^"), ("filtered_L2", "o"),
                     ("filtered_L2_cn", "D")):
        if name not in data:
            continue
        x, f, V = data[name]
        i2, i12 = int(np.argmin(abs(x - 2))), int(np.argmin(abs(x - 12)))
        r = [np.sqrt(V[abs(f - c) <= 0.0626][:, i12].sum() / V[abs(f - c) <= 0.0626][:, i2].sum()) for c in fc]
        ax[1].plot(fc, r, mk, ms=4, label=LABELS[name])
        print(f"  amplitude at 12 m over 2 m, {name}: " + " ".join(f"{c:g} Hz {v:.3f}" for c, v in zip(fc, r)))
    ff = np.linspace(0.7, 2.05, 100)
    ax[1].plot(ff, time_scheme_decay(ff, 10.0), "k-", lw=1, label=r"backward, $\exp[-(\omega\Delta t)^4 x/(4c_g\Delta t)]$")
    print("  time scheme: " + " ".join(f"{c:g} Hz {time_scheme_decay(c, 10.0):.3f}" for c in fc))
    ax[1].set_xlabel(r"$f$ [Hz]")
    ax[1].set_ylabel("amplitude at 12 m / amplitude at 2 m")
    ax[1].legend(fontsize=7)
    if tutorial:
        import swash_tutorials as st
        xs = np.arange(2.5, 760.0, 5.0)
        lin = st.linear_shoaling(xs, 0.5, 5.0)
        labels = ["TVD", "blended", r"blended, $\Delta t/2$", "blended, Crank--Nicolson"]
        for case, lab in zip(tutorial, labels):
            b = st.band_heights(case, xs)
            ax[2].plot(xs, b[:, 0] / lin, label=lab)
            print(f"  tutorial 3, {lab}: " + " ".join(
                f"{q:g} m Hs {np.interp(q, xs, b[:, 0]):.3f} peak {np.interp(q, xs, b[:, 1]):.3f}"
                for q in (2.5, 100, 300, 500)))
        ax[2].set_xlabel(r"$x$ [m]")
        ax[2].set_ylabel(r"$H_s$ / linear shoaling")
        ax[2].legend(fontsize=7)
    for a, t in zip(ax, "abc"):
        a.set_title(f"({t})", loc="left", fontsize=9)
        a.grid(alpha=0.3)
    fig.tight_layout()
    save(fig, out)


if __name__ == "__main__":
    if sys.argv[1] == "build":
        for name, kw in CASES.items():
            build(os.path.join(sys.argv[2], name), **kw)
    else:
        plot(sys.argv[2], sys.argv[3], sys.argv[4:])
