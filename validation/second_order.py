#!/usr/bin/env python3
"""Second-order wave generation (secondOrder yes): a bichromatic wave group
in a flume of constant depth.

Two waves (a = 1.5 cm, f = 0.55 and 0.45 Hz, depth 0.4 m: kh = 0.77 and
0.61) make groups of 10 s.  Their bound long wave has the amplitude
|D| a1 a2 everywhere (Hasselmann 1962; Longuet-Higgins & Stewart 1962).  A
linear wavemaker leaves it out and so makes a free long wave as well,
which travels at sqrt(g h) and beats with the bound one along the flume.

usage: second_order.py build <dir>                 cases linear, second
       second_order.py plot <out.png> <dir>        figure and numbers
"""
import os
import sys
import numpy as np
import swash_flumes as sf

G = 9.81
H0, A, F1, F2 = 0.4, 0.015, 0.55, 0.45
LENGTH, SPONGE = 70.0, 50.0
T0, T1 = 80.0, 160.0            # eight groups


def wavenumber(om, h):
    k = om * om / G
    for _ in range(200):
        k = om * om / (G * np.tanh(k * h))
    return k


def bound(a1, f1, a2, f2, h):
    """Amplitude (with its sign) and wave number of the bound long wave of
    two waves along one direction, f1 > f2 (Hasselmann 1962, as in the
    wave model of NHFOAM and in SWASH)."""
    o1, o2 = 2 * np.pi * f1, -2 * np.pi * f2
    k1, k2 = wavenumber(o1, h), wavenumber(-o2, h)
    k3, cosdt = k1 - k2, -1.0
    Dp = ((o1 + o2) * ((o1 * o2) ** 2 / G ** 2 - k1 * k2 * cosdt)
          - 0.5 * (o1 * k2 ** 2 / np.cosh(k2 * h) ** 2 + o2 * k1 ** 2 / np.cosh(k1 * h) ** 2))
    T1_ = Dp * G * (o1 + o2) / (o1 * o2) / (G * k3 * np.tanh(k3 * h) - (o1 + o2) ** 2)
    T2_ = -G * k1 * k2 / (2 * o1 * o2) * cosdt + 0.5 * (o1 * o1 + o1 * o2 + o2 * o2) / G
    return (T1_ + T2_) * a1 * a2, k3


def build(case, second, nz=2, dx=0.05, dt=0.01):
    x = np.array([0.0, LENGTH + SPONGE])
    wave = f"""theory      irregular;
        rampTime    10;
        secondOrder {'yes' if second else 'no'};
        components
        (
            ({A:g} {1 / F1:.10g} 0 0)
            ({A:g} {1 / F2:.10g} 0 0)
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
    xs = np.arange(0.0, LENGTH + SPONGE + dx / 2, dx)
    sf.flume(case, xs, np.full(len(xs), H0), wave, H0, nz=nz, dx=dx, dt=dt, endTime=T1,
             tStat=T0, film=0.005, brk="none", stations=[], gauge_dx=0.5, zones=zones,
             meta="test bichromatic\nTp 2\nHm0 0\n")


def amplitudes(case):
    """x and the complex amplitudes at F1, F2 and F1 - F2 over T0..T1."""
    import conical_island as ci
    t, v = ci.read_nhfoam_gauges(case)
    root = os.path.join(case, "postProcessing", "gauges")
    fn = os.path.join(root, sorted(os.listdir(root), key=float)[0], "eta.dat")
    pos = {l.split()[1]: float(l.split("(")[1].split()[0]) for l in open(fn) if l.startswith("# G")}
    names = sorted(pos, key=pos.get)
    s = (t >= T0 - 1e-9) & (t < T1 - 1e-9)
    ts = t[s]
    out = []
    for f in (F1, F2, F1 - F2):
        e = np.exp(2j * np.pi * f * ts)
        out.append(np.array([2 * np.mean(v[n][s] * e) for n in names]))
    return np.array([pos[n] for n in names]), out


if __name__ == "__main__":
    if sys.argv[1] == "build":
        os.makedirs(sys.argv[2], exist_ok=True)
        os.chdir(sys.argv[2])
        build("linear", False)
        build("second", True)
    else:
        from latex_style import use_latex, save
        use_latex()
        import matplotlib.pyplot as plt
        out, root = sys.argv[2:4]
        e2, kb = bound(A, F1, A, F2, H0)
        dom = 2 * np.pi * (F1 - F2)
        kf = wavenumber(dom, H0)
        fig, ax = plt.subplots(figsize=(6.4, 3.2))
        xx = np.linspace(0, LENGTH, 400)
        ax.plot(xx, 1000 * abs(e2) * np.ones_like(xx), "k", lw=0.8, label="bound long wave, theory")
        ax.plot(xx, 1000 * abs(e2) * abs(1 - np.exp(1j * (kf - kb) * xx)), "k:", lw=0.8,
                label="bound and a free wave that cancels it at $x=0$")
        print(f"bound long wave: amplitude {1000 * e2:.3f} mm, k {kb:.4f} 1/m (cb {dom / kb:.3f} m/s); "
              f"free wave k {kf:.4f} 1/m; beat length {2 * np.pi / (kb - kf):.1f} m")
        for case, label, col, ls in (("linear", "NHFOAM, linear generation", "#c0392b", "--"),
                                     ("second", "NHFOAM, second-order generation", "#1f5fa8", "-")):
            x, (a1, a2, al) = amplitudes(os.path.join(root, case))
            k = x <= LENGTH
            ax.plot(x[k], 1000 * abs(al[k]), color=col, ls=ls, lw=1.3, label=label)
            m = (x >= 5) & (x <= LENGTH - 5)
            print(f"{case}: |eta| at f1 - f2 over 5-{LENGTH - 5:g} m: mean {1000 * abs(al[m]).mean():.2f} mm, "
                  f"min {1000 * abs(al[m]).min():.2f}, max {1000 * abs(al[m]).max():.2f} mm; rms from the "
                  f"bound amplitude {1000 * np.sqrt(np.mean((abs(al[m]) - abs(e2)) ** 2)):.2f} mm; primary "
                  f"amplitudes {1000 * abs(a1[m]).mean():.2f} and {1000 * abs(a2[m]).mean():.2f} mm")
            # e2 cos(kb x - dom t) has the amplitude e2 exp(i kb x) here
            ph = np.degrees(np.angle(al * np.exp(-1j * kb * x) / e2))
            i = [int(np.argmin(abs(x - v))) for v in (1, 10, 20, 30, 40, 50, 60)]
            print("   at x = 1, 10, ..., 60 m: amplitude " + " ".join(f"{1000 * abs(al[j]):.2f}" for j in i)
                  + " mm; phase against the bound wave " + " ".join(f"{ph[j]:.0f}" for j in i) + " deg")
        ax.set_xlabel(r"$x$ [m]"); ax.set_ylabel(r"amplitude at $f_1 - f_2$ [mm]")
        ax.set_xlim(0, LENGTH); ax.set_ylim(0, None); ax.grid(alpha=0.3)
        ax.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        save(fig, out)
