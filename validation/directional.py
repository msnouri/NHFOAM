#!/usr/bin/env python3
"""Short-crested waves in a basin (roadmap: directional spreading, and the
bound long waves of crossing components).

spread   A flat basin with periodic sides, 0.4572 m deep: a JONSWAP
         spectrum (Tp = 1.3 s) with the directional distribution
         cos^2s(theta/2) from the wavemaker at x = 0 and a sponge behind.
         With `summation single` every component has its own frequency, and
         the frequencies are multiples of 1/CYCLE.  The surface along lines
         across the basin is transformed in time and along y, which gives
         every component by itself (frequency and transverse wave number),
         and a fit over the lines separates the incident from the reflected
         part.  Cases narrow (s = 65), broad (s = 6) and double (s = 6 with
         all directions at every frequency, where the components of one
         frequency are phase-locked).

cross    Two waves (0.55 and 0.45 Hz, 1.5 cm, depth 0.4 m) that cross at an
         angle, with periodic sides: the long wave at the difference
         frequency against the bound wave of second-order theory (Hasselmann
         1962; Sharma & Dean 1981), with and without `secondOrder`.

shoal    The elliptical shoal of Vincent & Briggs (1989): the regular
         non-breaking wave (T = 1.3 s) against the wave heights measured
         along section 4, 6.1 m behind the centre of the shoal (nine points,
         read from the FUNWAVE benchmark of Choi & Seo; path DATA), and the
         same shoal under the narrow and the broad spectrum.
shoalvb  The spectral cases N1 and B1 of the experiment (TMA, Hm0 = 7.75 cm,
         Tp = 1.3 s, gamma = 2, wrapped-normal spreading 10 and 30 deg)
         against Hs/Hs0 measured along sections 3 and 4 (DATA/VB_DATA, read
         from Figs. 15-18 of Nwogu & Demirbilek 2001, which show the data of
         Vincent & Briggs).

usage: directional.py build <dir> [spread|cross|shoal|shoalvb ...]
       directional.py plot <out.png> <dir> spread|cross|shoal|shoalvb
"""
import os
import re
import subprocess
import sys
import numpy as np
import make_case as mc

G = 9.81
DATA = "/home/claude/data_vb"       # not in the repository

# spread
HS, TP, GAMMA, DEPTH = 0.0254, 1.3, 2.0, 0.4572
CYCLE, NF, ND = 200.0, 18, 11
FMIN = 0.3975                       # the components start at 0.4 Hz
DF = ND / CYCLE                     # width of a frequency bin: 0.055 Hz
WIDTH, LENGTH, SPONGE = 15.0, 10.0, 4.0
LINES = (2.0, 2.6, 3.5, 4.7, 6.0, 7.0)
T0 = 40.0
SPREAD = {"narrow": dict(s=65.0, maxAngle=30.0, summation="single"),
          "broad": dict(s=6.0, maxAngle=60.0, summation="single"),
          "double": dict(s=6.0, maxAngle=60.0, summation="double")}

# cross
CH, CA, F1, F2 = 0.4, 0.015, 0.55, 0.45
CL, CS = 40.0, 40.0
CT0, CT1 = 80.0, 160.0
# (width, transverse mode of wave 1, of wave 2, columns across)
CROSS = {"a00": (16.0, 0, 0, 4), "a06": (32.0, 1, 0, 20), "a27": (16.0, 1, -1, 40),
         "a55": (8.0, 1, -1, 20)}
CROSS_LINEAR = ("a00", "a06", "a27")

# shoal
SH_T, SH_H, SH_XC, SH_L, SH_SP = 1.3, 0.0254, 6.1, 15.0, 4.0
SH_SEC = 12.2


def wavenumber(om, h):
    k = om * om / G
    for _ in range(200):
        k = om * om / (G * np.tanh(k * h))
    return k


def quantize(k, angle, W):
    """Sine of the direction nearest to `angle` [rad] that fits the width
    W, as in the wave model."""
    dk = 2 * np.pi / (k * W)
    return np.clip(dk * np.round(np.sin(angle) / dk), -1 + 1e-12, 1 - 1e-12)


# ---------------------------------------------------------------- mesh ----

def box(case, L, W, h0, dx, dy, nz, wave, gauges, dt, endTime, sponge, depth=None,
        cyclic=True, extra="", relaxEta=True, nproc=1, second=False):
    """Basin 0..L x 0..W with the wavemaker at x = 0 and a sponge over the
    last `sponge` metres; periodic or closed sides; depth(x, y) or h0."""
    nx, ny = int(round(L / dx)), int(round(W / dy))
    if cyclic:
        sides = """    south   { type cyclic; neighbourPatch north; faces ((0 1 5 4)); }
    north   { type cyclic; neighbourPatch south; faces ((3 7 6 2)); }"""
    else:
        sides = """    south   { type wall;  faces ((0 1 5 4)); }
    north   { type wall;  faces ((3 7 6 2)); }"""
    mc.write(case, "system/blockMeshDict", "dictionary", f"""
scale   1;
vertices
(
    (0 0 {-h0}) ({L} 0 {-h0}) ({L} {W} {-h0}) (0 {W} {-h0})
    (0 0 0) ({L} 0 0) ({L} {W} 0) (0 {W} 0)
);
blocks ( hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) simpleGrading (1 1 1) );
edges ();
boundary
(
    surface {{ type patch; faces ((4 5 6 7)); }}
    bottom  {{ type wall;  faces ((0 3 2 1)); }}
    left    {{ type wall;  faces ((0 4 7 3)); }}
    right   {{ type wall;  faces ((1 2 6 5)); }}
{sides}
);
mergePatchPairs ();
""")
    gtxt = "\n".join(f"    {n}    ({x:.5g} {y:.5g} 0);" for n, x, y in gauges)
    mc.constant_files(case, nh_extra=f"""
gauges
{{
{gtxt}
}}

forcingZones
{{
    outlet
    {{
        type        sponge;{'' if relaxEta else chr(10) + '        relaxEta    false;'}
        start       ({L - sponge:g} 0 0);
        end         ({L:g} 0 0);
        sigmaMax    {3 if not relaxEta else 10};
        exponent    2;
    }}
}}
{extra}""")
    mc.system_files(case, endTime=endTime, deltaT=dt, writeInterval=int(round(endTime / dt)),
                    nCorr=3, nNonOrth=1 if depth else 0, pTol=1e-8)
    walls = ("left", "right") if cyclic else ("left", "right", "south", "north")
    mc.common_fields(case, walls=walls, empty=False, constraint_types=cyclic)
    mc.set_patch(case, "U", "left", mc.wave_bc("left", wave, absorb=True))
    if nproc > 1:
        mc.write(case, "system/decomposeParDict", "dictionary", f"""numberOfSubdomains {nproc};
method          structured;
structuredCoeffs
{{
    method      simple;
    patches     (bottom);
    simpleCoeffs
    {{
        n       ({nproc} 1 1);
    }}
}}
""")
        mc.allrun(case, f"""
runApplication decomposePar
mpirun -n {nproc} NHFOAM -parallel > log.NHFOAM 2>&1
""")
    else:
        mc.allrun(case, """
runApplication NHFOAM
""")
    subprocess.run(["blockMesh", "-case", case], check=True,
                   stdout=open(os.path.join(case, "log.blockMesh"), "w"))
    if depth:
        pf = os.path.join(case, "constant/polyMesh/points")
        txt = open(pf).read()
        head, rest = txt.split("(", 1)
        body, tail = rest.rsplit(")", 1)
        P = np.array(re.findall(r"\(([-0-9.eE+]+) ([-0-9.eE+]+) ([-0-9.eE+]+)\)", body), float)
        h = depth(P[:, 0], P[:, 1])
        P[:, 2] = -h + (P[:, 2] + h0) / h0 * h
        with open(pf, "w") as f:
            f.write(head + "(\n")
            f.writelines(f"({p[0]:.10g} {p[1]:.10g} {p[2]:.10g})\n" for p in P)
            f.write(")" + tail)


def read_lines(case):
    """t and {line: (x, y[ny], eta[nt, ny])} of the gauges L<i>_<j>."""
    import conical_island as ci
    t, v = ci.read_nhfoam_gauges(case)
    root = os.path.join(case, "postProcessing", "gauges")
    fn = os.path.join(root, sorted(os.listdir(root), key=float)[0], "eta.dat")
    pos = {}
    for l in open(fn):
        if l.startswith("# ") and "(" in l:
            pos[l.split()[1]] = tuple(float(c) for c in l.split("(")[1].split(")")[0].split()[:2])
    out = {}
    for i in sorted({int(n[1:].split("_")[0]) for n in pos if n[0] == "L"}):
        names = sorted((n for n in pos if n.startswith(f"L{i}_")), key=lambda n: int(n.split("_")[1]))
        out[i] = (pos[names[0]][0], np.array([pos[n][1] for n in names]),
                  np.array([v[n] for n in names]).T)
    return t, out


def line_gauges(xs, W, dy):
    ny = int(round(W / dy))
    return [(f"L{i}_{j}", x, (j + 0.5) * dy) for i, x in enumerate(xs) for j in range(ny)]


# -------------------------------------------------------------- spread ----

def jonswap(f, Tp, gamma):
    fp = 1 / Tp
    sig = np.where(f <= fp, 0.07, 0.09)
    return f ** -5.0 * np.exp(-1.25 * (fp / f) ** 4) * gamma ** np.exp(-(f - fp) ** 2 / (2 * (sig * fp) ** 2))


def spread_components(s, maxAngle, summation="single", **_):
    """The components of the wave model (frequency, amplitude, angle [rad]
    before it is fitted to the width)."""
    fm = FMIN + (np.arange(NF) + 0.5) * DF
    m0 = (jonswap(fm, TP, GAMMA) * DF).sum()
    scale = (0.25 * HS) ** 2 / m0
    dth = 2 * maxAngle / ND
    ang = np.radians(-maxAngle + (np.arange(ND) + 0.5) * dth)
    D = np.cos(0.5 * ang) ** (2 * s)
    D /= D.sum()
    out = []
    for i in range(NF):
        for j in range(ND):
            f = FMIN + (i + (j + 0.5) / ND) * DF if summation == "single" else fm[i]
            out.append((f, np.sqrt(2 * scale * jonswap(np.array(f), TP, GAMMA) * DF * D[j]), ang[j]))
    return np.array(out)


def spread_build(case, name, dx=0.075, dy=0.15, nz=2, dt=0.02):
    p = SPREAD[name]
    wave = f"""theory      irregular;
        depth       {DEPTH:g};
        direction   (1 0 0);
        rampTime    5;
        Hs          {HS:g};
        Tp          {TP:g};
        gamma       {GAMMA:g};
        nFrequencies {NF};
        fMin        {FMIN:.10g};
        fMax        {FMIN + NF * DF:.10g};
        nDirections {ND};
        spreading   {p['s']:g};
        maxAngle    {p['maxAngle']:g};
        summation   {p['summation']};
        periodicWidth {WIDTH:g};"""
    L = LENGTH + SPONGE
    L = round(L / dx) * dx
    box(case, L, WIDTH, DEPTH, dx, dy, nz, wave, line_gauges(LINES, WIDTH, dy), dt,
        T0 + (CYCLE if name != "double" else 0.5 * CYCLE), SPONGE)


def small(case):
    """A short run for the regression suite: both summations are covered
    by nDirections with the default, the bound long waves of crossing
    components and periodic sides."""
    wave = """theory      irregular;
        depth       0.4;
        direction   (1 0 0);
        rampTime    2;
        Hs          0.02;
        Tp          1.3;
        gamma       2;
        nFrequencies 6;
        fMin        0.5;
        fMax        1.2;
        nDirections 5;
        spreading   6;
        maxAngle    50;
        secondOrder yes;
        periodicWidth 3;"""
    g = [(f"L{i}_{j}", x, (j + 0.5) * 0.75) for i, x in enumerate((1.0, 3.0)) for j in range(4)]
    box(case, 6.0, 3.0, 0.4, 0.1, 0.15, 2, wave, g, 0.02, 8.0, 2.0)


def spread_analysis(case, name):
    """Per component: target amplitude, frequency, sine of its direction,
    incident and reflected amplitude from the fit over the lines, and the
    amplitude at every line; Hm0 at every gauge."""
    t, lines = read_lines(case)
    s = (t > T0 + 1e-9) & (t <= T0 + CYCLE + 1e-9)
    nt = int(s.sum())
    xs = np.array([lines[i][0] for i in lines])
    y = lines[0][1]
    ny = len(y)
    # A[line, n, m]: eta = sum Re A exp(i(ky y - om t)), om = 2 pi n/CYCLE
    A = np.array([np.fft.fft(np.fft.ifft(lines[i][2][s], axis=0), axis=1) / ny * 2 for i in lines])
    hm0 = np.array([4 * lines[i][2][s].std(axis=0) for i in lines])
    comps = spread_components(**SPREAD[name])
    rows = []
    for f, a, ang in comps:
        om = 2 * np.pi * f
        k = wavenumber(om, DEPTH)
        sn = quantize(k, ang, WIDTH)
        m = int(round(sn * k * WIDTH / (2 * np.pi)))
        n = int(round(f * CYCLE))
        kx = k * np.sqrt(1 - sn * sn)
        a_l = A[:, n % nt, m % ny] * np.exp(-1j * (m * 2 * np.pi / WIDTH) * 0)
        M = np.c_[np.exp(1j * kx * xs), np.exp(-1j * kx * xs)]
        inc, ref = np.linalg.lstsq(M, a_l, rcond=None)[0]
        rows.append((f, a, sn, abs(inc), abs(ref)) + tuple(abs(a_l)))
    return np.array(rows), hm0, A, xs


def stats(a, sn):
    """Hm0, mean direction and directional spread [deg] of components."""
    th = np.degrees(np.arcsin(sn))
    w = a * a
    mean = (w * th).sum() / w.sum()
    return 4 * np.sqrt(0.5 * w.sum()), mean, np.sqrt((w * (th - mean) ** 2).sum() / w.sum())


def spread_plot(out, root):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 2, figsize=(7.4, 5.6))
    cols = {"narrow": "#1f5fa8", "broad": "#c0392b", "double": "#7f8c8d"}
    for name in ("narrow", "broad"):
        case = os.path.join(root, name)
        if not os.path.isdir(os.path.join(case, "postProcessing")):
            continue
        R, hm0, A, xs = spread_analysis(case, name)
        f, a, sn, inc, ref = R.T[:5]
        th = np.degrees(np.arcsin(sn))
        nominal = spread_components(**SPREAD[name])
        hT, mT, sT = stats(a, sn)
        hN, mN, sN = stats(nominal[:, 1], np.sin(nominal[:, 2]))
        hI, mI, sI = stats(inc, sn)
        print(f"{name}: target Hm0 {1000 * hT:.2f} mm, spread {sT:.2f} deg (before the fit to the width "
              f"{sN:.2f} deg), mean direction {mT:.2f} deg")
        print(f"   incident: Hm0 {1000 * hI:.2f} mm ({100 * (hI / hT - 1):+.1f}%), spread {sI:.2f} deg, "
              f"mean direction {mI:.2f} deg; reflected Hm0 {1000 * stats(ref, sn)[0]:.2f} mm "
              f"({100 * stats(ref, sn)[0] / hI:.1f}% of the incident)")
        for j, x in enumerate(xs):
            al = R[:, 5 + j]
            print(f"   x = {x:g} m: Hm0 of the components {1000 * stats(al, sn)[0]:.2f} mm, spread "
                  f"{stats(al, sn)[2]:.2f} deg; Hm0 = 4 std at the gauges {1000 * hm0[j].mean():.2f} mm, "
                  f"min {1000 * hm0[j].min():.2f}, max {1000 * hm0[j].max():.2f} "
                  f"(std {100 * hm0[j].std() / hm0[j].mean():.1f}%)")
        # energy that is not at a target component (first line and last)
        for j in (0, len(xs) - 1):
            tot = 0.5 * (abs(A[j]) ** 2).sum() / 4 * 2
            print(f"   x = {xs[j]:g} m: variance in the target components "
                  f"{100 * 0.5 * (R[:, 5 + j] ** 2).sum() / lines_var(A[j]):.1f}% of the total")
        r = inc / a
        w = a * a
        print("   incident/target amplitude by frequency: " + ", ".join(
            f"{lo:.2f}-{hi:.2f} Hz {np.sqrt((w * r * r)[(f >= lo) & (f < hi)].sum() / w[(f >= lo) & (f < hi)].sum()):.3f}"
            for lo, hi in ((0.4, 0.6), (0.6, 0.8), (0.8, 1.0), (1.0, 1.2), (1.2, 1.4))))
        ath = abs(th)
        print("   by direction: " + ", ".join(
            f"{lo:g}-{hi:g} deg {np.sqrt((w * r * r)[(ath >= lo) & (ath < hi)].sum() / max(w[(ath >= lo) & (ath < hi)].sum(), 1e-30)):.3f}"
            for lo, hi in ((0, 10), (10, 20), (20, 30), (30, 45), (45, 90))
            if ((ath >= lo) & (ath < hi)).any()))
        # panels: frequency spectrum, directional distribution
        fe = FMIN + np.arange(NF + 1) * DF
        fc = 0.5 * (fe[1:] + fe[:-1])
        ax = axs[0, 0]
        St = np.array([0.5 * (a[(f >= lo) & (f < hi)] ** 2).sum() / DF for lo, hi in zip(fe[:-1], fe[1:])])
        Si = np.array([0.5 * (inc[(f >= lo) & (f < hi)] ** 2).sum() / DF for lo, hi in zip(fe[:-1], fe[1:])])
        ax.plot(fc, 1e4 * St, color=cols[name], lw=0.9, label=f"target, {name}")
        ax.plot(fc, 1e4 * Si, "o", color=cols[name], ms=3.5, mfc="none", label=f"NHFOAM, {name}")
        ax = axs[0, 1]
        # directional distribution, every component spread over 4 degrees
        tt = np.linspace(-75, 75, 301)
        ker = np.exp(-0.5 * ((tt[:, None] - th[None, :]) / 4.0) ** 2) / (4.0 * np.sqrt(2 * np.pi))
        ax.plot(tt, ker @ w / w.sum(), color=cols[name], lw=0.9, label=f"target, {name}")
        ax.plot(tt, ker @ inc ** 2 / w.sum(), "--", color=cols[name], lw=1.3, label=f"NHFOAM, {name}")
        ax = axs[1, 0]
        big = a > 0.02 * a.max()
        sc = ax.scatter(f[big], th[big], c=r[big], s=9, cmap="RdBu_r", vmin=0.7, vmax=1.3,
                        marker="o" if name == "broad" else "s", lw=0)
    axs[0, 0].set_xlabel(r"$f$ [Hz]"); axs[0, 0].set_ylabel(r"$S(f)$ [cm$^2$/Hz]")
    axs[0, 1].set_xlabel(r"$\theta$ [deg]"); axs[0, 1].set_ylabel(r"$D(\theta)$ [1/deg]")
    axs[0, 1].set_ylim(0, 0.045)
    axs[1, 0].set_xlabel(r"$f$ [Hz]"); axs[1, 0].set_ylabel(r"$\theta$ [deg]")
    cb = fig.colorbar(sc, ax=axs[1, 0], pad=0.02)
    cb.set_label("incident / target amplitude")
    ax = axs[1, 1]
    for name in ("broad", "double"):
        case = os.path.join(root, name)
        if not os.path.isdir(os.path.join(case, "postProcessing")):
            continue
        t, lines = read_lines(case)
        # broad: the whole cycle; double: five beats of neighbouring bins
        s = (t > T0 + 1e-9) & (t <= T0 + (CYCLE if name == "broad" else 5 / DF) + 1e-9)
        allh = []
        for i in lines:
            x, y, e = lines[i]
            h = 4 * e[s].std(axis=0)
            allh.append(h)
            if i in (1, 4):
                ax.plot(y, h / HS, color=cols[name], lw=1.0, ls="-" if i == 1 else "--",
                        label=f"summation {'single' if name == 'broad' else 'double'}, $x={x:g}$ m")
        allh = np.array(allh)
        print(f"{name}: Hm0 = 4 std over all gauges: mean {1000 * allh.mean():.2f} mm, min "
              f"{1000 * allh.min():.2f}, max {1000 * allh.max():.2f}, std {100 * allh.std() / allh.mean():.1f}%")
    ax.set_xlabel(r"$y$ [m]"); ax.set_ylabel(r"$H_{m0}/H_{m0,\mathrm{target}}$")
    ax.set_xlim(0, WIDTH); ax.set_ylim(0, None)
    for ax in axs.ravel():
        ax.grid(alpha=0.3)
    for ax in (axs[0, 0], axs[0, 1], axs[1, 1]):
        ax.legend(frameon=False, fontsize=7)
    fig.tight_layout()
    save(fig, out)


def lines_var(A):
    """Variance of the surface along a line from its amplitudes A[n, m]
    (all frequencies above zero, both signs)."""
    nt = A.shape[0]
    return 0.5 * (abs(A[1:nt // 2]) ** 2).sum()


# --------------------------------------------------------------- cross ----

def bound(a1, f1, s1, a2, f2, s2, h):
    """Amplitude (with its sign) and the wave-number vector of the bound
    long wave at f1 - f2 of two waves with the direction sines s1 and s2
    (Hasselmann 1962, the form of the wave model and of SWASH)."""
    o1, o2 = 2 * np.pi * f1, -2 * np.pi * f2
    k1, k2 = wavenumber(o1, h), wavenumber(-o2, h)
    kv = np.array([k1 * np.sqrt(1 - s1 * s1) - k2 * np.sqrt(1 - s2 * s2), k1 * s1 - k2 * s2])
    k3 = np.hypot(*kv)
    cosdt = -(np.sqrt((1 - s1 * s1) * (1 - s2 * s2)) + s1 * s2)
    Dp = ((o1 + o2) * ((o1 * o2) ** 2 / G ** 2 - k1 * k2 * cosdt)
          - 0.5 * (o1 * k2 ** 2 / np.cosh(k2 * h) ** 2 + o2 * k1 ** 2 / np.cosh(k1 * h) ** 2))
    T1_ = Dp * G * (o1 + o2) / (o1 * o2) / (G * k3 * np.tanh(k3 * h) - (o1 + o2) ** 2)
    T2_ = -G * k1 * k2 / (2 * o1 * o2) * cosdt + 0.5 * (o1 * o1 + o1 * o2 + o2 * o2) / G
    return (T1_ + T2_) * a1 * a2, kv


def bound_sharma_dean(a1, f1, s1, a2, f2, s2, h):
    """The same amplitude from the difference kernel of Sharma & Dean
    (1981), written independently of `bound`."""
    o1, o2 = 2 * np.pi * f1, 2 * np.pi * f2
    k1, k2 = wavenumber(o1, h), wavenumber(o2, h)
    R1, R2 = o1 * o1 / G, o2 * o2 / G
    cosd = np.sqrt((1 - s1 * s1) * (1 - s2 * s2)) + s1 * s2
    km = np.sqrt(k1 * k1 + k2 * k2 - 2 * k1 * k2 * cosd)
    q1, q2 = np.sqrt(R1), np.sqrt(R2)
    Dm = ((q1 - q2) * (q2 * (k1 * k1 - R1 * R1) - q1 * (k2 * k2 - R2 * R2))
          + 2 * (q1 - q2) ** 2 * (k1 * k2 * cosd + R1 * R2)) / ((q1 - q2) ** 2 - km * np.tanh(km * h))
    return 0.5 * a1 * a2 * ((Dm - (k1 * k2 * cosd + R1 * R2)) / (q1 * q2) + (R1 + R2))


def cross_sines(name):
    W, n1, n2 = CROSS[name][:3]
    k1, k2 = wavenumber(2 * np.pi * F1, CH), wavenumber(2 * np.pi * F2, CH)
    return W, 2 * np.pi * n1 / (W * k1), 2 * np.pi * n2 / (W * k2)


def cross_build(case, name, second, dx=0.1, nz=2, dt=0.02):
    W, s1, s2 = cross_sines(name)
    ny = CROSS[name][3]
    wave = f"""theory      irregular;
        depth       {CH:g};
        direction   (1 0 0);
        rampTime    10;
        secondOrder {'yes' if second else 'no'};
        periodicWidth {W:g};
        components
        (
            ({CA:g} {1 / F1:.10g} {np.degrees(np.arcsin(s1)):.10g} 0)
            ({CA:g} {1 / F2:.10g} {np.degrees(np.arcsin(s2)):.10g} 0)
        );"""
    xs = np.arange(1.0, CL + 0.01, 1.0)
    box(case, CL + CS, W, CH, dx, W / ny, nz, wave, line_gauges(xs, W, W / ny), dt, CT1, CS,
        relaxEta=False)


def cross_analysis(case, name):
    """x and the complex amplitudes of the two waves and of the long wave
    at the transverse wave number of the bound wave."""
    W, n1, n2 = CROSS[name][:3]
    t, lines = read_lines(case)
    s = (t >= CT0 - 1e-9) & (t < CT1 - 1e-9)
    ts = t[s]
    x = np.array([lines[i][0] for i in lines])
    out = []
    for f, m in ((F1, n1), (F2, n2), (F1 - F2, n1 - n2)):
        res = []
        for i in lines:
            _, y, e = lines[i]
            w = np.exp(2j * np.pi * f * ts)[:, None] * np.exp(-2j * np.pi * m * y / W)[None, :]
            res.append(2 * np.mean(e[s] * w))
        out.append(np.array(res))
    return x, out


def cross_plot(out, root):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 3, figsize=(7.6, 2.9))
    panel = {"a06": axs[0], "a27": axs[1]}
    # theory against the angle between the two waves (wave 1 and 2 at
    # opposite angles in proportion to the modes of a27)
    dth = np.linspace(0, 70, 141)
    k1, k2 = wavenumber(2 * np.pi * F1, CH), wavenumber(2 * np.pi * F2, CH)
    th = []
    for d in dth:
        # k1 sin(t1) = -k2 sin(t2), t1 - t2 = d
        t1 = np.arctan2(k2 * np.sin(np.radians(d)), k1 + k2 * np.cos(np.radians(d)))
        th.append((np.sin(t1), np.sin(t1 - np.radians(d))))
    e_th = np.array([bound(CA, F1, a, CA, F2, b, CH)[0] for a, b in th])
    e_sd = np.array([bound_sharma_dean(CA, F1, a, CA, F2, b, CH) for a, b in th])
    print(f"Hasselmann form against Sharma & Dean over 0-70 deg: largest difference "
          f"{1000 * abs(e_th - e_sd).max():.4f} mm of {1000 * abs(e_th).max():.3f} mm")
    ax = axs[2]
    ax.plot(dth, 1000 * abs(e_th), "k", lw=0.9, label="bound wave, theory")
    kf0 = wavenumber(2 * np.pi * (F1 - F2), CH)
    lim = np.degrees(np.arcsin(kf0 / (2 * k1)) + np.arcsin(kf0 / (2 * k2)))
    ax.axvline(lim, color="k", ls=":", lw=0.8)
    ax.text(lim + 1.5, 2.45, "free long wave\nevanescent", fontsize=6.5, va="top")
    print(f"free long wave evanescent beyond {lim:.1f} deg (waves on opposite sides), "
          f"{np.degrees(np.arcsin(kf0 / k1)):.1f} deg (wave 2 along x)")
    col = {"second": "#1f5fa8", "linear": "#c0392b"}
    done = set()
    for name in CROSS:
        W, s1, s2 = cross_sines(name)
        ang = np.degrees(np.arcsin(s1) - np.arcsin(s2))
        e2, kv = bound(CA, F1, s1, CA, F2, s2, CH)
        esd = bound_sharma_dean(CA, F1, s1, CA, F2, s2, CH)
        dom = 2 * np.pi * (F1 - F2)
        kf = wavenumber(dom, CH)
        free = kf * kf - kv[1] ** 2
        print(f"{name}: directions {np.degrees(np.arcsin(s1)):.1f} and {np.degrees(np.arcsin(s2)):.1f} deg "
              f"(angle {ang:.1f}), bound wave {1000 * e2:.3f} mm (Sharma & Dean {1000 * esd:.3f}), "
              f"wave number ({kv[0]:.3f}, {kv[1]:.3f}) 1/m, free wave of this transverse wave number: "
              + (f"kx {np.sqrt(free):.3f} 1/m, beat length {2 * np.pi / abs(kv[0] - np.sqrt(free)):.1f} m"
                 if free > 0 else "evanescent"))
        for kind in ("second", "linear"):
            case = os.path.join(root, f"{name}_{kind}")
            if not os.path.isdir(os.path.join(case, "postProcessing")):
                continue
            x, (a1, a2, al) = cross_analysis(case, name)
            m = (x >= 5) & (x <= CL - 5)
            if not np.isfinite(al[m]).all():
                continue
            loc = abs(e2) * abs(a1[m]).mean() * abs(a2[m]).mean() / CA ** 2
            print(f"   {kind}: with the two amplitudes of the model the bound wave is {1000 * loc:.3f} mm; "
                  f"the model has {100 * (abs(al[m]).mean() / loc - 1):+.1f}% of it")
            ph = np.degrees(np.angle(al * np.exp(-1j * kv[0] * x) / e2))
            print(f"   {kind}: |eta| at f1 - f2 over 5-{CL - 5:g} m: mean {1000 * abs(al[m]).mean():.2f} mm "
                  f"({100 * (abs(al[m]).mean() / abs(e2) - 1):+.0f}%), min {1000 * abs(al[m]).min():.2f}, "
                  f"max {1000 * abs(al[m]).max():.2f}; rms from theory "
                  f"{1000 * np.sqrt(np.mean((abs(al[m]) - abs(e2)) ** 2)):.2f} mm; phase at x = 5, 20, 35 m "
                  + " ".join(f"{ph[int(np.argmin(abs(x - v)))]:.0f}" for v in (5, 20, 35))
                  + f" deg; primary amplitudes {1000 * abs(a1[m]).mean():.2f} and {1000 * abs(a2[m]).mean():.2f} mm")
            ax.plot([ang], [1000 * abs(al[m]).mean()], "o" if kind == "second" else "s", color=col[kind],
                    mfc="none" if kind == "linear" else col[kind], ms=5,
                    label=None if kind in done else
                    ("second-order generation" if kind == "second" else "linear generation"))
            ax.plot([ang, ang], [1000 * abs(al[m]).min(), 1000 * abs(al[m]).max()], color=col[kind], lw=0.8)
            done.add(kind)
            if name in panel:
                panel[name].plot(x, 1000 * abs(al), color=col[kind], lw=1.2, ls="-" if kind == "second" else "--",
                                 label=f"{'second-order' if kind == 'second' else 'linear'} generation")
        if name in panel:
            xx = np.linspace(0, CL, 200)
            panel[name].plot(xx, 1000 * abs(e2) * np.ones_like(xx), "k", lw=0.8, label="bound wave, theory")
            if free > 0:
                panel[name].plot(xx, 1000 * abs(e2) * abs(1 - np.exp(1j * (np.sqrt(free) - kv[0]) * xx)), "k:",
                                 lw=0.8, label="bound and free wave")
            panel[name].set_title(rf"crossing at {ang:.0f}$^\circ$", fontsize=8)
            panel[name].set_xlabel(r"$x$ [m]")
            panel[name].set_xlim(0, CL); panel[name].set_ylim(0, None)
    axs[0].set_ylabel(r"amplitude at $f_1-f_2$ [mm]")
    ax.set_xlabel(r"crossing angle [deg]")
    ax.set_xlim(-2, 70); ax.set_ylim(0, None)
    for a in axs:
        a.grid(alpha=0.3); a.legend(frameon=False, fontsize=6.5)
    fig.tight_layout()
    save(fig, out)


# --------------------------------------------------------------- shoal ----

def shoal_depth(x, y, W):
    """Vincent & Briggs (1989): elliptical shoal, 6.10 m by 7.92 m, top
    0.1524 m under water, on a flat bottom 0.4572 m deep."""
    xr, yr = np.asarray(x) - SH_XC, np.asarray(y) - 0.5 * W
    h = np.full(np.shape(xr), DEPTH)
    m = (xr / 3.05) ** 2 + (yr / 3.96) ** 2 <= 1
    h[m] = 0.9144 - 0.762 * np.sqrt(1 - (xr[m] / 3.81) ** 2 - (yr[m] / 4.95) ** 2)
    return h


# width, dx, dy; the spectra on a coarser grid between periodic sides
SHOAL = {"regular": dict(W=20.0, dx=0.075, dy=0.1),
         "narrow": dict(W=16.0, dx=0.1, dy=0.16, s=65.0, maxAngle=30.0),
         "broad": dict(W=16.0, dx=0.1, dy=0.16, s=6.0, maxAngle=60.0),
         # the spectral cases of the experiment: TMA spectrum, wrapped-normal
         # spreading (Vincent & Briggs 1989; Panchang et al. 1990)
         "N1": dict(W=20.0, dx=0.1, dy=0.16, Hs=0.0775, sigma=10.0, maxAngle=35.0, nd=11, nf=8),
         "B1": dict(W=20.0, dx=0.1, dy=0.16, Hs=0.0775, sigma=30.0, maxAngle=85.0, nd=15, nf=6)}
SH_T0, SH_CYCLE = 30.0, 100.0       # spectra: 77 peak periods
SH_SEC3 = 9.15                      # section 3, 3.05 m behind the centre
SH_INC = 1.5                        # line of the incident waves
VB_DATA = "vb_spectral_transects.txt"   # in DATA, read from Nwogu & Demirbilek (2001)


def tma(f, Tp, gamma, h):
    """TMA spectrum: JONSWAP times Kitaigorodskii's depth factor."""
    wh = 2 * np.pi * f * np.sqrt(h / G)
    phi = np.where(wh <= 1, 0.5 * wh ** 2, np.where(wh <= 2, 1 - 0.5 * (2 - wh) ** 2, 1.0))
    return jonswap(f, Tp, gamma) * phi


def wrapped_normal(theta, sigma):
    """Directional distribution of Vincent & Briggs (1989), 20 terms."""
    j = np.arange(1, 21)[:, None]
    return 1 / (2 * np.pi) + (1 / np.pi) * (np.exp(-0.5 * (j * sigma) ** 2) * np.cos(j * theta)).sum(0)


def shoal_vb_components(p, seed=1):
    """Explicit components (amplitude, period, direction [deg], phase): one
    frequency per component, all multiples of 1/SH_CYCLE, as `summation
    single` of the wave model; TMA x wrapped normal, scaled to Hm0 = Hs."""
    nd, nf = p["nd"], p["nf"]
    df = nd / SH_CYCLE
    f0 = (round(0.55 / SH_T * SH_CYCLE) - 0.5) / SH_CYCLE
    dth = 2 * p["maxAngle"] / nd
    ang = -p["maxAngle"] + (np.arange(nd) + 0.5) * dth
    D = wrapped_normal(np.radians(ang), np.radians(p["sigma"]))
    D /= D.sum()
    rng = np.random.default_rng(seed)
    comps = []
    for i in range(nf):
        for j in range(nd):
            f = f0 + (i + (j + 0.5) / nd) * df
            comps.append([tma(f, SH_T, GAMMA, DEPTH) * df * D[j], 1 / f, ang[j], 2 * np.pi * rng.random()])
    comps = np.array(comps)
    m0 = comps[:, 0].sum()
    comps[:, 0] = np.sqrt(2 * comps[:, 0] * (0.25 * p["Hs"]) ** 2 / m0)
    return comps


BLENDED = "Gauss localBlended filteredLinear2V 0.2 0 limitedLinearV 1"


def shoal_build(case, name, nz=2, dt=0.02, nproc=1, conv=None):
    p = SHOAL[name]
    W, dx, dy = p["W"], p["dx"], p["dy"]
    if name == "regular":
        wave = f"""theory      linear;
        waveHeight  {SH_H:g};
        wavePeriod  {SH_T:g};
        depth       {DEPTH:g};
        direction   (1 0 0);
        rampTime    {2 * SH_T:g};"""
        end = 16.9 + 28 * SH_T
    elif "sigma" in p:
        comps = "\n".join(f"            ({a:.6e} {T:.10g} {th:.6g} {ph:.6f})" for a, T, th, ph in shoal_vb_components(p))
        wave = f"""theory      irregular;
        depth       {DEPTH:g};
        direction   (1 0 0);
        rampTime    5;
        periodicWidth {W:g};
        components
        (
{comps}
        );"""
        end = SH_T0 + SH_CYCLE
    else:
        nd, nf = 11, 8
        df = nd / SH_CYCLE
        f0 = (round(0.55 / SH_T * SH_CYCLE) - 0.5) / SH_CYCLE
        wave = f"""theory      irregular;
        depth       {DEPTH:g};
        direction   (1 0 0);
        rampTime    5;
        Hs          {SH_H:g};
        Tp          {SH_T:g};
        gamma       {GAMMA:g};
        nFrequencies {nf};
        fMin        {f0:.10g};
        fMax        {f0 + nf * df:.10g};
        nDirections {nd};
        spreading   {p['s']:g};
        maxAngle    {p['maxAngle']:g};
        periodicWidth {W:g};"""
        end = SH_T0 + SH_CYCLE
    ny = int(round(W / dy))
    g = [(f"L0_{j}", SH_SEC, (j + 0.5) * dy) for j in range(ny)]
    extra = ""
    if "sigma" in p:
        # sections 3 and the incident waves; breaking with the default set
        # for two layers (some of the largest waves break on the shoal)
        g += [(f"L1_{j}", SH_SEC3, (j + 0.5) * dy) for j in range(ny)]
        g += [(f"L2_{j}", SH_INC, (j + 0.5) * dy) for j in range(ny)]
        extra = "\nbreaking\n{\n    model       hybrid;\n    alpha       0.5;\n}\n"
    xc = np.arange(1.0, SH_L + 0.01, 0.25)
    g += [(f"C_{i}", x, 0.5 * W + 0.5 * dy) for i, x in enumerate(xc)]
    L = round((SH_L + SH_SP) / dx) * dx
    box(case, L, W, DEPTH, dx, dy, nz, wave, g, dt, end, SH_SP, extra=extra,
        depth=lambda x, y: shoal_depth(x, y, W), cyclic=name != "regular", nproc=nproc)
    if conv:
        f = os.path.join(case, "system", "fvSchemes")
        txt = re.sub(r"(div\(phi,U\)\s+)[^;]*;", lambda m: m.group(1) + conv + ";", open(f).read())
        open(f, "w").write(txt)


def shoal_section(case, name):
    """y - W/2 and H/H0 along section 4 (H = sqrt(8) std for the regular
    wave, Hm0/Hm0 of the wavemaker for the spectra)."""
    t, lines = read_lines(case)
    x, y, e = lines[0]
    if name == "regular":
        s = (t > 16.9 + 1e-9) & (t <= 16.9 + 28 * SH_T + 1e-9)
    else:
        s = (t > SH_T0 + 1e-9) & (t <= SH_T0 + SH_CYCLE + 1e-9)
    return y - 0.5 * SHOAL[name]["W"], np.sqrt(8.0) * e[s].std(axis=0) / SH_H * (1.0 if name == "regular" else np.sqrt(2.0))


def shoal_plot(out, root):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    obs = np.loadtxt(os.path.join(DATA, "postprocessing_03_nonbreaking_Vin_Nonbr.txt"))
    yo = obs[:, 0] - 12.5
    fig, ax = plt.subplots(figsize=(6.0, 3.4))
    ax.plot(yo, obs[:, 1], "ko", ms=5, mfc="none", label="measured, regular wave (Vincent \\& Briggs 1989)")
    for name, col, ls, lab in (("regular", "k", "-", "NHFOAM, regular wave"),
                               ("narrow", "#1f5fa8", "-", "NHFOAM, narrow spread"),
                               ("broad", "#c0392b", "--", "NHFOAM, broad spread")):
        case = os.path.join(root, "shoal_" + name)
        if not os.path.isdir(os.path.join(case, "postProcessing")):
            continue
        y, h = shoal_section(case, name)
        ax.plot(y, h, color=col, ls=ls, lw=1.2, label=lab)
        c = abs(y) <= 3.2
        print(f"{name}: H/H0 along section 4: largest {h.max():.2f} at y = {y[np.argmax(h)]:+.2f} m, "
              f"smallest within 3.2 m {h[c].min():.2f}, mean over the width {h.mean():.3f}")
        if name == "regular":
            hm = np.interp(yo, y, h)
            hs = 0.5 * (np.interp(yo, y, h) + np.interp(-yo, y, h))
            print("   at the measured points: " + " ".join(f"{v:.2f}" for v in hm))
            print("   measured:               " + " ".join(f"{v:.2f}" for v in obs[:, 1]))
            print(f"   rms difference {np.sqrt(np.mean((hm - obs[:, 1]) ** 2)):.3f}, mean {np.mean(hm - obs[:, 1]):+.3f} "
                  f"(of H0); correlation {np.corrcoef(hm, obs[:, 1])[0, 1]:.3f}; asymmetry of the model "
                  f"{abs(h - h[::-1]).max():.3f}")
    ax.set_xlabel(r"$y - y_c$ [m]"); ax.set_ylabel(r"$H/H_0$")
    ax.set_xlim(-4.5, 4.5); ax.set_ylim(0, 2.6); ax.grid(alpha=0.3)
    ax.legend(frameon=False, fontsize=7.5)
    fig.tight_layout()
    save(fig, out)


def shoal_vb_plot(out, root):
    """Spectral cases N1 and B1 against the measured Hs/Hs0 along sections
    3 and 4."""
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    obs = [l.split() for l in open(os.path.join(DATA, VB_DATA)) if not l.startswith("#")]
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.2), sharex=True)
    for ic, name in enumerate(("N1", "B1")):
      for pre, col, ls, lab in (("shoal_", "#c0392b", "--", "NHFOAM, TVD convection"),
                                ("shoalb_", "#1f5fa8", "-", "NHFOAM, blended convection"),
                                ("shoalc_", "#2e8b57", "-.", "blended, nhCrankNicolson")):
        case = os.path.join(root, pre + name)
        if not os.path.isdir(os.path.join(case, "postProcessing")):
            continue
        print(f"{pre}{name}")
        p = SHOAL[name]
        t, lines = read_lines(case)
        s = (t > SH_T0 + 1e-9) & (t <= SH_T0 + SH_CYCLE + 1e-9)
        hm0 = {i: 4 * lines[i][2][s].std(axis=0) for i in lines}
        inc = hm0[2].mean()
        nb = 0
        log = os.path.join(case, "log.NHFOAM")
        if os.path.exists(log):
            fh = open(log)
        else:
            import gzip
            fh = gzip.open(log + ".gz", "rt")
        with fh:
            for l in fh:
                if l.startswith("Breaking columns:"):
                    nb = max(nb, int(l.split()[2].rstrip(",")))
        print(f"{name}: incident Hm0 at x = {SH_INC} m {100 * inc:.2f} cm (target {100 * p['Hs']:.2f} cm, "
              f"{100 * (inc / p['Hs'] - 1):+.1f}%); largest number of breaking columns {nb}")
        for ir, (li, sec) in enumerate(((1, 3), (0, 4))):
            ax = axs[ir, ic]
            y = lines[li][1] - 0.5 * p["W"]
            h = hm0[li] / p["Hs"]
            o = np.array([[float(r[2]), float(r[3])] for r in obs if r[0] == name and int(r[1]) == sec])
            hm = np.interp(o[:, 0], y, h)
            print(f"   section {sec}: measured {' '.join(f'{v:.2f}' for v in o[:, 1])}")
            print(f"              model    {' '.join(f'{v:.2f}' for v in hm)}  (rms {np.sqrt(np.mean((hm - o[:, 1]) ** 2)):.3f},"
                  f" mean {np.mean(hm - o[:, 1]):+.3f}; largest measured {o[:, 1].max():.2f}, model {hm.max():.2f}; "
                  f"over the model's incident height: mean {np.mean(hm * p['Hs'] / inc - o[:, 1]):+.3f}; "
                  f"correlation {np.corrcoef(hm, o[:, 1])[0, 1]:.2f}; mean over the section scaled out: rms "
                  f"{np.sqrt(np.mean((hm * o[:, 1].mean() / hm.mean() - o[:, 1]) ** 2)):.3f})")
            if pre == "shoal_":
                ax.plot(o[:, 0], o[:, 1], "ko", ms=5, mfc="none", label="measured (Vincent \\& Briggs 1989)")
            ax.plot(y, h, ls, color=col, lw=1.2, label=lab)
            ax.set_xlim(-4.5, 4.5); ax.set_ylim(0.4, 1.8); ax.grid(alpha=0.3)
            ax.set_title(f"{name} ($\\sigma_m = {p['sigma']:g}^\\circ$), section {sec}", fontsize=10)
            if ic == 0:
                ax.set_ylabel(r"$H_{m0}/H_{m0,0}$")
            if ir == 1:
                ax.set_xlabel(r"$y - y_c$ [m]")
    axs[0, 0].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    save(fig, out)


if __name__ == "__main__":
    if sys.argv[1] == "build":
        root = sys.argv[2]
        which = sys.argv[3:] or ["spread", "cross", "shoal"]
        os.makedirs(root, exist_ok=True)
        os.chdir(root)
        if "spread" in which:
            for n in SPREAD:
                spread_build(n, n)
        if "cross" in which:
            for n in CROSS:
                cross_build(f"{n}_second", n, True)
                if n in CROSS_LINEAR:
                    cross_build(f"{n}_linear", n, False)
        if "shoal" in which:
            for n in SHOAL:
                shoal_build("shoal_" + n, n)
        if "shoalvb" in which:
            for n in ("N1", "B1"):
                shoal_build("shoal_" + n, n)
                shoal_build("shoalb_" + n, n, conv=BLENDED)
                # README 6.40: the blended scheme with nhCrankNicolson 1 1
                shoal_build("shoalc_" + n, n, conv=BLENDED)
                f = os.path.join("shoalc_" + n, "system", "fvSchemes")
                txt = open(f).read().replace("backward 1", "nhCrankNicolson 1 1")
                open(f, "w").write(txt)
    else:
        {"spread": spread_plot, "cross": cross_plot, "shoal": shoal_plot,
         "shoalvb": shoal_vb_plot}[sys.argv[4]](sys.argv[2], sys.argv[3])
