#!/usr/bin/env python3
"""Waves of a thin body that slides over a flat bed, against linear
potential theory (README 6.29).

A body with the shape of Enet & Grilli's (2007) slide in a vertical plane,
thickness 5 mm, moves over a flat bed in 0.3 m of water with the law of
motion of their d = 61 mm test, s = s0 ln cosh(t/t0).  The waves behind it
are the lee waves that follow a body with c(k) = U: the trailing waves of
the landslide benchmark.  For a bed motion zeta(x, t) the linear solution
between two walls is, for every cosine mode,

    eta_n'' + omega_n^2 eta_n = zeta_n'' / cosh(k_n h),

which is integrated here exactly for a forcing that is linear over a step.

usage: slide_theory.py build <dir>
       slide_theory.py plot <out.png> <dir> [<NHWAVE dir>]
    NHWAVE dir: runs of NHWAVE on the same test (RIGID_3D slide with
    SlideW = 1000, SlopeAngle = 0, SlideT = 0.005, SlideX0 = 3, flat depth
    0.3 m, four rows of cells) in K3, K5 (dx = 2.5 cm, 3 and 5 layers) and
    K3f (dx = 1.25 cm); their probes are read from results/probe_000<n>
"""
import os
import sys
import math
import numpy as np
import make_case as mc

G = 9.81
P = dict(h=0.3, L=14.0, x0=3.0, T=0.005, b=0.395, eps=0.717, ut=1.70, a0=1.12, endTime=4.0)
GAUGES = (4.0, 5.0, 6.0, 7.0)
RUNS = {"L3": dict(nz=3, dx=0.025), "L5": dict(nz=5, dx=0.025), "L10": dict(nz=10, dx=0.025),
        "L5f": dict(nz=5, dx=0.0125)}


def bed(x, t, p=P):
    """Height of the body above the flat bed."""
    s = p["ut"] ** 2 / p["a0"] * math.log(math.cosh(t * p["a0"] / p["ut"])) if t > 0 else 0.0
    kb = 2 * math.acosh(1 / p["eps"]) / p["b"]
    return p["T"] * np.maximum(1 / np.cosh(kb * (x - p["x0"] - s)) - p["eps"], 0) / (1 - p["eps"])


def theory(xg, tg, p=P, n=4096, dt=5e-4, bedf=None):
    """Surface at the positions xg and the times tg; bedf(x, t): another
    bed motion than the body of p (README 6.51)."""
    if bedf is not None:
        bed = lambda x, t, p: bedf(x, t)
    else:
        bed = globals()["bed"]
    L, h = p["L"], p["h"]
    x = (np.arange(n) + 0.5) * L / n
    m = np.arange(n // 4)                               # modes: the body is 16 cells per shortest wave
    k = m * np.pi / L
    om = np.sqrt(G * k * np.tanh(k * h))
    C = np.cos(np.outer(k, x)) * (2.0 / n)              # cosine transform
    C[0] *= 0.5
    z0 = C @ bed(x, 0.0, p)
    f = lambda t: -(om ** 2) * (C @ bed(x, t, p) - z0) / np.cosh(k * h)
    y = np.zeros(len(m))
    v = np.zeros(len(m))
    c, s = np.cos(om * dt), np.sin(om * dt)
    w = np.where(om > 0, om, 1.0)
    out = []
    fa = f(0.0)
    t = 0.0
    B = np.cos(np.outer(xg, k))
    it = 0
    nsteps = int(round(tg[-1] / dt))
    rec_t = []
    for i in range(nsteps + 1):
        if i % 10 == 0:
            zn = C @ bed(x, t, p) - z0
            out.append(B @ (y + zn / np.cosh(k * h)))
            rec_t.append(t)
        fb = f(t + dt)
        # y'' + om^2 y = fa + (fb - fa) tau/dt, exact over the step
        a, bsl = fa / w ** 2, (fb - fa) / dt / w ** 2
        yh, vh = y - a, v - bsl
        y1 = yh * c + vh / w * s + a + bsl * dt
        v1 = -yh * w * s + vh * c + bsl
        # the mean mode (om = 0)
        y1[0] = 0.0
        v1[0] = 0.0
        y, v, fa = y1, v1, fb
        t += dt
    out = np.array(out)
    rec_t = np.array(rec_t)
    return np.array([np.interp(tg, rec_t, out[:, j]) for j in range(len(xg))]).T


def build(case, nz, dx, p=P, dt=0.005):
    L, h = p["L"], p["h"]
    Nx = int(round(L / dx))
    gtxt = "\n".join(f"    g{i}    ({x:g} 0 0);" for i, x in enumerate(GAUGES))
    mc.constant_files(case, nh_extra=f"""
gauges
{{
{gtxt}
}}

bottomMotion
{{
    type        slide;
    centre      ({p['x0']:g} 0 0);
    direction   (1 0 0);
    slopeAngle  0;
    thickness   {p['T']:g};
    length      {p['b']:g};
    width       0;
    epsilon     {p['eps']:g};
    terminalVelocity     {p['ut']:g};
    initialAcceleration  {p['a0']:g};
}}
""")
    n = int(round(p["endTime"] / dt))
    mc.system_files(case, endTime=p["endTime"], deltaT=dt, writeInterval=n, nCorr=3, pTol=1e-10, libs=True)
    mc.blockmesh_flat(case, L, h, dx, Nx, nz)
    mc.common_fields(case)
    f = os.path.join(case, "0/U")
    txt = open(f).read()
    old = "    bottom\n    {\n        type            slip;\n    }"
    assert old in txt
    open(f, "w").write(txt.replace(old, "    bottom\n    {\n        type            nhMovingSlipVelocity;\n"
                                        "        value           uniform (0 0 0);\n    }"))
    mc.allrun(case, """
    runApplication blockMesh
    runApplication NHFOAM
    """)


def read(case):
    f = os.path.join(case, "postProcessing", "gauges", "0", "eta.dat")
    d = np.loadtxt(f, comments="#")
    return d[:, 0], d[:, 1:]


def score(name, tg, th, series):
    msg = []
    for j in range(len(GAUGES)):
        ej = series(j)
        i0 = int(np.argmax(th[:, j]))
        tail = slice(i0 + int(0.15 / 0.005), None)             # after the largest crest of the theory
        msg.append(f"x = {GAUGES[j]:g} m: rms {np.sqrt(np.mean((ej - th[:, j]) ** 2)) / np.ptp(th[:, j]):.3f} of the range; "
                   f"largest crest {1000 * ej.max():.3f} mm (theory {1000 * th[:, j].max():.3f}); rms of the tail "
                   f"{1000 * ej[tail].std():.3f} mm (theory {1000 * th[tail, j].std():.3f}, ratio "
                   f"{ej[tail].std() / th[tail, j].std():.3f})")
    print(name + ":\n   " + "\n   ".join(msg))


def plot(out, root, nw=None, p=P):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    tg = np.arange(0, p["endTime"] + 1e-9, 0.005)
    th = theory(np.array(GAUGES), tg)
    fig, axs = plt.subplots(len(GAUGES), 1, figsize=(6.4, 6.4), sharex=True)
    cols = {"L3": "#2e8b57", "L5": "#1f5fa8", "L10": "#c0392b", "L5f": "#7f8c8d"}
    for j, ax in enumerate(axs):
        ax.plot(tg, 1000 * th[:, j], "k", lw=0.9, label="linear potential theory")
    for name, r in RUNS.items():
        case = os.path.join(root, name)
        if not os.path.isfile(os.path.join(case, "postProcessing", "gauges", "0", "eta.dat")):
            continue
        t, e = read(case)
        if name != "L5f":
            for j, ax in enumerate(axs):
                ax.plot(tg, 1000 * np.interp(tg, t, e[:, j]), color=cols[name], lw=0.9, ls="--",
                        label=f"NHFOAM, {r['nz']} layers")
        score(f"NHFOAM {name} ({r['nz']} layers, dx = {r['dx']:g} m)", tg, th, lambda j: np.interp(tg, t, e[:, j]))
    if nw:
        for name, lab in (("K3", "3 layers, dx = 0.025 m"), ("K5", "5 layers, dx = 0.025 m"),
                          ("K3f", "3 layers, dx = 0.0125 m")):
            f = os.path.join(nw, name, "results", "probe_0001")
            if not os.path.isfile(f):
                continue
            pr = [np.loadtxt(os.path.join(nw, name, "results", f"probe_{j + 1:04d}")) for j in range(len(GAUGES))]
            if name == "K3":
                for j, ax in enumerate(axs):
                    ax.plot(pr[j][:, 0], 1000 * pr[j][:, 1], color="#e67e22", lw=0.9, ls=":", label="NHWAVE, 3 layers")
            score(f"NHWAVE {name} ({lab})", tg, th, lambda j: np.interp(tg, pr[j][:, 0], pr[j][:, 1]))
    for j, ax in enumerate(axs):
        ax.set_ylabel(r"$\eta$ [mm]")
        ax.set_title(f"$x = {GAUGES[j]:g}$ m", fontsize=8, loc="left", pad=2)
        ax.grid(alpha=0.3)
    axs[0].legend(frameon=False, fontsize=7, ncol=2)
    axs[-1].set_xlabel(r"$t$ [s]")
    fig.tight_layout()
    save(fig, out)


if __name__ == "__main__":
    if sys.argv[1] == "build":
        os.makedirs(sys.argv[2], exist_ok=True)
        os.chdir(sys.argv[2])
        for name, r in RUNS.items():
            build(name, r["nz"], r["dx"], dt=0.005 if r["dx"] > 0.02 else 0.0025)
    else:
        plot(sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else None)
