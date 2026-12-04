#!/usr/bin/env python3
"""Two stratifying scalars, salinity and temperature (README 5.16, 6.28).

    diffuse   a tank at rest, warm fresh water over cold salt water, with
              the diffusivities 1e-5 (T) and 1e-6 m2/s (S) and a quadratic
              term in the density: both profiles against the exact
              solution of the diffusion equation, and the written density
              against the two scalars
    cancel    lock exchange in which the salinity and the temperature of
              the two halves cancel in the density: nothing may move
    single    lock exchange with salinity alone (the test of 5.13)
    split     the same density difference, half from salinity and half
              from temperature: the same flow as single, the front against
              Benjamin (1968), and T against the mixing line with S
    channel   Zhou et al. (2017) in a vertical plane (6.21) with the river
              10 K warmer than the sea: front, shear layer, billows, and T
              against the mixing line with S

usage: two_scalars.py build <dir> [names]
       two_scalars.py check <dir> [<out.png>]
       two_scalars.py channel <out.png> <case> <time> [<salinity-only case>]
"""
import os
import sys
import math
import numpy as np
import make_case as mc
import stratified as st

G = 9.81
DIFF = dict(L=0.1, H=0.2, Nx=4, Nz=80, dS=10.0, dT=10.0, betaS=7.6e-4, betaT=-2.0e-4, beta2T=-5.0e-6,
            kS=1.0e-6, kT=1.0e-5, width=0.0075, dt=0.05, endTime=40.0)
LOCK = dict(L=1.5, H=0.3, Nx=150, Nz=30, betaS=0.01, betaT=-0.002, dt=0.01, endTime=8.0)
# the river: fresh and 20 degrees, the sea: 26 psu and 10 degrees
CHANNEL = dict(st.CHANNEL, betaT=-2.0e-4, Tsea=10.0, Triver=20.0, kS=1.4e-9, kT=1.4e-7)

SOLVER = """
    "(S|T|SFinal|TFinal)"
    {
        solver          PBiCGStab;
        preconditioner  DILU;
        tolerance       1e-12;
        relTol          0;
    }
"""


def strat(scalars):
    """scalars: {name: dict(beta, reference, kappa, [beta2], [Prt])}"""
    body = ""
    for n, d in scalars.items():
        body += f"        {n}\n        {{\n" + "".join(f"            {k:10s}  {v:g};\n" for k, v in d.items()) + "        }\n"
    return f"\nstratification\n{{\n    scalars\n    {{\n{body}    }}\n}}\n"


def write(case, name, values, patches, empty=True):
    body = "\n".join(f"{v:.10g}" for v in values)
    bf = "".join(f"    {n}\n    {{\n{t}\n    }}\n" for n, t in patches.items())
    if empty:
        bf += "    frontAndBack\n    {\n        type            empty;\n    }\n"
    mc.write(case, f"0/{name}", "volScalarField", f"""
dimensions      [0 0 0 0 0 0 0];

internalField   nonuniform List<scalar>
{len(values)}
(
{body}
)
;

boundaryField
{{
{bf}}}
""")


def schemes(case):
    st.schemes(case, "\n    div(phi,T)      Gauss limitedLinear 1;")


WALLS = dict(surface=st.ZG, bottom=st.ZG, left=st.ZG, right=st.ZG)


# ------------------------------------------------------------- diffuse ----

def erf_profile(z, zi, width):
    return 0.5 * (1 + np.vectorize(math.erf)((z - zi) / width))


def diffuse(case, p=DIFF):
    L, H, Nx, Nz = p["L"], p["H"], p["Nx"], p["Nz"]
    mc.constant_files(case, nh_extra=strat(dict(
        S=dict(beta=p["betaS"], reference=0, kappa=p["kS"]),
        T=dict(beta=p["betaT"], beta2=p["beta2T"], reference=10, kappa=p["kT"]))))
    mc.system_files(case, endTime=p["endTime"], deltaT=p["dt"], writeInterval=int(round(p["endTime"] / p["dt"])),
                    conv="Gauss limitedLinearV 1", extraSolver=SOLVER)
    schemes(case)
    mc.blockmesh_flat(case, L, H, L / Nx, Nx, Nz)
    mc.common_fields(case)
    z = -H + (np.arange(Nz) + 0.5) * H / Nz
    up = erf_profile(z, -H / 2, p["width"])                       # 0 below, 1 above
    write(case, "S", np.repeat(p["dS"] * (1 - up), Nx), WALLS)
    write(case, "T", np.repeat(10 + p["dT"] * up, Nx), WALLS)
    mc.allrun(case, """
    runApplication blockMesh
    runApplication NHFOAM
    """)


def diffuse_exact(f0, kappa, t, H):
    """The cell means f0 after the time t with no flux through the bed and
    the surface: its cosine series, every mode with its own decay."""
    n = len(f0)
    z = (np.arange(n) + 0.5) * H / n
    out = np.full(n, f0.mean())
    for m in range(1, n):
        c = 2 * np.mean(f0 * np.cos(m * np.pi * z / H))
        out += c * np.cos(m * np.pi * z / H) * math.exp(-kappa * (m * np.pi / H) ** 2 * t)
    return out


def diffuse_check(case, p=DIFF, ax=None):
    Nx, Nz, H = p["Nx"], p["Nz"], p["H"]
    t = f"{p['endTime']:g}"
    z = -H + (np.arange(Nz) + 0.5) * H / Nz
    up = erf_profile(z, -H / 2, p["width"])
    res = {}
    for name, f0, k, d in (("S", p["dS"] * (1 - up), p["kS"], p["dS"]), ("T", 10 + p["dT"] * up, p["kT"], p["dT"])):
        f = st.read_field(case, t, name, Nx * Nz).reshape(Nz, Nx)
        ex = diffuse_exact(f0, k, p["endTime"], H)
        res[name] = (f.mean(axis=1), ex, f0)
        thick = lambda g: abs(np.ptp(g)) / abs(np.gradient(g, z)).max()
        print(f"diffuse, {name}: rms difference from the exact profile {np.sqrt(np.mean((f.mean(axis=1) - ex) ** 2)) / d:.2e}, "
              f"largest {abs(f.mean(axis=1) - ex).max() / d:.2e} (of the difference between the layers); thickness of the "
              f"interface {1000 * thick(f0):.1f} mm at the start, {1000 * thick(f.mean(axis=1)):.1f} mm at {t} s "
              f"(exact {1000 * thick(ex):.1f} mm); largest difference between the columns {np.ptp(f, axis=1).max():.1e}")
    S = st.read_field(case, t, "S", Nx * Nz)
    T = st.read_field(case, t, "T", Nx * Nz)
    r = st.read_field(case, t, "rhoPrime", Nx * Nz)
    rr = p["betaS"] * S + p["betaT"] * (T - 10) + p["beta2T"] * (T - 10) ** 2
    U = st.read_field(case, t, "U", Nx * Nz)
    print(f"diffuse: written density against beta_S S + beta_T (T - 10) + beta2 (T - 10)^2: largest difference "
          f"{abs(r - rr).max():.1e} of {np.ptp(rr):.2e}; largest velocity {abs(U).max():.1e} m/s")
    if ax is not None:
        for name, c in (("S", "#1f5fa8"), ("T", "#c0392b")):
            f, ex, f0 = res[name]
            lo, hi = min(f0[0], f0[-1]), max(f0[0], f0[-1])
            n = lambda g: (g - lo) / (hi - lo)
            ax.plot(n(f0), z, color=c, lw=0.6, ls=":")
            ax.plot(n(ex), z, color=c, lw=0.9, label=f"${name}$, exact")
            ax.plot(n(f)[::2], z[::2], "o", color=c, ms=2.5, mfc="none", label=f"${name}$, NHFOAM")
        ax.set_xlabel("scalar between its two values"); ax.set_ylabel(r"$z$ [m]")
        ax.legend(frameon=False, fontsize=6.5)


# ---------------------------------------------------------------- lock ----

def lock(case, kind, p=LOCK):
    """kind: cancel | single | split"""
    L, H, Nx, Nz = p["L"], p["H"], p["Nx"], p["Nz"]
    # left half: salinity and temperature above those of the right half
    dS, dT = dict(cancel=(1.0, -p["betaS"] / p["betaT"]), single=(1.0, 0.0),
                  split=(0.5, 0.5 * p["betaS"] / p["betaT"]))[kind]
    sc = dict(S=dict(beta=p["betaS"], reference=0, kappa=1e-9))
    if kind != "single":
        sc["T"] = dict(beta=p["betaT"], reference=10, kappa=1e-9)
    mc.constant_files(case, nh_extra=strat(sc))
    mc.system_files(case, endTime=p["endTime"], deltaT=p["dt"], writeInterval=int(round(0.5 / p["dt"])),
                    conv="Gauss limitedLinearV 1", extraSolver=SOLVER)
    schemes(case)
    mc.blockmesh_flat(case, L, H, L / Nx, Nx, Nz)
    mc.common_fields(case)
    x = (np.arange(Nx) + 0.5) * L / Nx
    left = np.tile(np.where(x < L / 2, 1.0, 0.0), Nz)
    write(case, "S", dS * left, WALLS)
    if kind != "single":
        write(case, "T", 10 + dT * left, WALLS)
    mc.allrun(case, """
    runApplication blockMesh
    runApplication NHFOAM
    """)
    return dS, dT


def lock_fronts(case, p=LOCK):
    """Times and the positions of the heavy front along the bed and of the
    light front along the surface, from the written density."""
    Nx, Nz, L = p["Nx"], p["Nz"], p["L"]
    t, R = st.series(case, Nx * Nz, "rhoPrime")
    x = (np.arange(Nx) + 0.5) * L / Nx
    half = 0.5 * p["betaS"]
    xb = np.array([x[np.where(r.reshape(Nz, Nx)[:2].mean(axis=0) > half)[0].max()] for r in R])
    xt = np.array([x[np.where(r.reshape(Nz, Nx)[-2:].mean(axis=0) < half)[0].min()] for r in R])
    return t, xb, xt, R


def lock_check(root, p=LOCK, ax=None):
    Nx, Nz = p["Nx"], p["Nz"]
    c = os.path.join(root, "cancel")
    if os.path.isdir(os.path.join(c, f"{p['endTime']:g}")):
        t, U = st.series(c, Nx * Nz, "U")
        _, R = st.series(c, Nx * Nz, "rhoPrime")
        _, S = st.series(c, Nx * Nz, "S")
        print(f"cancel: largest velocity at any written time {max(abs(u).max() for u in U):.1e} m/s (sqrt(g' H) of the "
              f"salinity alone: {math.sqrt(G * p['betaS'] * p['H']):.3f} m/s); largest density difference "
              f"{max(abs(r).max() for r in R):.1e} of {p['betaS']:g}; largest change of the salinity "
              f"{abs(S[-1] - S[0]).max():.1e}")
    a, b = os.path.join(root, "single"), os.path.join(root, "split")
    if not (os.path.isdir(os.path.join(a, f"{p['endTime']:g}")) and os.path.isdir(os.path.join(b, f"{p['endTime']:g}"))):
        return
    ta, xba, xta, Ra = lock_fronts(a)
    tb, xbb, xtb, Rb = lock_fronts(b)
    cb = math.sqrt(G * p["betaS"] * p["H"])
    for name, t, xb, xt in (("single", ta, xba, xta), ("split", tb, xbb, xtb)):
        m = (t >= 2.0) & (xb < p["L"] - 0.15)
        vb = np.polyfit(t[m], xb[m], 1)[0]
        vt = -np.polyfit(t[m], xt[m], 1)[0]
        print(f"{name}: front speed along the bed {vb / cb:.3f}, along the surface {vt / cb:.3f} sqrt(g' H) "
              f"(Benjamin 1968: 0.5) between 2 s and the wall")
    print(f"split against single: largest difference of the density {max(abs(x - y).max() for x, y in zip(Ra, Rb)):.1e} "
          f"of {p['betaS']:g}, of the fronts {max(abs(xba - xbb).max(), abs(xta - xtb).max()):.1e} m")
    _, S = st.series(b, Nx * Nz, "S")
    _, T = st.series(b, Nx * Nz, "T")
    dS, dT = 0.5, 0.5 * p["betaS"] / p["betaT"]
    print(f"split: T against the mixing line 10 + {dT / dS:g} S: largest difference "
          f"{max(abs(tt - 10 - dT / dS * s).max() for s, tt in zip(S, T)):.1e} K of {abs(dT):g} K")
    if ax is not None:
        ax.plot(ta, xba, color="#1f5fa8", lw=1.0, label="salinity alone")
        ax.plot(ta, xta, color="#1f5fa8", lw=1.0)
        ax.plot(tb[::2], xbb[::2], "o", color="#c0392b", ms=2.5, mfc="none", label="half salinity, half temperature")
        ax.plot(tb[::2], xtb[::2], "o", color="#c0392b", ms=2.5, mfc="none")
        tt = np.array([0, min(p["endTime"], 0.5 * p["L"] / (0.5 * cb))])
        ax.plot(tt, p["L"] / 2 + 0.5 * cb * tt, "k:", lw=0.8, label=r"$0.5\sqrt{g'H}$")
        ax.plot(tt, p["L"] / 2 - 0.5 * cb * tt, "k:", lw=0.8)
        ax.set_xlabel(r"$t$ [s]"); ax.set_ylabel("fronts [m]")
        ax.legend(frameon=False, fontsize=6.5)


# ------------------------------------------------------------- channel ----

def channel(case, p=CHANNEL):
    st.channel(case, p)
    Nx, Nz = p["Nx"], p["Nz"]
    st.edit(case, "constant/NHFOAMProperties", st.strat(p["beta"]), strat(dict(
        S=dict(beta=p["beta"], reference=0, kappa=p["kS"]),
        T=dict(beta=p["betaT"], reference=p["Tsea"], kappa=p["kT"]))))
    st.edit(case, "system/fvSchemes", "    div(phi,S)      Gauss limitedLinear 1;",
            "    div(phi,S)      Gauss limitedLinear 1;\n    div(phi,T)      Gauss limitedLinear 1;")
    st.edit(case, "system/fvSolution", '"(S|SFinal)"', '"(S|T|SFinal|TFinal)"')
    write(case, "T", np.full(Nx * Nz, p["Tsea"]), dict(
        surface=st.ZG, bottom=st.ZG,
        left=f"        type            fixedValue;\n        value           uniform {p['Triver']:g};",
        right=f"        type            inletOutlet;\n        inletValue      uniform {p['Tsea']:g};\n"
              f"        value           uniform {p['Tsea']:g};"))


def channel_plot(out, case, time, ref=None, p=CHANNEL):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    Nx, Nz, L, H = p["Nx"], p["Nz"], p["L"], p["H"]
    gp = G * (p["beta"] * p["S"] - p["betaT"] * (p["Triver"] - p["Tsea"]))
    gp0 = G * p["beta"] * p["S"]
    r = st.channel_check(case, time, p)
    S, U = r["S"], r["U"]
    T = st.read_field(case, time, "T", Nx * Nz).reshape(Nz, Nx)
    line = p["Triver"] + (p["Tsea"] - p["Triver"]) * S / p["S"]
    dev = T - line
    print(f"density difference of the two waters: {gp / G:.5f} ({gp0 / G:.5f} from the salinity, "
          f"{(gp - gp0) / G:.5f} from the temperature)")
    print(f"T against the mixing line with S at {time} s: largest difference {abs(dev).max():.2e} K, rms "
          f"{np.sqrt(np.mean(dev ** 2)):.2e} K of {p['Triver'] - p['Tsea']:g} K; T between {T.min():.4f} and {T.max():.4f}, "
          f"S between {S.min():.4f} and {S.max():.4f}")

    def fronts(c):
        f = []
        for d in sorted((d for d in os.listdir(c) if d.replace(".", "", 1).isdigit() and d != "0"), key=float):
            f.append((float(d), st.channel_check(c, d, p)["front"]))
        return np.array(f)

    def describe(name, c, g1, rr):
        f = fronts(c)
        m = f[:, 0] >= 200
        speed = np.polyfit(f[m, 0], f[m, 1], 1)[0]
        rib = g1 * rr["thick"] / rr["dU"] ** 2
        print(f"{name}: front at " + ", ".join(f"{t:g} s: {x:.0f} m" for t, x in f) + f"; speed from 200 s {speed:.3f} m/s = "
              f"{speed / math.sqrt(g1 * H):.3f} sqrt(g' H); at 250 m: shear layer {rr['thick']:.2f} m thick, velocity "
              f"difference {rr['dU']:.2f} m/s, g' delta/dU^2 = {rib:.2f}; {rr['billows']} billows between 100 and 350 m, "
              f"spacing {rr['billow']:.1f} m")
        return f, speed

    f1, s1 = describe("salinity and temperature", case, gp, r)
    if ref:
        r0 = st.channel_check(ref, time, p)
        f0, s0 = describe("salinity alone", ref, gp0, r0)
        print(f"ratio of the front speeds {s1 / s0:.3f}; ratio of sqrt(g'): {math.sqrt(gp / gp0):.3f}")
    fig = plt.figure(figsize=(7.4, 4.6))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.25])
    ax = fig.add_subplot(gs[0, :])
    pc = ax.pcolormesh(r["x"], r["z"], T, cmap="RdYlBu_r", vmin=p["Tsea"], vmax=p["Triver"], shading="auto", rasterized=True)
    ax.contour(r["x"], r["z"], S, levels=[0.5 * p["S"]], colors="k", linewidths=0.4)
    ax.set_xlabel(r"$x$ [m]"); ax.set_ylabel(r"$z$ [m]"); ax.set_xlim(0, L)
    fig.colorbar(pc, ax=ax, pad=0.01).set_label(r"$T$ [$^\circ$C]")
    ax = fig.add_subplot(gs[1, 0])
    k = np.random.default_rng(1).choice(S.size, 6000, replace=False)
    ax.plot(S.ravel()[k], T.ravel()[k], ".", ms=1.5, color="#1f5fa8", rasterized=True, label="NHFOAM, cells")
    ax.plot([0, p["S"]], [p["Triver"], p["Tsea"]], "k", lw=0.8, label="mixing line")
    ax.set_xlabel(r"$S$ [psu]"); ax.set_ylabel(r"$T$ [$^\circ$C]"); ax.legend(frameon=False, fontsize=6.5)
    ax = fig.add_subplot(gs[1, 1])
    m = (r["x"] >= 226) & (r["x"] <= 274)
    ax.plot(S[:, m].mean(axis=1) / p["S"], r["z"], color="#1f5fa8", lw=1.0, label=r"$S/26$")
    ax.plot((T[:, m].mean(axis=1) - p["Tsea"]) / (p["Triver"] - p["Tsea"]), r["z"], color="#c0392b", lw=1.0,
            label=r"$(T-10)/10$")
    ax.plot(U[:, m].mean(axis=1), r["z"], color="k", lw=1.0, label=r"$U$ [m/s]")
    ax.set_xlabel("means over 226 to 274 m"); ax.set_ylabel(r"$z$ [m]"); ax.legend(frameon=False, fontsize=6.5)
    ax = fig.add_subplot(gs[1, 2])
    ax.plot(f1[:, 0], f1[:, 1], "o-", color="#c0392b", ms=3, lw=0.9, label=r"$S$ and $T$")
    if ref:
        ax.plot(f0[:, 0], f0[:, 1], "s--", color="#1f5fa8", ms=3, mfc="none", lw=0.9, label=r"$S$ alone")
    ax.set_xlabel(r"$t$ [s]"); ax.set_ylabel("front [m]"); ax.legend(frameon=False, fontsize=6.5)
    for a in fig.axes[2:]:
        a.grid(alpha=0.3)
    fig.tight_layout()
    save(fig, out)


def small(case):
    """A short run for the regression suite: the split lock exchange."""
    lock(case, "split", dict(LOCK, Nx=75, Nz=15, endTime=3.0))


if __name__ == "__main__":
    if sys.argv[1] == "build":
        root = sys.argv[2]
        names = sys.argv[3:] or ["diffuse", "cancel", "single", "split", "channel"]
        os.makedirs(root, exist_ok=True)
        os.chdir(root)
        for n in names:
            if n == "diffuse":
                diffuse(n)
            elif n == "channel":
                channel(n)
            else:
                lock(n, n)
    elif sys.argv[1] == "check":
        root = sys.argv[2]
        ax = [None, None]
        if len(sys.argv) > 3:
            from latex_style import use_latex, save
            use_latex()
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.9))
        if os.path.isdir(os.path.join(root, "diffuse", f"{DIFF['endTime']:g}")):
            diffuse_check(os.path.join(root, "diffuse"), ax=ax[0])
        lock_check(root, ax=ax[1])
        if len(sys.argv) > 3:
            for a in ax:
                a.grid(alpha=0.3)
            fig.tight_layout()
            save(fig, sys.argv[3])
    else:
        channel_plot(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5] if len(sys.argv) > 5 else None)
