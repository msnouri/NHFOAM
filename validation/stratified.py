#!/usr/bin/env python3
"""Density stratification and large-eddy simulation of stratified flows
(the approach of NHWAVE in Zhou et al. 2017: salinity transport, Boussinesq
buoyancy, the Smagorinsky model).

    seiche_<Nz>   internal seiche of two layers in a closed basin: period
                  against the two-layer theory
    lock          lock exchange in a closed tank (2DV): front speed against
                  Benjamin (1968), 0.5 sqrt(g' H)
    lock3d        the same in 3D with the Smagorinsky model
    channel       fresh water sent into a channel of salt water (the set-up
                  of Zhou et al. 2017, as a 2DV slice at the grid of their
                  case 1): front, shear layer and billows against the numbers
                  of the paper

usage: stratified.py build <dir> [names]
       stratified.py check <dir> [<out.png>]
       stratified.py channel <out.png> <case> <time>
"""
import os
import sys
import math
import numpy as np
import make_case as mc

G = 9.81
CS02 = (0.2 ** 2 * math.sqrt(1.048)) ** (2.0 / 3.0)      # Ck of Cs = 0.2
SEICHE = dict(L=4.0, H=1.0, Nx=80, beta=0.02, a=0.02, delta=0.02, periods=3)
LOCK = dict(L=3.0, H=0.3, Nx=300, Nz=60, beta=0.01, dt=0.01, endTime=16.0)
LOCK3D = dict(L=2.0, H=0.2, W=0.2, Nx=200, Ny=20, Nz=40, beta=0.01, dt=0.01, endTime=12.0)
CHANNEL = dict(L=500.0, H=10.0, Nx=1000, Nz=100, S=26.0, beta=7.5e-4, U=0.6, endTime=380.0)


def strat(beta, Prt=1.0):
    return f"""
stratification
{{
    field   S;
    beta    {beta:g};
    S0      0;
    kappa   1e-9;
    Prt     {Prt:g};
}}
"""


def write_S(case, values, patches, empty=True):
    body = "\n".join(f"{v:.8g}" for v in values)
    bf = "".join(f"    {n}\n    {{\n{t}\n    }}\n" for n, t in patches.items())
    if empty:
        bf += "    frontAndBack\n    {\n        type            empty;\n    }\n"
    mc.write(case, "0/S", "volScalarField", f"""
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


def edit(case, rel, old, new):
    p = os.path.join(case, rel)
    s = open(p).read()
    assert s.count(old) == 1, (rel, old)
    open(p, "w").write(s.replace(old, new))


SSOLVER = """
    "(S|SFinal)"
    {
        solver          PBiCGStab;
        preconditioner  DILU;
        tolerance       1e-12;
        relTol          0;
    }
"""
ZG = "        type            zeroGradient;"


def schemes(case, extra=""):
    edit(case, "system/fvSchemes", "    div((nuEff*dev2(T(grad(U))))) Gauss linear;",
         "    div((nuEff*dev2(T(grad(U))))) Gauss linear;\n    div(phi,S)      Gauss limitedLinear 1;" + extra)


def series(case, n, name="S"):
    """Times and the internal field of a scalar at all written times."""
    ds = sorted((d for d in os.listdir(case) if d.replace(".", "", 1).replace("e-", "", 1).isdigit() and d != "0"),
                key=float)
    return np.array([float(d) for d in ds]), [read_field(case, d, name, n) for d in ds]


# -------------------------------------------------------------------------
def seiche_period(p=SEICHE):
    """Two layers of equal depth under a rigid lid (Boussinesq)."""
    k = math.pi / p["L"]
    h = p["H"] / 2
    om2 = G * p["beta"] * k / (2 / math.tanh(k * h))
    return 2 * math.pi / math.sqrt(om2)


def seiche_period_profile(delta, p=SEICHE, n=2000):
    """Gravest internal mode of the density profile with an interface of
    thickness delta (tanh) under a rigid lid: W'' + (N^2/omega^2 - 1) k^2 W
    = 0 with W = 0 at the bed and the lid."""
    k, H = math.pi / p["L"], p["H"]
    z = np.linspace(-H, 0, n + 2)[1:-1]
    dz = z[1] - z[0]
    N2 = G * p["beta"] * 0.5 / delta / np.cosh((z + H / 2) / delta) ** 2
    A = (np.diag(np.full(n, -2.0)) + np.diag(np.ones(n - 1), 1) + np.diag(np.ones(n - 1), -1)) / dz ** 2 - k * k * np.eye(n)
    lam = np.linalg.eigvals(np.linalg.solve(A, -np.diag(N2 * k * k)))      # omega^2
    return 2 * math.pi / math.sqrt(lam.real.max())


def seiche(case, Nz, p=SEICHE):
    L, H, Nx = p["L"], p["H"], p["Nx"]
    T = seiche_period(p)
    dt = T / 800
    dy = L / Nx
    mc.constant_files(case, nh_extra=strat(p["beta"]))
    mc.system_files(case, endTime=p["periods"] * T, deltaT=dt, writeInterval=20,
                    conv="Gauss linear", extraSolver=SSOLVER)
    schemes(case)
    mc.blockmesh_flat(case, L, H, dy, Nx, Nz)
    mc.common_fields(case)
    x = (np.arange(Nx) + 0.5) * L / Nx
    z = -H + (np.arange(Nz) + 0.5) * H / Nz
    zi = -H / 2 + p["a"] * np.cos(math.pi * x / L)
    S = 0.5 * (1 - np.tanh((z[:, None] - zi[None, :]) / p["delta"]))
    write_S(case, S.ravel(), dict(surface=ZG, bottom=ZG, left=ZG, right=ZG))
    mc.allrun(case, """
    runApplication blockMesh
    runApplication NHFOAM
    """)


def seiche_check(case, Nz, p=SEICHE):
    t, F = series(case, p["Nx"] * Nz)
    S = np.array([f.reshape(Nz, p["Nx"])[:, 0] for f in F])
    zi = -p["H"] + S.sum(axis=1) * p["H"] / Nz + p["H"] / 2          # displacement at the wall
    zi = zi - zi.mean()
    # period from the zero crossings
    up = np.where((zi[:-1] < 0) & (zi[1:] >= 0))[0]
    tc = t[up] - zi[up] * (t[up + 1] - t[up]) / (zi[up + 1] - zi[up])
    T = np.diff(tc).mean()
    pk = [zi[(t >= a) & (t < b)].max() for a, b in zip(tc[:-1], tc[1:])]
    # thickness of the interface at the wall at the start and the end: the
    # tanh with the same largest gradient
    dz = p["H"] / Nz
    dl = [0.5 / (np.abs(np.diff(r)).max() / dz) for r in (S[0], S[-1])]
    return dict(T=T, T_theory=seiche_period(p), T_profile=[seiche_period_profile(max(d, 1e-3), p, 600) for d in dl],
                delta=dl, a0=zi[0], peaks=pk, t=t, zi=zi)


# -------------------------------------------------------------------------
def lock(case, p=LOCK, les=False):
    L, H, Nx, Nz = p["L"], p["H"], p["Nx"], p["Nz"]
    dy = L / Nx
    mc.constant_files(case, nh_extra=strat(p["beta"]))
    mc.system_files(case, endTime=p["endTime"], deltaT=p["dt"], writeInterval=int(round(0.25 / p["dt"])),
                    conv="Gauss limitedLinearV 1", extraSolver=SSOLVER)
    schemes(case)
    mc.blockmesh_flat(case, L, H, dy, Nx, Nz)
    mc.common_fields(case)
    if les:
        mc.les_files(case, Ck=CS02)
    x = (np.arange(Nx) + 0.5) * L / Nx
    S = np.tile(np.where(x < L / 2, 1.0, 0.0), Nz)
    write_S(case, S, dict(surface=ZG, bottom=ZG, left=ZG, right=ZG))
    mc.allrun(case, """
    runApplication blockMesh
    runApplication NHFOAM
    """)


def lock_check(case, p=LOCK):
    Nx, L, Nz = p["Nx"], p["L"], p["Nz"]
    Ny = p.get("Ny", 1)
    t, F = series(case, Nx * Ny * Nz)
    x = (np.arange(Nx) + 0.5) * L / Nx
    F = [f.reshape(Nz, Ny, Nx).mean(axis=1) for f in F]              # mean across the tank
    bot, top = np.array([f[0] for f in F]), np.array([f[-1] for f in F])
    xb = np.array([x[np.where(r > 0.5)[0].max()] for r in bot])          # salt front along the bed
    xt = np.array([x[np.where(r < 0.5)[0].min()] for r in top])          # fresh front along the surface
    ub = math.sqrt(G * p["beta"] * p["H"])
    m = (xb > L / 2 + 0.3) & (xb < L - 0.3)
    fb = np.polyfit(t[m], xb[m], 1)[0] / ub
    m = (xt < L / 2 - 0.3) & (xt > 0.3)
    ft = -np.polyfit(t[m], xt[m], 1)[0] / ub
    return dict(t=t, xb=xb, xt=xt, Fr_bed=fb, Fr_surface=ft, ub=ub)


def lock3d(case, p=LOCK3D):
    """A tank with slip side walls; the lock gate is wavy in y so that the
    front is not uniform across the tank."""
    L, H, W, Nx, Ny, Nz = (p[k] for k in ("L", "H", "W", "Nx", "Ny", "Nz"))
    mc.constant_files(case, nh_extra=strat(p["beta"]))
    mc.system_files(case, endTime=p["endTime"], deltaT=p["dt"], writeInterval=int(round(0.5 / p["dt"])),
                    conv="Gauss limitedLinearV 1", extraSolver=SSOLVER)
    schemes(case)
    mc.blockmesh_flat(case, L, H, W, Nx, Nz)
    edit(case, "system/blockMeshDict", f"({Nx} 1 {Nz})", f"({Nx} {Ny} {Nz})")
    edit(case, "system/blockMeshDict", "type empty;", "type wall;")
    mc.common_fields(case, walls=("left", "right", "frontAndBack"), empty=False)
    mc.les_files(case, Ck=CS02, patches={n: "zeroGradient" for n in ("surface", "bottom", "left", "right", "frontAndBack")})
    x = (np.arange(Nx) + 0.5) * L / Nx
    y = (np.arange(Ny) + 0.5) * W / Ny
    rng = np.random.default_rng(1)
    gate = L / 2 + 0.01 * rng.standard_normal(Ny)
    S2 = np.where(x[None, :] < gate[:, None], 1.0, 0.0)               # (y, x)
    S = np.tile(S2.ravel(), Nz)
    write_S(case, S, dict(surface=ZG, bottom=ZG, left=ZG, right=ZG, frontAndBack=ZG), empty=False)
    mc.allrun(case, """
    runApplication blockMesh
    runApplication NHFOAM
    """)


# -------------------------------------------------------------------------
def channel(case, p=CHANNEL, Nx=None, Nz=None, les=True, maxCo=0.5):
    """Zhou et al. (2017) in a vertical plane: salt water at rest, fresh
    water sent in at the left with 0.6 m/s and taken out at the right.  The
    inflow rises linearly over 2L/sqrt(gH), one period of the surface
    seiche of the channel, which does not excite it (the paper has 60 s and
    an open boundary); the bed is a slip wall and the inflow uniform over
    the depth (the paper: a wall and a log profile)."""
    L, H = p["L"], p["H"]
    Nx, Nz = Nx or p["Nx"], Nz or p["Nz"]
    dy = L / Nx
    ramp = 2 * L / math.sqrt(G * H)
    mc.constant_files(case, nh_extra=strat(p["beta"]))
    mc.system_files(case, endTime=p["endTime"], deltaT=0.02, writeInterval=1000000,
                    conv="Gauss limitedLinearV 1", extraSolver=SSOLVER, nCorr=2)
    schemes(case)
    edit(case, "system/controlDict", "adjustTimeStep  no;", "adjustTimeStep  yes;")
    edit(case, "system/controlDict", "maxCo           0.5;", f"maxCo           {maxCo:g};")
    edit(case, "system/controlDict", "maxDeltaT       1;", "maxDeltaT       0.2;")
    edit(case, "system/controlDict", "writeControl    timeStep;", "writeControl    adjustableRunTime;")
    edit(case, "system/controlDict", "writeInterval   1000000;", "writeInterval   50;")
    mc.blockmesh_flat(case, L, H, dy, Nx, Nz)
    edit(case, "system/blockMeshDict", "    left\n    {\n        type wall;", "    left\n    {\n        type patch;")
    edit(case, "system/blockMeshDict", "    right\n    {\n        type wall;", "    right\n    {\n        type patch;")
    flow = f"""        type            uniformFixedValue;
        uniformValue    table ((0 (0 0 0)) ({ramp:.6g} ({p['U']:g} 0 0)) (1e6 ({p['U']:g} 0 0)));
        value           uniform (0 0 0);"""
    mc.common_fields(case)
    for patch in ("left", "right"):
        mc.set_patch(case, "U", patch, f"    {patch}\n    {{\n{flow}\n    }}\n")
    if les:
        mc.les_files(case, Ck=CS02)
    write_S(case, np.full(Nx * Nz, p["S"]), dict(
        surface=ZG, bottom=ZG,
        left="        type            fixedValue;\n        value           uniform 0;",
        right=f"        type            inletOutlet;\n        inletValue      uniform {p['S']:g};\n        value           uniform {p['S']:g};"))
    mc.allrun(case, """
    runApplication blockMesh
    runApplication NHFOAM
    """)
    return ramp


def read_field(case, time, name, n):
    """Internal field of a scalar (or the x and z components of a vector)
    written in ascii."""
    txt = open(os.path.join(case, time if isinstance(time, str) else f"{time:g}", name)).read()
    i = txt.index("internalField")
    j = txt.index("(", i)
    k = txt.index("\n)\n", j)
    body = txt[j + 1:k].replace("(", " ").replace(")", " ")
    a = np.array(body.split(), float)
    return a.reshape(n, -1) if len(a) > n else a


def channel_check(case, time, p=CHANNEL, Nx=None, Nz=None):
    Nx, Nz = Nx or p["Nx"], Nz or p["Nz"]
    L, H = p["L"], p["H"]
    S = read_field(case, time, "S", Nx * Nz).reshape(Nz, Nx)
    U = read_field(case, time, "U", Nx * Nz)[:, 0].reshape(Nz, Nx)
    x = (np.arange(Nx) + 0.5) * L / Nx
    z = (np.arange(Nz) + 0.5) * H / Nz                       # above the bed
    surf = S[-3:].mean(axis=0)
    front = x[np.where(surf < 0.5 * p["S"])[0].max()]
    # shear layer: between S = 0.05 and 0.95 of the salinity, means over 48 m
    out = dict(x=x, z=z, S=S, U=U, front=front)
    for xc in (250.0,):
        m = (x >= xc - 24) & (x <= xc + 24)
        Sm, Um = S[:, m].mean(axis=1), U[:, m].mean(axis=1)
        zl = np.interp(0.95 * p["S"], Sm[::-1], z[::-1])
        zu = np.interp(0.05 * p["S"], Sm[::-1], z[::-1])
        dU = np.interp(zu, z, Um) - np.interp(zl, z, Um)
        d = zu - zl
        out.update(Sm=Sm, Um=Um, zl=zl, zu=zu, dU=dU, thick=d,
                   Rib=G * p["beta"] * p["S"] * d / dU ** 2)
    # billows: dominant wavelength of the height of the S = S/2 surface
    zi = np.array([np.interp(0.5 * p["S"], S[::-1, i], z[::-1]) for i in range(Nx)])
    # billows: upcrossings of the interface about its 40 m running mean,
    # between 100 m and 30 m behind the front
    w = int(round(40.0 / (x[1] - x[0])))
    y = zi - np.convolve(zi, np.ones(w) / w, mode="same")
    x1 = min(350.0, front - 30.0)
    m = (x >= 100) & (x <= x1)
    n = int(((y[m][:-1] < 0) & (y[m][1:] >= 0)).sum())
    out.update(zi=zi, billow=(x1 - 100.0) / max(n, 1), billows=n, billow_rms=float(y[m].std()))
    return out


def plot_channel(out, case, time, p=CHANNEL):
    """Salinity in the vertical plane, the mean profiles at 250 m and the
    front against the numbers of Zhou et al. (2017)."""
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    r = channel_check(case, time)
    ramp = 2 * p["L"] / math.sqrt(G * p["H"])
    fronts = []
    for d in sorted((d for d in os.listdir(case) if d.replace(".", "", 1).isdigit() and d != "0"), key=float):
        fronts.append((float(d), channel_check(case, d)["front"]))
    fronts = np.array(fronts)
    # the paper raises the inflow over 60 s: the same inflow volume is
    # reached (ramp - 60)/2 later here
    teq = 350.0 + (ramp - 60.0) / 2
    m = fronts[:, 0] >= 200
    fit = np.polyfit(fronts[m, 0], fronts[m, 1], 1)
    speed = fit[0]
    # the last field is written before teq: the front goes on at its speed
    xf = float(np.interp(teq, fronts[:, 0], fronts[:, 1])) if teq <= fronts[-1, 0] else float(
        fronts[-1, 1] + speed * (teq - fronts[-1, 0]))
    print("front [m] at the written times:", ", ".join(f"{t:g} s: {x:.0f}" for t, x in fronts))
    print(f"front at t = {teq:.1f} s (350 s of the paper): {xf:.0f} m (paper 420 m); speed {speed:.2f} m/s, "
          f"{speed / math.sqrt(G * p['beta'] * p['S'] * p['H']):.3f} sqrt(g' H)")
    print(f"at 250 m, t = {time} s: shear layer from {r['zl']:.2f} to {r['zu']:.2f} m above the bed, thickness {r['thick']:.2f} m "
          f"(paper 3.5 m with k-epsilon, 4.7 m at its finest grid), velocity difference {r['dU']:.2f} m/s (paper 1.4), "
          f"g' delta/dU^2 = {r['Rib']:.2f} (0.34 and 0.45 from the thickness and velocity difference of the paper); "
          f"{r['billows']} billows between 100 and 350 m, spacing {r['billow']:.1f} m, rms height {r['billow_rms']:.2f} m "
          f"(paper: billows of about 16 m)")
    print(f"salinity between {r['S'].min():.3f} and {r['S'].max():.3f}")
    fig = plt.figure(figsize=(12.6, 5.6))
    gs = fig.add_gridspec(2, 4)
    a = fig.add_subplot(gs[0, :])
    im = a.pcolormesh(r["x"], r["z"], r["S"], cmap="viridis", shading="auto", rasterized=True)
    fig.colorbar(im, ax=a, label="salinity [psu]", pad=0.01)
    a.set_xlabel(r"$x$ [m]")
    a.set_ylabel(r"$z$ [m]")
    a.set_title(f"(a) $t = {time}$ s", loc="left", fontsize=9)
    a = fig.add_subplot(gs[1, :2])
    mm = (r["x"] >= 170) & (r["x"] <= 330)
    im = a.pcolormesh(r["x"][mm], r["z"], r["S"][:, mm], cmap="viridis", shading="auto", rasterized=True)
    a.set_xlabel(r"$x$ [m]")
    a.set_ylabel(r"$z$ [m]")
    a.set_title("(b) the body of the current", loc="left", fontsize=9)
    a = fig.add_subplot(gs[1, 2])
    a.plot(r["Sm"], r["z"], "C0-")
    a.axhline(r["zl"], color="k", ls=":", lw=0.8)
    a.axhline(r["zu"], color="k", ls=":", lw=0.8)
    a.set_xlabel("mean salinity at 250 m [psu]")
    a.set_ylabel(r"$z$ [m]")
    a.set_title("(c)", loc="left", fontsize=9)
    a.grid(alpha=0.3)
    a = fig.add_subplot(gs[1, 3])
    a.plot(r["Um"], r["z"], "C3-")
    a.axhline(r["zl"], color="k", ls=":", lw=0.8)
    a.axhline(r["zu"], color="k", ls=":", lw=0.8)
    a.set_xlabel("mean velocity at 250 m [m/s]")
    a.set_title("(d)", loc="left", fontsize=9)
    a.grid(alpha=0.3)
    fig.tight_layout()
    save(fig, out)


# -------------------------------------------------------------------------
def build(root, names=None):
    todo = names or ["seiche_20", "seiche_40", "lock", "lock_les", "lock3d", "channel"]
    for n in todo:
        c = os.path.join(root, n)
        if n.startswith("seiche"):
            seiche(c, int(n.split("_")[1]))
        elif n == "lock":
            lock(c)
        elif n == "lock_les":
            lock(c, les=True)
        elif n == "lock3d":
            lock3d(c)
        elif n == "channel":
            channel(c)


def check(root, out=None):
    res = {}
    for Nz in (20, 40):
        c = os.path.join(root, f"seiche_{Nz}")
        if os.path.isdir(c):
            r = res[f"seiche_{Nz}"] = seiche_check(c, Nz)
            print(f"internal seiche, {Nz} layers: period {r['T']:.2f} s (two-layer theory {r['T_theory']:.2f}; "
                  f"mode of the profile with the interface thickness at the start {r['delta'][0]:.3f} m: {r['T_profile'][0]:.2f} s, "
                  f"at the end {r['delta'][1]:.3f} m: {r['T_profile'][1]:.2f} s); "
                  f"peaks / first {', '.join(f'{v / r['a0']:.3f}' for v in r['peaks'])}")
    for n, p in (("lock", LOCK), ("lock_les", LOCK), ("lock3d", LOCK3D)):
        c = os.path.join(root, n)
        if os.path.isdir(c):
            r = res[n] = lock_check(c, p)
            print(f"{n}: front speed / sqrt(g' H): bed {r['Fr_bed']:.3f}, surface {r['Fr_surface']:.3f} (Benjamin 0.5)")
    if out:
        from latex_style import use_latex, save
        use_latex()
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.3))
        for n, r in res.items():
            if n.startswith("seiche"):
                ax[0].plot(r["t"] / r["T_theory"], r["zi"] / r["a0"], label=f"{n.split('_')[1]} layers")
        tt = np.linspace(0, SEICHE["periods"], 300)
        ax[0].plot(tt, np.cos(2 * np.pi * tt), "k--", lw=0.8, label="two-layer theory")
        ax[0].set_xlabel(r"$t/T$")
        ax[0].set_ylabel("interface at the wall / initial")
        ax[0].legend(fontsize=7)
        for n, lbl in (("lock", "2DV"), ("lock_les", "2DV, Smagorinsky"), ("lock3d", "3D, Smagorinsky")):
            if n in res:
                r = res[n]
                Lh = (LOCK3D if n == "lock3d" else LOCK)
                ax[1].plot(r["t"] * r["ub"] / Lh["H"], (r["xb"] - Lh["L"] / 2) / Lh["H"], label=lbl)
        tt = np.linspace(0, 8, 10)
        ax[1].plot(tt, 0.5 * tt, "k--", lw=0.8, label="Benjamin (1968)")
        ax[1].set_xlabel(r"$t\sqrt{g'H}/H$")
        ax[1].set_ylabel(r"front along the bed, $(x - x_0)/H$")
        ax[1].legend(fontsize=7)
        for a, tl in zip(ax, "ab"):
            a.set_title(f"({tl})", loc="left", fontsize=9)
            a.grid(alpha=0.3)
        fig.tight_layout()
        save(fig, out)


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build(sys.argv[2], sys.argv[3:])
    elif sys.argv[1] == "channel":
        plot_channel(sys.argv[2], sys.argv[3], int(sys.argv[4]))
    else:
        check(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
