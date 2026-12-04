#!/usr/bin/env python3
"""Tsunami-induced erosion of a dune in the large wave flume of CRIEPI
(Yoshii et al. 2017, 2018): benchmark problem 3 of the NTHMP tsunami
sediment transport workshop (2023), as modelled with FUNWAVE-TVD by Malone,
Kirby and Shi.

Lab: a 1/50 slope up to the still water shoreline at x = 40 m, a dune
0.2 m high centred near x = 40.9 m, and land with a slope of 1/50
(C2, C3), 1/100 (C7, C8) or none (C11, C13). Two parallel channels 0.6 m
wide, one with a fixed and one with a sand bed. The records of the surface
elevation and the velocity are from the fixed bed, the bed levels before
and after the run from the sand bed.

Data (Archive.zip of the benchmark page, C*.mat; read from DATA, not
distributed here): fixed_data (time, eta, u, w at the stations xf),
movable_data (concentration at x = 36 and 44 m), topo_data (x, initial
bed, final bed, change).

Model: 2DV. The inflow at x = 0.5 m takes the measured velocity there,
uniform over the depth and without absorption (the record holds the
incident and the reflected waves and the closing of the gate). The bed is
the measured initial bed, averaged over each column.

usage: yoshii_flume.py build <dir> <case> [fixed|movable] [key=value ...]
       yoshii_flume.py check <dir> [...]          # numbers of finished runs
       yoshii_flume.py plot <out.png> <case dir>:<label> ...
       yoshii_flume.py hydro <out.png> <fixed case dir>
"""
import os, sys, re, math
import numpy as np
import make_case as mc
from sediment import sed_dict, write_C, schemes, SOLVER, ZG

G = 9.81
DATA = os.environ.get("YOSHII_DATA", "/home/claude/ext/sed_bp3")
X0, XS = 0.5, 40.0                 # inflow section, still water shoreline
XLAND = 92.0                       # end of the flat land (C11, C13)
DUNE = (39.0, 43.0)                # range of the dune scores, as Malone et al.
# land slope, end of the model domain, median grain size [m] and porosity
# (Malone et al., Table 2), waveform
CASES = {"C2": dict(slope=1 / 50, xend=70.0, d50=0.217e-3, n=0.41, wave="bore"),
         "C3": dict(slope=1 / 50, xend=85.0, d50=0.235e-3, n=0.41, wave="peaked"),
         "C7": dict(slope=1 / 100, xend=100.0, d50=0.208e-3, n=0.42, wave="bore"),
         "C8": dict(slope=1 / 100, xend=100.0, d50=0.228e-3, n=0.42, wave="peaked"),
         "C11": dict(slope=0.0, xend=140.0, d50=0.217e-3, n=0.42, wave="bore"),
         "C13": dict(slope=0.0, xend=140.0, d50=0.260e-3, n=0.41, wave="peaked")}
# Brier skill scores of FUNWAVE-TVD (Malone et al., Table 5, set WWH):
# whole cross-shore profile and dune
FUNWAVE = {"C2": (0.83, 0.89), "C3": (0.51, 0.83), "C7": (0.76, 0.88), "C8": (0.53, 0.92),
           "C11": (-0.41, 0.76), "C13": (0.11, 0.92)}


def load(name):
    import scipy.io as sio
    m = sio.loadmat(os.path.join(DATA, name + ".mat"))
    fd = m["fixed_data"]
    tp = m["topo_data"]
    ok = (tp[:, 1] != 0) | (np.abs(tp[:, 0] - XS) < 0.5)        # zeros mark missing levels at the ends
    xf = m["xf"].ravel()
    eta = fd[:, 1, :].copy()
    # on land the gauges give the depth of the flow: add the bed level
    zf = np.interp(xf, tp[ok, 0], tp[ok, 1])
    eta[:, xf > XS] += np.maximum(zf[xf > XS], 0.0)
    return dict(xf=xf, t=fd[:, 0, 0], eta=eta, u=fd[:, 2, :],
                x=tp[ok, 0], z0=tp[ok, 1], z1=tp[ok, 2], dz=tp[ok, 3],
                tc=m["movable_data"][:, 0, :], conc=m["movable_data"][:, 1, :])


def smooth(v, n):
    k = np.ones(n) / n
    return np.convolve(np.pad(v, n // 2, mode="edge"), k, mode="valid")[:len(v)]


def bed(name, dx):
    """Column edges and the initial bed level there: the measured bed
    averaged over one column width, the design slope where there are no
    measurements (seaward of the first point and landward of the last)."""
    c = CASES[name]
    d = load(name)
    nx = int(round((c["xend"] - X0) / dx))
    xe = X0 + dx * np.arange(nx + 1)
    z = np.full(nx + 1, np.nan)
    i = np.searchsorted(d["x"], xe - dx / 2)
    j = np.searchsorted(d["x"], xe + dx / 2)
    for k in range(nx + 1):
        if j[k] - i[k] >= 0.5 * dx / 0.001:
            z[k] = d["z0"][i[k]:j[k]].mean()
    good = np.isfinite(z)
    first, last = np.argmax(good), len(z) - 1 - np.argmax(good[::-1])
    z[:first] = z[first] - (xe[first] - xe[:first]) / 50.0
    z[last + 1:] = z[last] + (xe[last + 1:] - xe[last]) * c["slope"]
    if c["slope"] == 0:
        # the flow leaves the flat land at its end: a step of 0.4 m down
        # over 4 m to a basin takes it away
        z -= 0.1 * np.clip(xe - XLAND, 0.0, 4.0)
    bad = ~np.isfinite(z)
    z[bad] = np.interp(xe[bad], xe[~bad], z[~bad])
    return xe, z


def inflow(name, window=0.3):
    """Time and the displacement X(t) = integral of the measured velocity
    at x = 0.5 m (a running mean over `window` seconds): the record of a
    piston that moves with the measured flow."""
    d = load(name)
    dt = d["t"][1] - d["t"][0]
    u = smooth(d["u"][:, 0], max(1, int(round(window / dt)) | 1))
    u[d["t"] < 5.0] *= np.sin(0.5 * np.pi * d["t"][d["t"] < 5.0] / 5.0) ** 2
    X = np.concatenate([[0.0], np.cumsum(0.5 * (u[1:] + u[:-1]) * dt)])
    return d["t"], X, u


def build(case, name, mode="movable", dx=0.04, nz=3, dt=0.002, endTime=130.0, film=0.005, ks=None,
          thetaCr=0.05, pickup="vanRijn", bedload="MPM", skin=None, pickupHeight=0.0, breaking=True, repose=0, mixing=True,
          conv="Gauss limitedLinearV 1", ws=None, slopeFactor=1.0, pickupFactor=1.0, coupling=False,
          maxCo=0.0, minDt=5e-4, damping=False, hindered=False, extra=""):
    c = CASES[name]
    d = load(name)
    ks = ks or 2.5 * c["d50"]
    xe, z = bed(name, dx)
    xs, hs, ztop = mc.beach_profile(list(xe), list(-z), film, dx)
    gx = [x for x in d["xf"] if X0 < x < min(c["xend"], XLAND) - dx]
    gtxt = "\n".join(f"    G{x:g}    ({x:.4f} {dx/2:g} 0);" for x in [X0 + dx / 2] + gx)
    snaps = " ".join(f"{t:g}" for t in np.arange(10.0, endTime + 1e-6, 2.0))
    brk = """
breaking
{
    model       hybrid;
}
""" if breaking else ""
    mix = f"""
channelMixing
{{
    ks          {ks:g};
}}
""" if mixing and mode == "movable" else ""
    sed = ""
    if mode == "movable":
        kw = dict(d50=c["d50"], porosity=c["n"], criticalShields=thetaCr, suspended="yes", pickup=pickup,
                  bedload=bedload, slopeFactor=slopeFactor, bedChange="yes", morFac=1,
                  fixedBedPatches="(left)")
        if ws:
            kw["settlingVelocity"] = ws
        if repose:
            kw["reposeAngle"] = repose
        if pickupFactor != 1.0:
            kw["pickupFactor"] = pickupFactor
        if skin:
            kw["skinFriction"] = skin
        if pickupHeight:
            kw["pickupHeight"] = f"{pickupHeight * c['d50']:.4g}"      # in grain diameters
        if damping:
            kw["pickupDamping"] = "yes"
        if hindered:
            kw["hinderedSettling"] = "yes"
        if coupling:
            kw["densityCoupling"] = "yes"
        sed = sed_dict(**kw)
    mc.constant_files(case, nh_extra=f"""
wettingDrying
{{
    minDepth    {film:g};
}}

bottomFriction
{{
    ks          {ks:g};
}}
{brk}{mix}{sed}{extra}
etaMax          yes;
gaugeVelocity   yes;
surfaceSnapshots ({snaps});

gauges
{{
{gtxt}
}}
""")
    mc.system_files(case, endTime=endTime, deltaT=dt, writeInterval=max(1, int(round(endTime / dt))),
                    nCorr=3, nNonOrth=1, pTol=1e-10, conv=conv, libs=True,
                    extraSolver=SOLVER if mode == "movable" else "")
    if maxCo:
        p = os.path.join(case, "system", "controlDict")
        s = open(p).read().replace("adjustTimeStep  no;", "adjustTimeStep  yes;")
        s = re.sub(r"maxCo\s+[0-9.]+;", f"maxCo           {maxCo:g};", s)
        s = re.sub(r"maxDeltaT\s+[0-9.]+;", f"maxDeltaT       {dt:g};", s)
        s = s.replace("maxCo ", f"minDeltaT       {minDt:g};\nmaxCo ")
        s = s.replace("writeControl    timeStep;", "writeControl    adjustableRunTime;")
        s = re.sub(r"writeInterval\s+[0-9]+;", f"writeInterval   {endTime:g};", s)
        open(p, "w").write(s)
    if mode == "movable":
        schemes(case)
    mc.blockmesh_profile(case, xs, hs, dx, dx, nz, ztop=ztop)
    mc.common_fields(case)
    t, X, u = inflow(name)
    with open(os.path.join(case, "constant", "inflow.dat"), "w") as f:
        f.write("(\n" + "\n".join(f"({a:.4f} {b:.8g})" for a, b in zip(t[::2], X[::2])) + "\n)\n")
    text = f"""theory      timeSeries;
        depth       {-z[0]:.6g};
        direction   (1 0 0);
        origin      ({X0:g} 0 0);
        paddle                       // integral of the measured velocity
        {{
            type    tableFile;
            file    "$FOAM_CASE/constant/inflow.dat";
        }}"""
    mc.set_patch(case, "U", "left", mc.wave_bc("left", text, absorb=False))
    if mode == "movable":
        write_C(case, "uniform 0", dict(surface=ZG, bottom=ZG, right=ZG, left=ZG))
    mc.allrun(case, "runApplication blockMesh\nrunApplication NHFOAM\n")
    np.savetxt(os.path.join(case, "bed0.dat"), np.c_[0.5 * (xe[1:] + xe[:-1]), 0.5 * (z[1:] + z[:-1])])
    with open(os.path.join(case, "params.txt"), "w") as f:
        f.write(f"name {name}\nmode {mode}\ndx {dx:g}\nnz {nz}\n")


# ------------------------------------------------------------------ results
def params(case):
    return dict(l.split() for l in open(os.path.join(case, "params.txt")))


def gauges(case):
    """Time, names, eta and the depth-averaged velocity at the gauges."""
    gd = os.path.join(case, "postProcessing", "gauges")
    sub = os.path.join(gd, sorted(os.listdir(gd), key=float)[0])
    head = [l for l in open(os.path.join(sub, "eta.dat")) if l.startswith("#")][-1].split()[2:]
    e = np.loadtxt(os.path.join(sub, "eta.dat"))
    U = np.loadtxt(os.path.join(sub, "U.dat"))
    n = min(len(e), len(U))
    return e[:n, 0], head, e[:n, 1:], U[:n, 1::6]


def last_time(case):
    return max((x for x in os.listdir(case) if re.fullmatch(r"[0-9.]+", x) and x != "0"), key=float)


def bed_change(case):
    """Column centres, initial bed and the bed change at the last time."""
    from sediment import read_field
    p = params(case)
    b0 = np.loadtxt(os.path.join(case, "bed0.dat"))
    nz = int(p["nz"])
    txt = open(os.path.join(case, last_time(case), "bedChange")).read()
    n = int(re.search(r"internalField\s+nonuniform List<scalar>\s*\n?(\d+)", txt).group(1))
    v = read_field(case, last_time(case), "bedChange", n)
    xc = read_centres(case, n)
    # one value per column: the cells of a column carry the same change
    order = np.argsort(xc, kind="stable")
    xs, vs = xc[order], v[order]
    xu, idx = np.unique(np.round(xs, 6), return_index=True)
    return xu, np.interp(xu, b0[:, 0], b0[:, 1]), vs[idx]


def read_centres(case, n):
    """x of the cell centres from the mesh (points, faces, owner)."""
    pm = os.path.join(case, "constant", "polyMesh")

    def body(name):
        s = open(os.path.join(pm, name)).read()
        i = s.index("(", s.index("\n(") if "\n(" in s else 0)
        return s[i:]
    pts = np.array(re.findall(r"\(([-0-9.eE+]+) ([-0-9.eE+]+) ([-0-9.eE+]+)\)", body("points")), float)
    faces = [np.array(f.split(), int) for f in re.findall(r"\d+\(([0-9 ]+)\)", body("faces"))]
    own = np.array(re.findall(r"^(\d+)$", body("owner"), re.M), int)[:len(faces)]
    sx = np.zeros(n); cnt = np.zeros(n)
    for f, o in zip(faces, own):
        sx[o] += pts[f, 0].mean(); cnt[o] += 1
    nei = np.array(re.findall(r"^(\d+)$", body("neighbour"), re.M), int)
    for f, o in zip(faces[:len(nei)], nei):
        sx[o] += pts[f, 0].mean(); cnt[o] += 1
    return sx / cnt


def scores(x, dz_model, d, rng=None):
    """rms error [m] and Brier skill score of the bed change against the
    measured one (the initial bed as the reference prediction)."""
    lo, hi = rng or (x.min(), min(x.max(), d["x"].max()))
    m = (x >= max(lo, d["x"].min())) & (x <= min(hi, d["x"].max()))
    obs = np.interp(x[m], d["x"], smooth(d["dz"], 41))
    err = dz_model[m] - obs
    return math.sqrt(np.mean(err ** 2)), 1 - np.mean(err ** 2) / np.mean(obs ** 2)


def check(case):
    p = params(case)
    d = load(p["name"])
    out = dict(name=p["name"], mode=p["mode"])
    t, names, e, u = gauges(case)
    xg = np.array([float(n[1:]) for n in names])
    rows = []
    for k, x in enumerate(xg[1:], 1):
        j = np.argmin(np.abs(d["xf"] - x))
        em = np.interp(d["t"], t, e[:, k])
        m = d["t"] <= t[-1]
        eo = d["eta"][m, j]
        m1 = d["t"] <= min(60.0, t[-1])
        rows.append((x, eo.max(), em[m].max(), math.sqrt(np.mean((em[m1] - d["eta"][m1, j]) ** 2)),
                     np.abs(d["u"][m, j]).max() > 0 and smooth(d["u"][m, j], 21).max() or np.nan,
                     np.interp(d["t"][m], t, u[:, k]).max()))
    out["gauges"] = np.array(rows)
    j0 = 0
    eb = np.interp(d["t"], t, e[:, 0]); m = d["t"] <= t[-1]
    out["eta_in_rms"] = math.sqrt(np.mean((eb[m] - d["eta"][m, j0]) ** 2))
    out["eta_in_max"] = (d["eta"][m, j0].max(), eb[m].max())
    if p["mode"] == "movable":
        x, z0, dz = bed_change(case)
        out["cs"] = scores(x, dz, d, (X0 + 1.0, 1e9))
        out["dune"] = scores(x, dz, d, DUNE)
        out["dzmin"] = (d["dz"].min(), dz.min())
        out["bed"] = (x, z0, dz)
    return out


def report(case):
    r = check(case)
    g = r["gauges"]
    print(f"{case}: {r['name']} {r['mode']}")
    print(f"  eta at the inflow: max {r['eta_in_max'][1]:.3f} m (lab {r['eta_in_max'][0]:.3f}), rms {r['eta_in_rms']*100:.1f} cm")
    sel = [np.argmin(np.abs(g[:, 0] - x)) for x in (20, 30, 36, 40, 41, 44, 50, 60)]
    for i in sorted(set(sel)):
        print(f"  x = {g[i,0]:6.2f} m: eta max {g[i,2]:.3f} (lab {g[i,1]:.3f}) rms to 60 s {g[i,3]*100:.1f} cm; u max {g[i,5]:.2f} (lab {g[i,4]:.2f})")
    print(f"  rms of eta to 60 s over the stations: {100*np.sqrt(np.mean(g[:,3]**2)):.1f} cm "
          f"(largest measured eta {g[:,1].max():.2f} m)")
    if "cs" in r:
        f = FUNWAVE.get(r["name"], (float('nan'),) * 2)
        print(f"  bed change: dune rmse {r['dune'][0]*100:.2f} cm BSS {r['dune'][1]:.2f} (FUNWAVE {f[1]:.2f}); "
              f"cross-shore rmse {r['cs'][0]*100:.2f} cm BSS {r['cs'][1]:.2f} (FUNWAVE {f[0]:.2f}); "
              f"deepest erosion {r['dzmin'][1]*100:.1f} cm (lab {r['dzmin'][0]*100:.1f})")
    return r


def plot(out, items):
    from latex_style import use_latex, save
    import matplotlib.pyplot as plt
    use_latex()
    rs = [(check(c), lab) for c, lab in items]
    names = sorted({r["name"] for r, _ in rs}, key=lambda s: int(s[1:]))
    fig, axs = plt.subplots(len(names), 2, figsize=(7.2, 2.1 * len(names) + 0.4), squeeze=False)
    for ax, name in zip(axs, names):
        d = load(name)
        ax[0].plot(d["x"], d["z0"], color="0.6", lw=0.8, label="initial")
        ax[0].plot(d["x"], d["z1"], "k", lw=0.8, label="measured")
        ax[1].plot(d["x"], 100 * smooth(d["dz"], 41), "k", lw=0.8, label="measured")
        for (r, lab), ls in zip([q for q in rs if q[0]["name"] == name], ["C0", "C3", "C2", "C1"]):
            x, z0, dz = r["bed"]
            ax[0].plot(x, z0 + dz, ls, lw=0.9, label=lab)
            ax[1].plot(x, 100 * dz, ls, lw=0.9, label=lab)
        ax[0].set_xlim(38, 46); ax[0].set_ylim(-0.08, 0.26)
        ax[1].set_xlim(30, 60); ax[1].set_ylim(-22, 6)
        ax[0].set_ylabel(f"{name}: $z_b$ [m]"); ax[1].set_ylabel(r"$\Delta z_b$ [cm]")
    axs[-1][0].set_xlabel("$x$ [m]"); axs[-1][1].set_xlabel("$x$ [m]")
    axs[0][0].legend(fontsize=7, frameon=False)
    fig.tight_layout()
    save(fig, out)


def hydro(out, case, stations=(20, 30, 36, 40, 42, 44, 50, 56)):
    from latex_style import use_latex, save
    import matplotlib.pyplot as plt
    use_latex()
    p = params(case)
    d = load(p["name"])
    t, names, e, u = gauges(case)
    xg = np.array([float(n[1:]) for n in names])
    fig, axs = plt.subplots(len(stations), 2, figsize=(7.2, 1.15 * len(stations) + 0.5), sharex=True)
    for ax, x in zip(axs, stations):
        k = np.argmin(np.abs(xg - x)); j = np.argmin(np.abs(d["xf"] - x))
        ax[0].plot(d["t"], d["eta"][:, j], "k", lw=0.7, label="measured")
        ax[0].plot(t, e[:, k], "C0", lw=0.8, label="NHFOAM")
        if np.abs(d["u"][:, j]).max() > 0:
            ax[1].plot(d["t"], smooth(d["u"][:, j], 21), "k", lw=0.7)
        ax[1].plot(t, u[:, k], "C0", lw=0.8)
        ax[0].set_ylabel(r"$\eta$ [m]"); ax[1].set_ylabel("$u$ [m/s]")
        ax[0].text(0.98, 0.8, f"$x = {d['xf'][j]:g}$ m", transform=ax[0].transAxes, ha="right", fontsize=7)
    axs[0][0].legend(fontsize=7, frameon=False, loc="upper left")
    axs[-1][0].set_xlabel("$t$ [s]"); axs[-1][1].set_xlabel("$t$ [s]")
    axs[0][0].set_xlim(15, min(130, t[-1]))
    fig.tight_layout()
    save(fig, out)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "build":
        kw = {}
        for s in a[4:]:
            k, v = s.split("=")
            try:
                v = int(v)
            except ValueError:
                try:
                    v = float(v)
                except ValueError:
                    v = {"yes": True, "no": False}.get(v, v)
            kw[k] = v
        build(a[1], a[2], a[3] if len(a) > 3 else "movable", **kw)
    elif a[0] == "check":
        for c in a[1:]:
            report(c)
    elif a[0] == "plot":
        plot(a[1], [s.split(":", 1) for s in a[2:]])
    elif a[0] == "hydro":
        hydro(a[1], a[2])
