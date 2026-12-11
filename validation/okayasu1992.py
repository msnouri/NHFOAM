#!/usr/bin/env python3
"""Undertow of regular and random waves on a 1/20 slope (Okayasu and
Katayama 1992, ICCE 23, ch. 66): the roller fluxes of 6.34 and 6.36 with
random waves (README 6.37).

Flume of 0.35 m still-water depth, a 1/20 slope from x = -7 m to the
shoreline at x = 0 and on to x = +1 m, smooth bed.  Case 1: regular waves,
H = 7.85 cm, T = 1.20 s (stream function).  Case 2: random waves of the
Bretschneider-Mitsuyasu spectrum, H1/3 = 8.28 cm, T1/3 = 1.26 s, taken
here as a JONSWAP spectrum with gamma = 1, Hm0 = 8.28 cm and
Tp = 1.05 T1/3 = 1.32 s.  The undertow was measured with an LDV on seven
lines (x = -400 to 0 cm) from 2 mm above the bed to the mean water level,
3 min after 3 min of waves for case 2.

usage: okayasu1992.py build <case> regular|random none|flux|mom [nz]
       okayasu1992.py compare <lab.csv> <case> ...      (table)
       okayasu1992.py plot <lab.csv> <out.png> <case>:<label> ...
    lab.csv: x, z, u of Fig. 2 (case, x [cm], z [cm], u [cm/s])
"""
import os
import sys
import numpy as np
import make_case as mc

G = 9.81
D, SLOPE, TOE, XEND = 0.35, 1.0 / 20.0, -7.0, 1.0
ZONE, FLAT = 3.5, 2.0
X0 = TOE - FLAT - ZONE
STATIONS = [-4.0, -3.0, -2.4, -1.8, -1.2, -0.6]
REG = dict(H=0.0785, T=1.20)
RAN = dict(Hs=0.094, T13=1.26, Tp=1.32)   # Hs: input Hm0, see 6.37
ROLLER = {
    "none": "",
    "flux": "\n    rollerFlux        0.9;",
    "mom": "\n    rollerFlux        0.9;\n    rollerMomentum    1;",
}


def depth(x):
    x = np.asarray(x, float)
    return np.where(x < TOE, D, D - (x - TOE) * SLOPE)


def build(case, wave="random", roller="flux", nz=3, dx=0.025, dt=0.005,
          endTime=None, avgStart=None, film=0.005, Cd=0.006, seed=1,
          nFreq=400, writeEvery=None, brk=None, rans=None):
    """brk: the entries of the breaking dictionary in place of the set of
    6.37; rans: arguments of make_case.rans_files (README 6.43)"""
    from stream_function import fenton, foam_entries
    if brk is None:
        brk = ("model       hybrid;\n    alpha       0.6;\n    beta        0.3;\n"
               "    verticalViscosity 0.01;\n    rollerStress      1;"
               + ROLLER[roller])
    fric = f"""
bottomFriction
{{
    Cd          {Cd};
}}
""" if Cd > 0 else ""
    xs, hs, zt = mc.beach_profile([X0, TOE, XEND],
                                  [D, D, D - (XEND - TOE) * SLOPE], film, dx=dx)
    gx = sorted(set([round(x, 3) for x in np.arange(-9.0, 0.51, 0.5)]
                    + STATIONS + [-5.0, -3.5, -2.7, -2.1, -1.5, -0.9, -0.3]))
    gtxt = "\n".join(f"    G{i:03d}    ({x:g} {dx / 2:g} 0);"
                     for i, x in enumerate(gx))
    if wave == "regular":
        sol = fenton(REG["H"], REG["T"], D, N=24)
        w = foam_entries(sol, indent="        ")
        ramp = 2 * REG["T"]
        endTime = endTime or 60.0
        avgStart = 30.0 if avgStart is None else avgStart
    else:
        w = (f"        theory      irregular;\n"
             f"        Hs          {RAN['Hs']:g};\n"
             f"        Tp          {RAN['Tp']:g};\n"
             f"        gamma       1;\n"
             f"        nFrequencies {nFreq};\n"
             f"        seed        {seed};\n"
             f"        depth       {D:g};\n")
        ramp = 10.0
        endTime = endTime or 330.0
        avgStart = 90.0 if avgStart is None else avgStart
    mc.constant_files(case, nh_extra=f"""
gauges
{{
{gtxt}
}}

forcingZones
{{
    inlet
    {{
        type        wave;
        start       ({X0 + ZONE:g} 0 0);
        end         ({X0:g} 0 0);
        sigmaMax    20;
        exponent    2;
{w}        direction   (1 0 0);
        origin      ({X0:g} 0 0);
        rampTime    {ramp:g};
    }}
}}

wettingDrying
{{
    minDepth    {film};
}}
{fric}
breaking
{{
    {brk}
}}

averaging
{{
    timeStart   {avgStart:g};
}}
""")
    nsteps = int(round(endTime / dt))
    mc.system_files(case, endTime=endTime, deltaT=dt,
                    writeInterval=writeEvery or nsteps, nCorr=3, nNonOrth=1,
                    pTol=1e-10, conv="Gauss limitedLinearV 1")
    mc.blockmesh_profile(case, xs, hs, dx, dx, nz, ztop=zt)
    mc.common_fields(case)
    if rans is not None:
        mc.rans_files(case, **rans)
    mc.allrun(case, """
runApplication blockMesh
runApplication NHFOAM
""")
    with open(os.path.join(case, "params.txt"), "w") as f:
        f.write(f"wave {wave}\nroller {roller}\nnz {nz}\ndx {dx}\n"
                f"avgStart {avgStart:g}\nendTime {endTime:g}\n")
    return gx


def lab(path, case):
    rows = [l.split(",") for l in open(path)
            if l.strip() and not l.startswith("#") and not l.startswith("case")]
    d = np.array(rows, float)
    m = d[:, 0] == case
    return d[m, 1] / 100, d[m, 2] / 100, d[m, 3] / 100


def model_profiles(case):
    """{x: (z, u)} of the time-mean velocity at the stations, z from the
    mean depth (sigma of the mean surface), as in 6.34"""
    import longshore as ls
    t = ls.latest_time(case)
    C = ls.cell_centres(case, t)
    Um = ls._read_field(os.path.join(case, t, "UMean"))
    em = ls._read_field(os.path.join(case, t, "etaMean"))
    e = ls._read_field(os.path.join(case, t, "eta"))
    xr = np.round(C[:, 0], 6)
    xs = np.unique(xr)
    out = {}
    for xst in STATIONS:
        x = xs[np.argmin(abs(xs - xst))]
        m = np.where(xr == x)[0]
        m = m[np.argsort(C[m, 2])]
        zb = -float(depth(x))
        sig = (C[m, 2] - zb) / (e[m[0]] - zb)
        z = zb + sig * (em[m[0]] - zb)
        out[xst] = (z, Um[m, 0], em[m[0]], zb)
    return out


def gauges(case):
    f = os.path.join(case, "postProcessing", "gauges")
    xs, ts, es = None, [], []
    for s in sorted(os.listdir(f), key=float):
        for name in ("eta.dat", "eta.dat.gz"):
            p = os.path.join(f, s, name)
            if os.path.exists(p):
                break
        if xs is None:
            import gzip
            op = gzip.open if p.endswith(".gz") else open
            with op(p, "rt") as fh:
                xs = np.array([float(l.split("(")[1].split()[0])
                               for l in fh if l.startswith("# G")])
        d = np.loadtxt(p, comments="#")
        ts.append(d[:, 0]); es.append(d[:, 1:])
    t = np.concatenate(ts); e = np.concatenate(es)
    t, k = np.unique(t, return_index=True)
    return xs, t, e[k]


def heights(case, t0):
    """x, H_rms (zero-down crossing), H_1/3 and mean level after t0"""
    x, t, e = gauges(case)
    m = t >= t0
    Hr, H3, em = [], [], []
    for j in range(len(x)):
        s = e[m, j] - e[m, j].mean()
        i = np.where((s[:-1] > 0) & (s[1:] <= 0))[0]
        H = np.array([np.ptp(s[i[k]:i[k + 1] + 1]) for k in range(len(i) - 1)])
        if len(H) < 3:
            Hr.append(np.nan); H3.append(np.nan); em.append(np.nan); continue
        Hs = np.sort(H)[::-1]
        Hr.append(np.sqrt(np.mean(H ** 2)))
        H3.append(Hs[:max(1, len(H) // 3)].mean())
        em.append(e[m, j].mean())
    return x, np.array(Hr), np.array(H3), np.array(em)


def compare(labpath, cases):
    """ratio of the model's mean velocity at the measured points to the
    measured mean, and rms difference (cm/s), per station"""
    rows = []
    for case in cases:
        p = open(os.path.join(case, "params.txt")).read().split()
        kind = 1 if p[p.index("wave") + 1] == "regular" else 2
        xl, zl, ul = lab(labpath, kind)
        P = model_profiles(case)
        s = f"{os.path.basename(case.rstrip('/')):14s}"
        rr, ee, al, am = [], [], [], []
        for xst in STATIONS:
            m = np.isclose(xl, xst)
            z, u, em, zb = P[xst]
            um = np.interp(zl[m], z, u)
            r = um.mean() / ul[m].mean()
            er = np.sqrt(np.mean((um - ul[m]) ** 2))
            rr.append(r); ee.append(er); al.extend(ul[m]); am.extend(um)
            s += f" {xst * 100:+.0f}:{r:4.2f}/{100 * er:.1f}"
        al, am = np.array(al), np.array(am)
        s += (f" | all: ratio {am.mean() / al.mean():.2f}"
              f" rms {100 * np.sqrt(np.mean((am - al) ** 2)):.2f} cm/s")
        print(s)
        rows.append((case, rr, ee))
    return rows


def plot(labpath, out, specs):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    runs = [s.split(":", 1) for s in specs]
    kinds = sorted(set(1 if "regular" in open(os.path.join(c, "params.txt")).read()
                       else 2 for c, _ in runs))
    fig, axs = plt.subplots(len(kinds), 1, figsize=(6.8, 3.0 * len(kinds)),
                            sharex=True, squeeze=False)
    sc = 3.0          # 1 m/s drawn as 3 m of x
    cols = ["#1f5fa8", "#e67e22", "#2e8b57", "#8e44ad"]
    for ax, kind in zip(axs[:, 0], kinds):
        xl, zl, ul = lab(labpath, kind)
        xb = np.linspace(-4.6, 0.2, 50)
        ax.fill_between(xb, -depth(xb), -0.22, color="0.85", lw=0)
        ax.plot(xb, -depth(xb), "k", lw=0.8)
        ax.axhline(0, color="0.5", lw=0.5)
        for xst in STATIONS:
            ax.plot([xst, xst], [-depth(xst), 0.01], color="0.6", lw=0.5)
            m = np.isclose(xl, xst)
            ax.plot(xst + sc * ul[m], zl[m], "o", ms=2.8, mfc="none",
                    color="#c0392b", label="measured" if xst == STATIONS[0] else None)
        k = 0
        for c, label in runs:
            kc = 1 if "regular" in open(os.path.join(c, "params.txt")).read() else 2
            if kc != kind:
                continue
            P = model_profiles(c)
            for xst in STATIONS:
                z, u, em, zb = P[xst]
                ax.plot(xst + sc * u, z, "-", marker=".", ms=3, color=cols[k % 4], lw=1.0,
                        label=label if xst == STATIONS[0] else None)
            k += 1
        ax.plot([-3.3, -3.3 - sc * 0.1], [-0.195, -0.195], "k", lw=1)
        ax.text(-3.3 - sc * 0.05, -0.19, "10 cm/s", ha="center", va="bottom", fontsize=7)
        ax.set_ylim(-0.21, 0.03)
        ax.set_ylabel("$z$ [m]")
        ax.set_title("regular waves (case 1)" if kind == 1 else "random waves (case 2)",
                     fontsize=9)
        ax.legend(fontsize=7, loc="lower right", ncol=2, frameon=True,
                  facecolor="white", edgecolor="none", framealpha=0.9)
    axs[-1, 0].set_xlabel("$x$ [m] (shoreline at 0)")
    axs[-1, 0].set_xlim(-4.6, 0.25)
    fig.tight_layout()
    save(fig, out)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "build":
        nz = int(sys.argv[5]) if len(sys.argv) > 5 else 3
        build(sys.argv[2], wave=sys.argv[3], roller=sys.argv[4], nz=nz)
    elif cmd == "compare":
        compare(sys.argv[2], sys.argv[3:])
    elif cmd == "plot":
        plot(sys.argv[2], sys.argv[3], sys.argv[4:])
    else:
        sys.exit(__doc__)
