#!/usr/bin/env python3
"""One-way nesting: NHFOAM driven by boundary records of a larger model.

mk      Irregular waves on a 1:20 slope (Mase & Kirby 1992, run 2).
        FUNWAVE-TVD runs the whole flume (its benchmark car_mase_kirby);
        its station record of eta and u at the depth of 0.35 m drives
        NHFOAM from there to the shore.  A second run takes the measured
        elevation at that gauge.  Lab records: FUNWAVE-TVD repository.
hilo    Tsunami currents in Hilo Harbor (2011 Tohoku-oki; NTHMP current
        benchmark 2): FUNWAVE-TVD station records of eta, u and v along
        the north and east boundaries (NHWAVE repository) drive NHFOAM.

usage: nesting.py mk <dir> [funwave|lab]      build and run
       nesting.py mkcheck <dir> [out.png]
       nesting.py hilo <case> [coarsen]       build and run
       nesting.py hilocheck <case> [out.png]
"""
import os, sys, math, re, subprocess
import numpy as np
import make_case as mc

G = 9.81
FW = "/home/claude/ext/FUNWAVE-TVD_tree/benchmarks/car_mase_kirby"
FW_RUN = "/home/claude/runs_nest/funwave/out"
NW = "/home/claude/ext/NHWAVE_tree/examples/current_benchmarks/Hilo_harbor"

# Mase & Kirby (1992), run 2: depth 0.47 m, slope 1:20 from x = 10 m
MK = dict(h0=0.47, xs=10.0, slope=0.05, Tp=1.0, dx_fw=0.04,
          idx=(250, 313, 338, 363, 388, 400, 413, 425, 438, 450, 463, 475),
          lab=("470", "350", "300", "250", "200", "175", "150", "125", "100", "075", "050", "025"),
          nest=1, dt_lab=0.05)


def table(path, t, v):
    with open(path, "w") as f:
        f.write("(\n" + "".join(f"({a:.6f} {b:.8g})\n" for a, b in zip(t, v)) + ")\n")


def wavenumber(om, h):
    k = om * om / G
    for _ in range(200):
        k = om * om / (G * math.tanh(k * h))
    return k


def mk_station(i):
    d = np.loadtxt(os.path.join(FW_RUN, f"sta_{i + 1:04d}"))
    n = int(np.argmax(np.diff(d[:, 0]) <= 0)) or len(d)
    return d[:n]


def mk_lab(i):
    v = np.loadtxt(os.path.join(FW, "postprocessing", f"r2d{MK['lab'][i]}.dat")) / 100
    return np.arange(len(v)) * MK["dt_lab"], v - v.mean()


def mk_x(i):
    return (MK["idx"][i] - 1) * MK["dx_fw"]


def mk(case, source="funwave", nz=4, dx=0.02, dt=0.005, endTime=420.0, brk="wave_visc"):
    import swash_flumes as sf
    p = MK
    xn = mk_x(p["nest"])
    hn = p["h0"] - p["slope"] * (xn - p["xs"])
    xe = p["xs"] + (p["h0"] + 0.05) / p["slope"] - xn          # to 5 cm above the still water
    x = np.array([0.0, xe])
    depth = np.array([hn, hn - p["slope"] * xe])
    k = wavenumber(2 * math.pi / p["Tp"], hn)
    os.makedirs(os.path.join(case, "constant"), exist_ok=True)
    if source == "funwave":
        d = mk_station(p["nest"])
        table(os.path.join(case, "constant/nest_eta.dat"), d[:, 0], d[:, 1])
        table(os.path.join(case, "constant/nest_u.dat"), d[:, 0], d[:, 2])
        wave = f"""theory      timeSeries;
        profilePeriod {p['Tp']:g};
        recordLevel -0.531;
        stations
        (
            {{
                position (0 0 0);
                eta {{ type tableFile; file "$FOAM_CASE/constant/nest_eta.dat"; }}
                u   {{ type tableFile; file "$FOAM_CASE/constant/nest_u.dat"; }}
            }}
        );"""
    else:
        t, v = mk_lab(p["nest"])
        table(os.path.join(case, "constant/nest_eta.dat"), t, v)
        wave = f"""theory      timeSeries;
        profilePeriod {p['Tp']:g};
        celerity    {2 * math.pi / p['Tp'] / k:.6g};
        eta {{ type tableFile; file "$FOAM_CASE/constant/nest_eta.dat"; }}"""
    st = [mk_x(i) - xn for i in range(p["nest"] + 1, len(p["idx"]))]
    sf.flume(case, x, depth, wave, hn, nz=nz, dx=dx, dt=dt, endTime=endTime, tStat=40.0, brk=brk,
             stations=st, gauge_dx=1.0, layerAverage=False, meta=f"test mk\nsource {source}\n")
    for f in ("log.NHFOAM", "log.blockMesh"):
        if os.path.exists(os.path.join(case, f)):
            os.remove(os.path.join(case, f))
    subprocess.run([os.path.join(case, "Allrun")], check=True)


def stats(v):
    """Hm0, skewness and asymmetry (Hilbert transform)."""
    v = v - v.mean()
    n = len(v)
    F = np.fft.fft(v)
    h = np.zeros(n)
    h[0] = 1
    h[1:(n + 1) // 2] = 2
    if n % 2 == 0:
        h[n // 2] = 1
    im = np.imag(np.fft.ifft(F * h))
    s3 = (v ** 2).mean() ** 1.5
    return 4 * v.std(), (v ** 3).mean() / s3, -(im ** 3).mean() / s3


def mk_gauges(case):
    f = os.path.join(case, "postProcessing/gauges/0/eta.dat")
    d = np.loadtxt(f, comments="#", ndmin=2)
    xs = np.array([float(m.group(1)) for m in re.finditer(r"^# \S+ \(([-0-9.e+]+) ", open(f).read(), re.M)])
    return d[:, 0], d[:, 1:], xs


def mk_check(root, t0=60.0, t1=400.0):
    p = MK
    xn = mk_x(p["nest"])
    tt = np.arange(t0, t1, 0.05)
    out = dict(depth=[], lab=[], fw=[], t=tt, series={})
    runs = {n: mk_gauges(os.path.join(root, n)) for n in ("funwave", "labrun")
            if os.path.exists(os.path.join(root, n, "postProcessing"))}
    for n in runs:
        out[n] = []
    for i in range(p["nest"] + 1, len(p["idx"])):
        x = mk_x(i)
        out["depth"].append(p["h0"] - p["slope"] * (x - p["xs"]))
        tl, vl = mk_lab(i)
        lab = np.interp(tt, tl, vl)
        d = mk_station(i)
        fw = np.interp(tt, d[:, 0], d[:, 1])
        out["lab"].append(stats(lab))
        out["fw"].append(stats(fw))
        ser = dict(lab=lab, fw=fw)
        for n, (t, E, xs) in runs.items():
            j = int(np.argmin(abs(xs - (x - xn))))
            v = np.interp(tt, t, E[:, j])
            out[n].append(stats(v))
            ser[n] = v - v.mean()
        out["series"][i] = ser
    return out


def mk_plot(root, out):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    o = mk_check(root)
    ids = sorted(o["series"])
    d = np.array(o["depth"]) * 100
    sty = dict(lab=("ko", "measured"), fw=("C0--", "FUNWAVE-TVD"), funwave=("C3-", "NHFOAM, nested in FUNWAVE-TVD"),
               labrun=("C2-", "NHFOAM, measured record"))
    fig = plt.figure(figsize=(12.6, 6.4))
    gs = fig.add_gridspec(2, 3)
    for q, lab_ in enumerate(("$H_{m0}$ [cm]", "skewness", "asymmetry")):
        a = fig.add_subplot(gs[0, q])
        for n, (st, name) in sty.items():
            if n in o["series"][ids[0]]:
                v = [stats(o["series"][i][n])[q] * (100 if q == 0 else 1) for i in ids]
                a.plot(d, v, st, mfc="none", ms=5, lw=1.2, label=name)
        a.invert_xaxis(); a.set_xlabel("still-water depth [cm]"); a.set_ylabel(lab_)
        a.set_title(f"({'abc'[q]})", loc="left")
        if q == 0:
            a.legend(fontsize=8, loc="lower left")
    tt = o["t"]
    m = (tt >= 200) & (tt <= 220)
    for q, i in enumerate((ids[2], ids[6])):
        a = fig.add_subplot(gs[1, :2] if q == 0 else gs[1, 2])
        mm = m if q == 0 else (tt >= 200) & (tt <= 208)
        for n, (st, name) in sty.items():
            if n in o["series"][i]:
                a.plot(tt[mm], o["series"][i][n][mm] * 100, st if n != "lab" else "k-", lw=0.9, ms=2)
        a.set_xlabel("time [s]"); a.set_ylabel(r"$\eta$ [cm]")
        a.set_title(f"({'de'[q]}) depth {o['depth'][ids.index(i)] * 100:.1f} cm", loc="left")
    fig.tight_layout()
    save(fig, out)


def synthetic(case, h=0.3, a=0.005, T=4.0, L=12.0, dx=0.05, nz=2, endTime=24.0):
    """A long wave made from records of eta and u at two stations (the same
    record at both): a short check of the station input."""
    t = np.arange(0, endTime + 1, 0.05)
    e = a * np.sin(2 * math.pi * t / T) * np.minimum(t / T, 1.0)
    os.makedirs(os.path.join(case, "constant"), exist_ok=True)
    table(os.path.join(case, "constant/nest_eta.dat"), t, e)
    table(os.path.join(case, "constant/nest_u.dat"), t, e * math.sqrt(G / h))
    rec = 'eta { type tableFile; file "$FOAM_CASE/constant/nest_eta.dat"; }\n' \
          '                u   { type tableFile; file "$FOAM_CASE/constant/nest_u.dat"; }'
    wave = f"""theory      timeSeries;
        depth       {h:g};
        direction   (1 0 0);
        stations
        (
            {{ position (0 0 0); {rec} }}
            {{ position (0 1 0); {rec} }}
        );"""
    gtxt = "\n".join(f"    G{i}    ({x:g} {dx/2:g} 0);" for i, x in enumerate((1.0, 3.0, 5.0, 7.0)))
    mc.constant_files(case, nh_extra=f"""
gaugeVelocity   yes;

gauges
{{
{gtxt}
}}

forcingZones
{{
    outlet
    {{
        type        sponge;
        start       ({L - 4:g} 0 0);
        end         ({L:g} 0 0);
        sigmaMax    20;
        exponent    2;
    }}
}}
""")
    mc.system_files(case, endTime=endTime, deltaT=0.02, writeInterval=int(round(endTime / 0.02)), libs=True)
    mc.blockmesh_flat(case, L, h, dx, int(round(L / dx)), nz)
    mc.common_fields(case)
    mc.set_patch(case, "U", "left", mc.wave_bc("left", wave, absorb=True))
    mc.allrun(case, "runApplication blockMesh\nrunApplication NHFOAM\n")


# ---------------------------------------------------------------- Hilo
HILO = dict(t0=24842.79, DX=19.968362836339285, DY=19.852798617892855, nE=280, nN=336,
            gauges=("CP", "TG", "ADCP1", "ADCP2"), Cd=0.006, film=0.2)


def hilo_depth(coarsen):
    d = np.loadtxt(os.path.join(NW, "input/G4/depth.txt"))               # [y, x], positive down
    ny, nx = d.shape
    ny, nx = ny // coarsen * coarsen, nx // coarsen * coarsen
    d = d[:ny, :nx].reshape(ny // coarsen, coarsen, nx // coarsen, coarsen).mean(axis=(1, 3))
    return d, HILO["DX"] * coarsen, HILO["DY"] * coarsen


def hilo(case, coarsen=2, nz=2, dt=1.0, endTime=12000.0, nproc=2):
    import ma2012
    p = HILO
    d, dx, dy = hilo_depth(coarsen)
    ny, nx = d.shape
    LX, LY, D = nx * dx, ny * dy, float(d.max())
    film = p["film"]
    mc.write(case, "system/blockMeshDict", "dictionary", f"""
convertToMeters 1;
vertices
(
    (0 0 {-D}) ({LX} 0 {-D}) ({LX} {LY} {-D}) (0 {LY} {-D})
    (0 0 0) ({LX} 0 0) ({LX} {LY} 0) (0 {LY} 0)
);
blocks ( hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) simpleGrading (1 1 1) );
edges ();
boundary
(
    surface {{ type patch; faces ((4 5 6 7)); }}
    bottom  {{ type wall;  faces ((0 3 2 1)); }}
    left    {{ type wall;  faces ((0 4 7 3)); }}
    right   {{ type patch; faces ((1 2 6 5)); }}
    south   {{ type wall;  faces ((0 1 5 4)); }}
    north   {{ type patch; faces ((3 7 6 2)); }}
);
mergePatchPairs ();
""")
    st = np.loadtxt(os.path.join(NW, "input/G4/stat.txt"))
    gtxt = "\n".join(f"    {n}    ({x:.3f} {y:.3f} 0);" for n, (x, y, _) in zip(p["gauges"], st))
    mc.constant_files(case, nh_extra=f"""
wettingDrying
{{
    minDepth    {film:g};
}}

bottomFriction
{{
    Cd          {p['Cd']:g};
}}

gaugeVelocity   yes;

gauges
{{
{gtxt}
}}
""")
    mc.system_files(case, endTime=endTime, deltaT=dt, writeInterval=int(round(3000 / dt)), nCorr=2,
                    nNonOrth=1, pTol=1e-8, libs=True, conv="Gauss limitedLinearV 1")
    walls = ("left", "right", "south", "north")
    mc.common_fields(case, walls=walls, empty=False)
    mc.les_files(case, patches={n: "zeroGradient" for n in ("surface", "bottom") + walls})

    # boundary records: stations 1..280 along the east boundary (south to
    # north), 281..616 along the north boundary (west to east)
    os.makedirs(os.path.join(case, "constant/nest"), exist_ok=True)

    def stations(first, count, pos):
        txt = []
        for j in range(coarsen // 2, count, coarsen):
            r = np.loadtxt(os.path.join(NW, "generate_nesting/G3stationso_funwaveoutput", f"sta_{first + j + 1:04d}"))
            r[np.abs(r) < 1e-30] = 0.0
            t = r[:, 0] - p["t0"]
            names = {}
            for q, col in (("eta", 1), ("u", 2), ("v", 3)):
                names[q] = f"constant/nest/s{first + j + 1:04d}_{q}.dat"
                table(os.path.join(case, names[q]), t, r[:, col])
            x, y = pos(j)
            txt.append(f"""            {{
                position ({x:.3f} {y:.3f} 0);
                eta {{ type tableFile; file "$FOAM_CASE/{names['eta']}"; }}
                u   {{ type tableFile; file "$FOAM_CASE/{names['u']}"; }}
                v   {{ type tableFile; file "$FOAM_CASE/{names['v']}"; }}
            }}""")
        return "\n".join(txt)

    def bc(patch, direction, sts):
        return f"""    {patch}
    {{
        type            nhWaveVelocity;
        activeAbsorption yes;
        localDepth      yes;
        dryDepth        {2 * film:g};
        wave
        {{
            theory      timeSeries;
            depth       20;
            direction   {direction};
            verticalVelocity no;
            stations
            (
{sts}
            );
        }}
        value           uniform (0 0 0);
    }}
"""
    mc.set_patch(case, "U", "right", bc("right", "(-1 0 0)",
                                        stations(0, p["nE"], lambda j: (LX, (j + 0.5) * p["DY"]))))
    mc.set_patch(case, "U", "north", bc("north", "(0 -1 0)",
                                        stations(p["nE"], p["nN"], lambda j: ((j + 0.5) * p["DX"], LY))))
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
        mc.allrun(case, "runApplication decomposePar\nrunParallel NHFOAM\n")
    else:
        mc.allrun(case, "runApplication NHFOAM\n")

    # mesh: flat box, then the points onto the bed (land: the film)
    subprocess.run(["blockMesh", "-case", case], check=True, stdout=open(os.path.join(case, "log.blockMesh"), "w"))
    xc = (np.arange(nx) + 0.5) * dx
    yc = (np.arange(ny) + 0.5) * dy

    def bed(x, y):                                       # bilinear from the cell centres
        fx = np.clip((x - xc[0]) / dx, 0, nx - 1 - 1e-9)
        fy = np.clip((y - yc[0]) / dy, 0, ny - 1 - 1e-9)
        i, j = fx.astype(int), fy.astype(int)
        a, b = fx - i, fy - j
        z = -d
        return ((1 - a) * (1 - b) * z[j, i] + a * (1 - b) * z[j, i + 1]
                + (1 - a) * b * z[j + 1, i] + a * b * z[j + 1, i + 1])

    pf = os.path.join(case, "constant/polyMesh/points")
    txt = open(pf).read()
    head, rest = txt.split("(", 1)
    body, tail = rest.rsplit(")", 1)
    P = np.array(re.findall(r"\(([-0-9.eE+]+) ([-0-9.eE+]+) ([-0-9.eE+]+)\)", body), float)
    zb = bed(P[:, 0], P[:, 1])
    ztop = np.maximum(0.0, zb + film)
    P[:, 2] = zb + (P[:, 2] + D) / D * (ztop - zb)
    with open(pf, "w") as f:
        f.write(head + "(\n")
        f.writelines(f"({a:.10g} {b:.10g} {c:.10g})\n" for a, b, c in P)
        f.write(")" + tail)
    xi, yj = np.arange(nx + 1) * dx, np.arange(ny + 1) * dy
    XP, YP = np.meshgrid(xi, yj)
    zp = bed(XP.ravel(), YP.ravel()).reshape(XP.shape)
    zbc = 0.25 * (zp[:-1, :-1] + zp[:-1, 1:] + zp[1:, :-1] + zp[1:, 1:])
    eta = np.where(0.0 - zbc > film, 0.0, -1000.0)
    ma2012._set_internal(os.path.join(case, "0", "eta"), ma2012._foam_list(np.tile(eta.ravel(), nz)))
    np.savez(os.path.join(case, "grid.npz"), dx=dx, dy=dy, zbc=zbc)
    for f in ("log.NHFOAM", "log.decomposePar"):
        if os.path.exists(os.path.join(case, f)):
            os.remove(os.path.join(case, f))
    subprocess.run([os.path.join(case, "Allrun")], check=True)


def hilo_records(case):
    """Model records in hours after the earthquake: eta and the speed of
    the depth-averaged velocity at the four gauges."""
    g = os.path.join(case, "postProcessing/gauges/0")
    e = np.loadtxt(os.path.join(g, "eta.dat"), comments="#", ndmin=2)
    u = np.loadtxt(os.path.join(g, "U.dat"), comments="#", ndmin=2)
    th = (e[:, 0] + HILO["t0"]) / 3600
    U = u[:, 1:].reshape(len(u), -1, 6)
    return th, e[:, 1:], np.hypot(U[:, :, 0], U[:, :, 1])


def hilo_data():
    """Field data and FUNWAVE-TVD results (hours after the earthquake), with
    the time shift of the NHWAVE benchmark scripts for the models."""
    T = os.path.join(NW, "time_solution")
    out = {}
    cp = np.loadtxt(os.path.join(T, "CP_field.dat"))
    out["CP"] = (cp[:, 0] / 60 - 0.54, cp[:, 1] + 0.13)
    tg = np.loadtxt(os.path.join(T, "TG_field.txt"))
    out["TG"] = (tg[:, 0] / 3600, tg[:, 1])
    for n in ("ADCP1", "ADCP2"):
        a = np.loadtxt(os.path.join(T, f"{n}_field.txt"))
        out[n] = (a[:, 0], np.hypot(a[:, 1], a[:, 2]) / 100)
    fw = {}
    for n in ("CP", "TG", "ADCP1", "ADCP2"):
        a = np.loadtxt(os.path.join(T, f"{n}_funwave"))
        a[np.abs(a) < 1e-30] = 0
        fw[n] = (a[:, 0] / 3600, a[:, 1], np.hypot(a[:, 2], a[:, 3]))
    return out, fw


def hilo_check(case, out=None, shift=0.12, window=(7.6, 10.1)):
    """Numbers and figure: field data, FUNWAVE-TVD (the parent model, on its
    own grid) and NHFOAM.  As in the NHWAVE benchmark scripts both models
    are shifted by 0.12 h and the control-point record by the same."""
    th, eta, spd = hilo_records(case)
    field, fw = hilo_data()
    field["CP"] = (field["CP"][0] + shift, field["CP"][1])
    tt = np.arange(window[0], min(window[1], th[-1] + shift), 1 / 360)
    rows = []
    series = {}
    for k, n in enumerate(HILO["gauges"]):
        isEta = n in ("CP", "TG")
        m = eta[:, k] if isEta else spd[:, k]
        f = fw[n][1] if isEta else fw[n][2]
        mod = np.interp(tt, th + shift, m)
        par = np.interp(tt, fw[n][0] + shift, f)
        obs = np.interp(tt, field[n][0], field[n][1])
        series[n] = (tt, obs, par, mod, isEta)
        rms = lambda a, b: float(np.sqrt(np.mean((a - b) ** 2)))
        rows.append((n, np.abs(obs).max(), np.abs(par).max(), np.abs(mod).max(), rms(mod, par), rms(mod, obs),
                     rms(par, obs), np.corrcoef(mod, par)[0, 1], np.corrcoef(mod, obs)[0, 1],
                     np.corrcoef(par, obs)[0, 1]))
    print("gauge  max: field, FUNWAVE, NHFOAM | rms NHFOAM-FUNWAVE, NHFOAM-field, FUNWAVE-field | corr same order")
    for r in rows:
        print(f"{r[0]:6s} {r[1]:.3f} {r[2]:.3f} {r[3]:.3f} | {r[4]:.3f} {r[5]:.3f} {r[6]:.3f} | {r[7]:.3f} {r[8]:.3f} {r[9]:.3f}")
    if out:
        from latex_style import use_latex, save
        use_latex()
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(4, 1, figsize=(10, 8.4), sharex=True)
        lab = dict(CP=r"$\eta$ at the control point [m]", TG=r"$\eta$ at the tide gauge [m]",
                   ADCP1="speed at ADCP 1 [m/s]", ADCP2="speed at ADCP 2 [m/s]")
        for a, n in zip(ax, HILO["gauges"]):
            t, obs, par, mod, isEta = series[n]
            fo = field[n]
            mm = (fo[0] >= window[0]) & (fo[0] <= window[1])
            a.plot(fo[0][mm], fo[1][mm], "ko", ms=2.5, mfc="none", label="field data")
            a.plot(t, par, "C0--", lw=1, label="FUNWAVE-TVD")
            a.plot(t, mod, "C3-", lw=1.2, label="NHFOAM, nested")
            a.set_ylabel(lab[n], fontsize=10)
        ax[0].legend(ncol=3, fontsize=9, loc="upper left")
        ax[-1].set_xlabel("time after the earthquake [h]")
        fig.tight_layout()
        save(fig, out)
    return rows


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "mk":
        for s in sys.argv[3:] or ["funwave", "lab"]:
            mk(os.path.join(sys.argv[2], "labrun" if s == "lab" else s), s)
    elif cmd == "mkcheck":
        o = mk_check(sys.argv[2])
        print("depth   Hm0 [cm]: lab, FUNWAVE, NHFOAM<-FUNWAVE, NHFOAM<-lab | skewness | asymmetry | correlations")
        for j, i in enumerate(sorted(o["series"])):
            s = o["series"][i]
            row = f"{o['depth'][j]*100:5.1f}"
            for q in range(3):
                vals = [stats(s[n])[q] * (100 if q == 0 else 1) for n in ("lab", "fw", "funwave", "labrun") if n in s]
                row += "  |" + " ".join(f"{v:6.2f}" for v in vals)
            if "funwave" in s:
                row += f"  | nest-FUNWAVE {np.corrcoef(s['funwave'], s['fw'])[0,1]:.3f} nest-lab {np.corrcoef(s['funwave'], s['lab'])[0,1]:.3f} FUNWAVE-lab {np.corrcoef(s['fw'], s['lab'])[0,1]:.3f}"
            if "labrun" in s:
                row += f" labrun-lab {np.corrcoef(s['labrun'], s['lab'])[0,1]:.3f}"
            print(row)
        if len(sys.argv) > 3:
            mk_plot(sys.argv[2], sys.argv[3])
    elif cmd == "hilo":
        hilo(sys.argv[2], coarsen=int(sys.argv[3]) if len(sys.argv) > 3 else 2)
    elif cmd == "hilocheck":
        hilo_check(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
