#!/usr/bin/env python3
"""Waves on a current and a steady current through the boundaries.

shoal   Regular waves on a following or opposing current that strengthens
        over a slope (discharge q per unit width): wavelength against the
        Doppler-shifted dispersion relation and amplitude against the
        conservation of wave action.
island  Steady current past a submerged conical island (Lloyd & Stansby
        1997, case SB4_02; NTHMP current benchmark 1): velocity records in
        the wake against the measurements distributed with NHWAVE.

usage: wave_current.py build <dir> [names]     write and run the cases
       wave_current.py check <dir> [out.png]   numbers and figure (shoal)
       wave_current.py island <case> <data dir> [out.png]
"""
import os, sys, math, re, subprocess
import numpy as np
import make_case as mc

G = 9.81
SHOAL = dict(h1=0.5, h2=0.25, x1=8.0, x2=14.0, L=30.0, sponge=6.0, T=1.2, H=0.02,
             dx=0.02, Nz=10, dt=0.01, endTime=90.0, ramp=15.0)
QS = {"opp075": -0.075, "opp05": -0.05, "none": 0.0, "fol05": 0.05, "fol075": 0.075}


# ------------------------------------------------------------------ theory
def wavenumber(om, h, U=0.0):
    """(om - k U)^2 = g k tanh(k h); None if blocked."""
    k = om * om / G
    for _ in range(100):
        k = om * om / (G * math.tanh(k * h))
    for _ in range(200):
        th = math.tanh(k * h)
        sig = math.sqrt(G * k * th)
        cg = 0.5 * G * (th + k * h * (1 - th * th)) / sig
        dF = -(U + cg)
        if dF >= 0:
            return None
        dk = -(om - k * U - sig) / dF
        k += dk
        if k <= 0:
            return None
        if abs(dk) < 1e-13 * k:
            return k
    return None


def action(om, h, U):
    """k, intrinsic frequency and absolute group velocity."""
    k = wavenumber(om, h, U)
    sig = om - k * U
    th = math.tanh(k * h)
    cg = 0.5 * G * (th + k * h * (1 - th * th)) / sig
    return k, sig, cg + U


def amplitude_ratio(om, h1, U1, h2, U2):
    """a2/a1 from a^2 (cg + U)/sigma = constant."""
    k1, s1, c1 = action(om, h1, U1)
    k2, s2, c2 = action(om, h2, U2)
    return math.sqrt(c1 / s1 * s2 / c2)


# ------------------------------------------------------------------- cases
def cur_bc(patch, h, U, ramp, wave="", mean=0.0, celerity="shallow"):
    """Boundary with a current (and waves): nhWaveVelocity."""
    wv = wave or "theory      linear;\nwaveHeight  0;\nwavePeriod  1;"
    ml = f"        meanLevelTime   {mean:g};\n" if mean else ""
    body = "\n".join("            " + l.strip() for l in wv.strip().splitlines())
    return f"""    {patch}
    {{
        type            nhWaveVelocity;
        activeAbsorption yes;
        absorptionCelerity {celerity};
{ml}        wave
        {{
{body}
            depth       {h:g};
            direction   (1 0 0);
            rampTime    {ramp:g};
            current     ({U:.10g} 0 0);
            currentRampTime {ramp:g};
        }}
        value           uniform (0 0 0);
    }}
"""


def shoal(case, q, p=SHOAL):
    h1, h2, L, dx = p["h1"], p["h2"], p["L"], p["dx"]
    g1 = [round(3 + 0.1 * i, 3) for i in range(41)]
    g2 = [round(16 + 0.1 * i, 3) for i in range(61)]
    gtxt = "\n".join(f"    G{i:03d}    ({x:g} {dx/2:g} 0);" for i, x in enumerate(g1 + g2))
    mc.constant_files(case, nh_extra=f"""
gauges
{{
{gtxt}
}}

forcingZones
{{
    outlet
    {{
        type        sponge;
        start       ({L - p['sponge']:g} 0 0);
        end         ({L:g} 0 0);
        sigmaMax    20;
        exponent    2;
        current     ({q / h2:.10g} 0 0);
    }}
}}
""")
    mc.system_files(case, endTime=p["endTime"], deltaT=p["dt"], writeInterval=int(round(p["endTime"] / p["dt"])),
                    nCorr=3, pTol=1e-10, libs=True)
    mc.blockmesh_profile(case, [0, p["x1"], p["x2"], L], [h1, h1, h2, h2], dx, dx, p["Nz"])
    mc.common_fields(case)
    wave = f"theory      linear;\nwaveHeight  {p['H']:g};\nwavePeriod  {p['T']:g};"
    mc.set_patch(case, "U", "left", cur_bc("left", h1, q / h1, p["ramp"], wave, mean=10.0, celerity="wave"))
    mc.set_patch(case, "U", "right", cur_bc("right", h2, q / h2, p["ramp"]))
    mc.allrun(case, """
    runApplication blockMesh
    runApplication NHFOAM
    """)


def gauges(case, name="eta.dat"):
    f = os.path.join(case, "postProcessing/gauges/0", name)
    d = np.loadtxt(f, comments="#", ndmin=2)
    xs = [float(m.group(1)) for m in re.finditer(r"^# \S+ \(([-0-9.e+]+) ", open(f).read(), re.M)]
    return d[:, 0], d[:, 1:], np.array(xs)


def harmonic(t, e, om):
    """Complex amplitude A of e = Re(A exp(-i om t)) and the mean."""
    M = np.column_stack([np.cos(om * t), np.sin(om * t), np.ones_like(t)])
    c, *_ = np.linalg.lstsq(M, e, rcond=None)
    return c[0] + 1j * c[1], c[2]


def shoal_check(case, q, p=SHOAL):
    t, E, x = gauges(case)
    om = 2 * math.pi / p["T"]
    sel = t > p["endTime"] - 20 * p["T"]
    A = np.array([harmonic(t[sel], E[sel, i], om) for i in range(E.shape[1])])
    out = {}
    for name, h, m in (("deep", p["h1"], x < 10), ("shallow", p["h2"], x > 10)):
        xa, a = x[m], A[m, 0]
        mean = float(A[m, 1].real.mean())
        D = h + mean
        U = q / D
        ph = np.unwrap(np.angle(a))
        k = np.polyfit(xa, ph, 1)[0]
        # incident and reflected parts with the theoretical wave numbers
        kt = wavenumber(om, D, U)
        kr = wavenumber(om, D, -U)
        M = np.column_stack([np.exp(1j * kt * xa), np.exp(-1j * kr * xa)])
        c, *_ = np.linalg.lstsq(M, a, rcond=None)
        out[name] = dict(k=k, k_theory=kt, k_still=wavenumber(om, D), a=abs(c[0]), ar=abs(c[1]), mean=mean, D=D, U=U)
    d, s = out["deep"], out["shallow"]
    out["ratio"] = s["a"] / d["a"]
    out["ratio_theory"] = amplitude_ratio(om, d["D"], d["U"], s["D"], s["U"])
    out["setdown_theory"] = -(s["U"] ** 2 - d["U"] ** 2) / (2 * G)
    out["x"], out["amp"] = x, np.abs(A[:, 0])
    return out


# ------------------------------------------------------------------ island
ISL = dict(L=9.75, W=1.52, h=0.054, U=0.115, xo=5.0, base_r=0.375, top_r=0.025, hi=0.049,
           dx=0.03, Nz=3, dt=0.02, endTime=220.0, manning=0.01, ramp=20.0,
           stations=((6.02, 0.76), (6.02, 1.03)))


def island_bed(x, y, p=ISL):
    r = np.hypot(x - p["xo"], y - p["W"] / 2)
    z = np.where(r < p["base_r"], np.minimum(p["hi"], p["hi"] * (1 - (r - p["top_r"]) / (p["base_r"] - p["top_r"]))), 0.0)
    return -p["h"] + z


def island(case, p=ISL, nproc=2, Ck=0.094):
    L, W, h, dx = p["L"], p["W"], p["h"], p["dx"]
    nx, ny, nz = int(round(L / dx)), int(round(W / dx)), p["Nz"]
    mc.write(case, "system/blockMeshDict", "dictionary", f"""
convertToMeters 1;
vertices
(
    (0 0 {-h}) ({L} 0 {-h}) ({L} {W} {-h}) (0 {W} {-h})
    (0 0 0) ({L} 0 0) ({L} {W} 0) (0 {W} 0)
);
blocks ( hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) simpleGrading (1 1 1) );
edges ();
boundary
(
    surface {{ type patch; faces ((4 5 6 7)); }}
    bottom  {{ type wall;  faces ((0 3 2 1)); }}
    left    {{ type patch; faces ((0 4 7 3)); }}
    right   {{ type patch; faces ((1 2 6 5)); }}
    south   {{ type wall;  faces ((0 1 5 4)); }}
    north   {{ type wall;  faces ((3 7 6 2)); }}
);
mergePatchPairs ();
""")
    gtxt = "\n".join(f"    S{i+1}    ({x:g} {y:g} 0);" for i, (x, y) in enumerate(p["stations"]))
    mc.constant_files(case, nh_extra=f"""
bottomFriction
{{
    manning     {p['manning']:g};
}}

gaugeVelocity   yes;

gauges
{{
{gtxt}
}}
""")
    mc.system_files(case, endTime=p["endTime"], deltaT=p["dt"], writeInterval=int(round(20 / p["dt"])), nCorr=3,
                    nNonOrth=1, pTol=1e-10, libs=True, conv="Gauss limitedLinearV 1")
    walls = ("left", "right", "south", "north")
    mc.common_fields(case, walls=walls, empty=False)
    mc.les_files(case, Ck=Ck, patches={n: "zeroGradient" for n in ("surface", "bottom") + walls})
    mc.set_patch(case, "U", "left", cur_bc("left", h, p["U"], p["ramp"], mean=20.0))
    mc.set_patch(case, "U", "right", cur_bc("right", h, p["U"], p["ramp"]))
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
    subprocess.run(["blockMesh", "-case", case], check=True, stdout=open(os.path.join(case, "log.blockMesh"), "w"))
    pf = os.path.join(case, "constant/polyMesh/points")
    txt = open(pf).read()
    head, rest = txt.split("(", 1)
    body, tail = rest.rsplit(")", 1)
    P = np.array(re.findall(r"\(([-0-9.eE+]+) ([-0-9.eE+]+) ([-0-9.eE+]+)\)", body), float)
    zb = island_bed(P[:, 0], P[:, 1], p)
    P[:, 2] = zb + (P[:, 2] + h) / h * (0.0 - zb)
    with open(pf, "w") as f:
        f.write(head + "(\n")
        f.writelines(f"({a:.10g} {b:.10g} {c:.10g})\n" for a, b, c in P)
        f.write(")" + tail)
    # a weak cross-flow behind the island at the start breaks the symmetry
    # of the set-up, so that the wake starts to shed without waiting for
    # round-off
    xc = (np.arange(nx) + 0.5) * L / nx
    yc = (np.arange(ny) + 0.5) * W / ny
    X, Y = np.meshgrid(xc, yc)
    v = p.get("kick", 0.01) * np.exp(-((X - p["xo"] - 0.5) ** 2 + (Y - W / 2) ** 2) / 0.15 ** 2)
    vals = np.tile(v.ravel(), nz)
    body = "\n".join(f"(0 {q:.6g} 0)" for q in vals)
    import ma2012
    ma2012._set_internal(os.path.join(case, "0", "U"), f"nonuniform List<vector>\n{len(vals)}\n(\n{body}\n)")


def island_records(case):
    g = os.path.join(case, "postProcessing/gauges")
    parts = [np.loadtxt(os.path.join(g, t, "U.dat"), comments="#", ndmin=2)
             for t in sorted(os.listdir(g), key=float)]
    for i in range(len(parts) - 1):                        # a restart replaces the rest of the record
        parts[i] = parts[i][parts[i][:, 0] < parts[i + 1][0, 0] - 1e-9]
    d = np.vstack(parts)
    return d[:, 0], d[:, 1:].reshape(len(d), -1, 6)        # time, (station, [um vm ut vt ub vb])


def period_amplitude(t, v):
    """Mean period (upcrossings of the mean) and half the mean range."""
    m = v.mean()
    w = v - m
    up = np.where((w[:-1] < 0) & (w[1:] >= 0))[0]
    if len(up) < 3:
        return float("nan"), float("nan"), m
    tc = t[up] - w[up] * (t[up + 1] - t[up]) / (w[up + 1] - w[up])
    rng = [w[(t >= a) & (t < b)].max() - w[(t >= a) & (t < b)].min() for a, b in zip(tc[:-1], tc[1:])]
    return float(np.diff(tc).mean()), 0.5 * float(np.mean(rng)), m


def plot_shoal(root, out):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    p = SHOAL
    om = 2 * math.pi / p["T"]
    fig, ax = plt.subplots(1, 3, figsize=(12.6, 3.6))
    qs = np.linspace(-0.09, 0.09, 61)
    ax[1].plot(qs / p["h2"], [2 * math.pi / wavenumber(om, p["h2"] - (q / p["h2"]) ** 2 / (2 * G) * 0, q / p["h2"]) for q in qs],
               "k-", lw=1, label="Doppler-shifted dispersion")
    ax[2].plot(qs / p["h2"], [amplitude_ratio(om, p["h1"], q / p["h1"], p["h2"], q / p["h2"]) for q in qs], "k-", lw=1,
               label="wave action")
    cols = dict(opp075="C3", opp05="C1", none="0.3", fol05="C0", fol075="C2")
    for n, q in QS.items():
        c = os.path.join(root, n)
        if not os.path.exists(os.path.join(c, "postProcessing")):
            continue
        r = shoal_check(c, q)
        ax[0].plot(r["x"], r["amp"] * 1e3, ".", ms=3, color=cols[n], label=rf"$U_2 = {q / p['h2']:+.1f}$ m/s")
        ax[1].plot(r["shallow"]["U"], 2 * math.pi / r["shallow"]["k"], "o", color=cols[n], mfc="none")
        ax[2].plot(r["shallow"]["U"], r["ratio"], "o", color=cols[n], mfc="none")
    ax[0].axvspan(p["x1"], p["x2"], color="0.9")
    ax[0].set_xlabel("$x$ [m]"); ax[0].set_ylabel("amplitude [mm]"); ax[0].legend(fontsize=8, ncol=2, loc="upper left")
    ax[0].set_ylim(7.5, 16)
    ax[1].set_xlabel("current on the shelf $U_2$ [m/s]"); ax[1].set_ylabel("wavelength on the shelf [m]"); ax[1].legend(fontsize=9)
    ax[2].set_xlabel("current on the shelf $U_2$ [m/s]"); ax[2].set_ylabel("$a_2/a_1$"); ax[2].legend(fontsize=9)
    for a, l in zip(ax, "abc"):
        a.set_title(f"({l})", loc="left")
    fig.tight_layout()
    save(fig, out)


def plot_island(case, data, out=None, t_start=None):
    """Surface-layer velocity at the two stations against the measurements
    (digitized from Lloyd & Stansby 1997 by the NTHMP benchmark)."""
    t, R = island_records(case)
    lab = {k: np.loadtxt(os.path.join(data, f"SL_{s}_{c}.DAT")) for k, (s, c) in
           dict(u1=("S1", "U"), v1=("S1", "V"), u2=("S2", "U"), v2=("S2", "V")).items()}
    mod = dict(u1=R[:, 0, 2], v1=R[:, 0, 3], u2=R[:, 1, 2], v2=R[:, 1, 3])
    sel = t > t[-1] - 80
    # shift of the model record that fits the measured v at station 1
    o1 = np.argsort(lab["v1"][:, 0])
    tl, vl = lab["v1"][o1, 0], lab["v1"][o1, 1]
    keep = tl < tl[0] + 35                                  # the periods differ: fit the first 35 s
    tl, vl = tl[keep], vl[keep]
    best = (-2, 0)
    for sh in np.arange(t[-1] - 100 - tl[0], t[-1] - tl[-1], 0.05):
        c = np.corrcoef(np.interp(tl + sh, t, mod["v1"]), vl)[0, 1]
        best = max(best, (c, sh))
    sh = best[1]
    print(f"record shift {sh:.2f} s (correlation of v at station 1: {best[0]:.3f})")
    res = {}
    for k in ("u1", "v1", "u2", "v2"):
        a = lab[k]
        o = np.argsort(a[:, 0])
        tt = np.arange(a[o, 0][0], a[o, 0][-1], 0.1)
        Tm, Am, Mm = period_amplitude(t[sel], mod[k][sel])
        Tl, Al, Ml = period_amplitude(tt, np.interp(tt, a[o, 0], a[o, 1]))
        res[k] = (Mm, Ml, Am, Al, Tm, Tl)
        print(f"{k}: mean {Mm:.4f} (lab {Ml:.4f}) m/s, amplitude {Am:.4f} ({Al:.4f}) m/s, period {Tm:.2f} ({Tl:.2f}) s")
    if out:
        from latex_style import use_latex, save
        use_latex()
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(4, 1, figsize=(9, 7.2), sharex=True)
        for a, k, lab_ in zip(ax, ("u1", "v1", "u2", "v2"), ("$u_1$", "$v_1$", "$u_2$", "$v_2$")):
            o = np.argsort(lab[k][:, 0])
            a.plot(lab[k][o, 0], lab[k][o, 1], "ko-", ms=3, lw=0.6, mfc="none", label="measured")
            a.plot(t - sh, mod[k], "C3-", lw=1.2, label="NHFOAM")
            a.set_ylabel(lab_ + " [m/s]")
            a.set_xlim(lab["v1"][:, 0].min() - 2, lab["v1"][:, 0].max() + 2)
            a.set_ylim(*{"u1": (0.0, 0.16), "v1": (-0.11, 0.11), "u2": (0.06, 0.2), "v2": (-0.06, 0.07)}[k])
        ax[0].legend(ncol=2, fontsize=9, loc="upper right")
        ax[-1].set_xlabel("time [s]")
        fig.tight_layout()
        save(fig, out)
    return res


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "build":
        root = sys.argv[2]
        names = sys.argv[3:] or list(QS)
        for n in names:
            c = os.path.join(root, n)
            if n == "island":
                island(c)
            else:
                shoal(c, QS[n])
            for f in ("log.NHFOAM", "log.decomposePar"):
                if os.path.exists(os.path.join(c, f)):
                    os.remove(os.path.join(c, f))
            subprocess.run([os.path.join(c, "Allrun")], check=True)
    elif cmd == "check":
        root = sys.argv[2]
        for n, q in QS.items():
            c = os.path.join(root, n)
            if not os.path.exists(os.path.join(c, "postProcessing")):
                continue
            r = shoal_check(c, q)
            d, s = r["deep"], r["shallow"]
            print(f"{n:7s} q {q:+.3f}  deep: U {d['U']:+.3f} L {2*math.pi/d['k']:.4f} (theory {2*math.pi/d['k_theory']:.4f}, still {2*math.pi/d['k_still']:.4f}) a {d['a']*1e3:.3f} mm refl {d['ar']/d['a']:.3f}"
                  f" | shallow: U {s['U']:+.3f} L {2*math.pi/s['k']:.4f} ({2*math.pi/s['k_theory']:.4f}, still {2*math.pi/s['k_still']:.4f}) a {s['a']*1e3:.3f} mm refl {s['ar']/s['a']:.3f}"
                  f" | a2/a1 {r['ratio']:.4f} theory {r['ratio_theory']:.4f} | set-down {(s['mean']-d['mean'])*1e3:.2f} mm theory {r['setdown_theory']*1e3:.2f}")
    elif cmd == "island":
        plot_island(sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else None)
    elif cmd == "plot":
        plot_shoal(sys.argv[2], sys.argv[3])
