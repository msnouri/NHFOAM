#!/usr/bin/env python3
"""Monochromatic waves on a strong opposing current in a narrowing channel:
the tests of Chawla & Kirby (2002).  A flume 0.6 m wide and 0.5 m deep
narrows to 0.36 m over 2.8 m (x = -2.8 to 0) and stays narrow to x = 4.9 m.
A discharge of 0.095 m3/s runs against the waves, so the current is 0.32 m/s
in the wide part and 0.53 m/s in the narrow one; waves of 1.2 s are blocked
there, waves of 1.4 s are not.

The measured wave heights (Fig. 8 of the paper) are read by
digitize_chawla2002.py into DATA and are not distributed here.

usage: wave_blocking.py build <dir> [tests]
       wave_blocking.py check <dir> [out.png]
"""
import os, sys, math, re, subprocess
import numpy as np
import make_case as mc
from wave_current import cur_bc, wavenumber, harmonic

G = 9.81
DATA = os.environ.get("CHAWLA_DATA", "/home/claude/data_ck")
CK = dict(h=0.5, b0=0.6, b1=0.36, xa=-2.8, xb=0.0, x0=-9.0, x1=9.0, sponge=4.0, Q=0.095, dx=0.025, Nz=10,
          dt=0.01, periods=60, ramp=20.0)
TABLE2 = {3: (1.2, 0.033), 4: (1.2, 0.066), 5: (1.2, 0.095), 6: (1.2, 0.126), 9: (1.3, 0.057), 10: (1.3, 0.084),
          11: (1.3, 0.104), 12: (1.3, 0.130), 15: (1.4, 0.071), 16: (1.4, 0.096), 17: (1.4, 0.117), 18: (1.4, 0.141)}


def width(x, p=CK):
    return np.interp(x, [p["xa"], p["xb"]], [p["b0"], p["b1"]])


def blocking_point(T, p=CK):
    """First x at which linear waves of period T have no wave number."""
    for x in np.arange(p["x0"], p["x1"], 0.01):
        if wavenumber(2 * math.pi / T, p["h"], -p["Q"] / (width(x, p) * p["h"])) is None:
            return float(x)
    return None


def build(case, test, p=CK, conv=None, brk=None):
    T, H = TABLE2[test]
    h, dx = p["h"], p["dx"]
    xs = [p["x0"], p["xa"], p["xb"], p["x1"]]
    ns = [int(round((b - a) / dx)) for a, b in zip(xs[:-1], xs[1:])]
    # one cell across; the false wall is the side y = b(x)
    V = []
    for z in (-h, 0.0):
        for x in xs:
            V.append((x, 0.0, z))
        for x in xs:
            V.append((x, float(width(x, p)), z))
    vtx = "\n".join(f"    ({a:g} {b:g} {c:g})" for a, b, c in V)
    blocks, bottom, surface, south, north = [], [], [], [], []
    for i, n in enumerate(ns):
        a, b, c, d = i, i + 1, i + 5, i + 4                 # bottom: (x_i,0) (x_i+1,0) (x_i+1,b) (x_i,b)
        e, f, g_, k = a + 8, b + 8, c + 8, d + 8
        blocks.append(f"    hex ({a} {b} {c} {d} {e} {f} {g_} {k}) ({n} 1 {p['Nz']}) simpleGrading (1 1 1)")
        bottom.append(f"({a} {d} {c} {b})")
        surface.append(f"({e} {f} {g_} {k})")
        south.append(f"({a} {b} {f} {e})")
        north.append(f"({d} {k} {g_} {c})")
    mc.write(case, "system/blockMeshDict", "dictionary", f"""
scale   1;

vertices
(
{vtx}
);

blocks
(
{chr(10).join(blocks)}
);

edges ();

boundary
(
    surface {{ type patch; faces ({' '.join(surface)}); }}
    bottom  {{ type wall;  faces ({' '.join(bottom)}); }}
    left    {{ type patch; faces ((0 8 12 4)); }}
    right   {{ type patch; faces ((3 7 15 11)); }}
    walls   {{ type wall;  faces ({' '.join(south)} {' '.join(north)}); }}
);

mergePatchPairs ();
""")
    gx = np.round(np.arange(-6.0, 5.01, 0.05), 3)
    gtxt = "\n".join(f"    G{i:03d}    ({x:g} 0.1 0);" for i, x in enumerate(gx))
    U0, U1 = -p["Q"] / (p["b0"] * h), -p["Q"] / (p["b1"] * h)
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
        start       ({p['x1'] - p['sponge']:g} 0 0);
        end         ({p['x1']:g} 0 0);
        sigmaMax    20;
        exponent    2;
        current     ({U1:.10g} 0 0);
    }}
}}
""" + (brk or ""))
    end = p["ramp"] + p["periods"] * T
    kw = dict(conv=conv) if conv else {}
    mc.system_files(case, endTime=end, deltaT=p["dt"], writeInterval=int(round(end / p["dt"])), nCorr=3,
                    nNonOrth=1, pTol=1e-10, libs=True, **kw)
    mc.common_fields(case, walls=("left", "right", "walls"), empty=False)
    wave = f"theory      linear;\nwaveHeight  {H:g};\nwavePeriod  {T:g};"
    # the sponge at the far end holds the level and the current; the
    # wavemaker lets the mean level of its end float
    mc.set_patch(case, "U", "left", cur_bc("left", h, U0, p["ramp"], wave, mean=10.0, celerity="wave"))
    mc.set_patch(case, "U", "right", cur_bc("right", h, U1, p["ramp"]))
    mc.allrun(case, "runApplication blockMesh\nrunApplication NHFOAM\n")
    open(os.path.join(case, "test.txt"), "w").write(f"{test}\n")


def gauges(case):
    f = os.path.join(case, "postProcessing/gauges/0/eta.dat")
    d = np.loadtxt(f, comments="#", ndmin=2)
    xs = np.array([float(m.group(1)) for m in re.finditer(r"^# \S+ \(([-0-9.e+]+) ", open(f).read(), re.M)])
    return d[:, 0], d[:, 1:], xs


def upcrossing_height(t, e):
    """Mean wave height and period by zero-upcrossings, as in the paper."""
    w = e - e.mean()
    up = np.where((w[:-1] < 0) & (w[1:] >= 0))[0]
    if len(up) < 3:
        return float(w.max() - w.min()), float("nan")
    H = [w[a:b + 1].max() - w[a:b + 1].min() for a, b in zip(up[:-1], up[1:])]
    return float(np.mean(H)), float((t[up[-1]] - t[up[0]]) / (len(up) - 1))


def check(case, test, p=CK, nper=30):
    T, H1 = TABLE2[test]
    t, E, x = gauges(case)
    sel = t > t[-1] - nper * T
    r = np.array([upcrossing_height(t[sel], E[sel, i]) for i in range(E.shape[1])])
    mean = E[sel].mean(axis=0)
    d = np.loadtxt(os.path.join(DATA, "chawla2002_H.txt"))
    d = d[d[:, 0] == test]
    Href = float(np.interp(-5.2, x, r[:, 0]))
    mod = np.interp(d[:, 1], x, r[:, 0]) / Href
    return dict(x=x, H=r[:, 0] / Href, Tz=r[:, 1], Href=Href, H1=H1, xm=d[:, 1], Hm=d[:, 2], mod=mod, mean=mean,
                rms=float(np.sqrt(np.mean((mod - d[:, 2]) ** 2))), xmax=float(x[np.argmax(r[:, 0])]),
                xmax_m=float(d[np.argmax(d[:, 2]), 1]), block=blocking_point(T, p))


def plot(root, out):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(3, 4, figsize=(12.6, 8.2), sharex=True)
    for a, k in zip(ax.ravel(), TABLE2):
        c = os.path.join(root, f"test{k}")
        T, H1 = TABLE2[k]
        d = np.loadtxt(os.path.join(DATA, "chawla2002_H.txt"))
        d = d[d[:, 0] == k]
        a.plot(d[:, 1], d[:, 2], "ko", ms=3.5, mfc="none", label="measured")
        if os.path.exists(os.path.join(c, "postProcessing")):
            r = check(c, k)
            a.plot(r["x"], r["H"], "C3-", lw=1.2, label="NHFOAM")
        a.axvspan(CK["xa"], CK["xb"], color="0.92")
        b = blocking_point(T)
        if b is not None:
            a.axvline(b, color="0.5", ls=":", lw=0.8)
        a.set_xlim(-5.6, 5.2)
        a.set_ylim(0, 3.2 if d[:, 2].max() > 1.9 else 2.4)
        a.set_title(f"test {k}: $T$ = {T} s, $H_1$ = {H1 * 100:.1f} cm", fontsize=9.5)
    for a in ax[-1]:
        a.set_xlabel("$x$ [m]")
    for a in ax[:, 0]:
        a.set_ylabel("$H/H_1$")
    ax[0, 0].legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    save(fig, out)


# Steepness-limited breaking on the current: onset where the front is
# steeper than slopeOn, an eddy viscosity with a mixing length of the order
# of the wave height (nufac = (l/D)^2, l = 9 cm), no hydrostatic front
BRK = """
breaking
{
    model       eddyViscosity;
    onset       slope;
    slopeOn     0.3;
    persistence wave;
    viscosity   depth;
    nufac       0.03;
}
"""


if __name__ == "__main__":
    cmd, root = sys.argv[1], sys.argv[2]
    if cmd == "build":
        for n in sys.argv[3:] or [str(k) for k in TABLE2]:
            c = os.path.join(root, f"test{n}")
            build(c, int(n), brk=None if os.environ.get("NOBREAK") else BRK)
            for f in ("log.NHFOAM", "log.blockMesh"):
                if os.path.exists(os.path.join(c, f)):
                    os.remove(os.path.join(c, f))
            subprocess.run([os.path.join(c, "Allrun")], check=True)
    elif cmd == "check":
        for k in TABLE2:
            c = os.path.join(root, f"test{k}")
            if os.path.exists(os.path.join(c, "postProcessing")):
                r = check(c, k)
                print(f"test {k:2d} T {TABLE2[k][0]} H1 {r['H1']*100:.1f} cm (model {r['Href']*100:.2f}): largest H/H1 {r['H'].max():.2f} at x {r['xmax']:+.2f} (measured {r['Hm'].max():.2f} at {r['xmax_m']:+.2f}); at x = 2.6: {np.interp(2.6, r['x'], r['H']):.2f} ({np.interp(2.6, r['xm'], r['Hm']):.2f}); at 4.8: {np.interp(4.8, r['x'], r['H']):.2f} ({r['Hm'][-1]:.2f}); rms {r['rms']:.3f}; linear blocking point {r['block']}")
        if len(sys.argv) > 3:
            plot(root, sys.argv[3])
