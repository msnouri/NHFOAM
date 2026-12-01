#!/usr/bin/env python3
"""Discharge through sections and pressure forces on walls: tests against
exact results.

    standing   standing wave between two walls: force and overturning moment
               on the walls against linear theory
    solitary   solitary wave reflected by a wall: run-up against Su & Mirie
               (1980), and the impulse of the force against twice the
               momentum of the wave
    dambreak   dam break on a dry bed: discharge at the dam against Ritter's
               8/27 h0 sqrt(g h0), its integral against the volume beyond
               the dam, and the hydrostatic force on the wall behind it

usage: structures.py build <dir>
       structures.py check <dir> [<out.png>]
"""
import os
import sys
import math
import numpy as np
import make_case as mc
import wetdry

G, RHO = 9.81, 1000.0
STANDING = [(1.0, 2), (1.0, 5), (3.0, 2), (3.0, 3), (3.0, 5)]   # kh, layers
SOLITARY = [0.1, 0.2, 0.3]                                      # H/h
SOL = dict(h=1.0, L=40.0, x0=20.0, dx=0.05, dt=0.01, nz=5, endTime=13.0)
DAM = dict(h0=0.1, L=15.0, x0=5.0, dx=0.02, nz=2, dt=0.004, tend=3.0)


def append(case, text):
    with open(os.path.join(case, "constant", "NHFOAMProperties"), "a") as f:
        f.write(text)


def read_table(case, kind, name):
    root = os.path.join(case, "postProcessing", kind)
    return np.loadtxt(os.path.join(root, sorted(os.listdir(root), key=float)[0], name), comments="#")


def thickness(case):
    """Width of a 2DV mesh (the y extent of its points)."""
    import re
    txt = open(os.path.join(case, "system", "blockMeshDict")).read()
    v = re.search(r"vertices\s*\((.*?)\n\);", txt, re.S).group(1)
    ys = [float(m.split()[1]) for m in re.findall(r"\(([^()]+)\)", v)]
    return max(ys) - min(ys)


# -------------------------------------------------------------------------
def standing(case, kh, nz, a_over_h=1e-3, h=1.0):
    p = mc.standing_case(case, kh, nz, a_over_h=a_over_h, h=h, nPeriods=5)
    append(case, f"""
forces
{{
    left  {{ patches (left);  origin (0 0 {-h:g}); }}
    right {{ patches (right); origin ({p['L']:.10g} 0 {-h:g}); }}
}}
discharge
{{
    quarter {{ point ({p['L'] / 4:.10g} 0 0); normal (1 0 0); }}
}}
surfaceSnapshots ({p['dt']:.10g} {1.3 * p['T']:.10g} {2.6 * p['T']:.10g} {4.1 * p['T']:.10g});
""")
    return p


def standing_volume(case, kh, h=1.0):
    """Integral of the discharge through the section at L/4 against the
    change of the volume beyond it (largest difference, m2)."""
    L = 2 * math.pi * h / kh
    w = thickness(case)
    d = read_table(case, "discharge", "discharge.dat")
    sdir = os.path.join(case, "postProcessing", "surface")
    names = sorted(os.listdir(sdir), key=lambda n: float(n[:-4]))
    vol, Vq = [], []
    for n in names:
        s = np.loadtxt(os.path.join(sdir, n))
        with open(os.path.join(sdir, n)) as f:
            ts = float(f.readline().split("=")[1].split()[0])
        m = s[:, 0] > L / 4
        vol.append(((s[m, 3] - s[m, 2]) * (L / 64)).sum())
        Vq.append(d[np.argmin(abs(d[:, 0] - ts)), 2] / w)
    vol, Vq = np.array(vol), np.array(Vq)
    return np.abs((vol - vol[0]) - (Vq - Vq[0])).max(), np.abs(vol - vol[0]).max()


def standing_theory(kh, a, h=1.0):
    """Amplitudes of the force and of the moment about the bed per unit
    width at an antinode (linear theory)."""
    k = kh / h
    F = RHO * G * a * math.tanh(kh) / k
    M = RHO * G * a * (kh * math.sinh(kh) - math.cosh(kh) + 1) / (k * k * math.cosh(kh))
    return F, M


def standing_check(case, kh, a_over_h=1e-3, h=1.0):
    w = thickness(case)
    a = a_over_h * h
    k = kh / h
    om = mc.g_omega(k, h)
    F1, M1 = standing_theory(kh, a, h)
    out = []
    for name, sgn in (("left", -1.0), ("right", 1.0)):
        d = read_table(case, "forces", name + ".dat")
        t = d[:, 0]
        s = t <= 2 * (2 * math.pi / om) + 1e-9          # two periods
        c = np.cos(om * t[s])
        # amplitude of the cos(omega t) part of the force and of the moment
        Fx = sgn * d[s, 1] / w
        My = sgn * d[s, 5] / w
        aF = 2 * np.mean((Fx - Fx.mean()) * c)
        aM = 2 * np.mean((My - My.mean()) * c)
        out.append((name, Fx.mean() / (RHO * G * h * h / 2), abs(aF) / F1, My.mean() / (RHO * G * h ** 3 / 6), abs(aM) / M1))
    return out


# -------------------------------------------------------------------------
def solitary(case, H):
    p = SOL
    mc.solitary_case(case, H=H * p["h"], h=p["h"], nLayers=p["nz"], dx=p["dx"], dt=p["dt"],
                     L=p["L"], x0=p["x0"], endTime=p["endTime"])
    append(case, f"""
forces
{{
    right {{ patches (right); origin ({p['L']:g} 0 {-p['h']:g}); }}
}}
surfaceSnapshots (0.01);
""")


def solitary_check(case, H):
    import conical_island as ci
    p = SOL
    h, w = p["h"], thickness(case)
    eps = H
    d = read_table(case, "forces", "right.dat")
    t, F = d[:, 0], d[:, 1] / w
    F0 = RHO * G * h * h / 2
    tt, v = ci.read_nhfoam_gauges(case)
    runup = v["G40"].max()
    su_mirie = h * (2 * eps + 0.5 * eps ** 2 + 0.75 * eps ** 3)
    # mass of the wave from the first snapshot, speed from the crest at
    # the gauges at 30 m and the start
    sdir = os.path.join(case, "postProcessing", "surface")
    s = np.loadtxt(os.path.join(sdir, sorted(os.listdir(sdir), key=lambda n: float(n[:-4]))[0]))
    mass = (s[:, 3] * p["dx"]).sum()
    c = (30.0 - p["x0"]) / tt[np.argmax(v["G30"])]
    c3 = math.sqrt(G * h * (1 + eps - eps ** 2 / 20 - 3 * eps ** 3 / 70))
    impulse = np.trapezoid(F - F0, t)
    return dict(H=H, runup=runup / h, su_mirie=su_mirie / h, Fmax=(F.max() - F0) / F0,
                Fhyd=((h + runup) ** 2 - h * h) / (h * h), tF=t[np.argmax(F)], tR=tt[np.argmax(v["G40"])],
                c=c / math.sqrt(G * h), c3=c3 / math.sqrt(G * h),
                impulse=impulse / (2 * RHO * c * mass), t=t, F=(F - F0) / F0, tg=tt, eta=v["G40"] / h)


# -------------------------------------------------------------------------
def dambreak(case):
    p = DAM
    wetdry.dambreak(case, h0=p["h0"], L=p["L"], x0=p["x0"], dx=p["dx"], nz=p["nz"], dt=p["dt"],
                    tend=p["tend"])
    times = " ".join(f"{t:g}" for t in (0.004, 1.0, 2.0, 3.0))
    append(case, f"""
discharge
{{
    dam {{ point ({p['x0']:g} 0 0); normal (1 0 0); }}
}}
forces
{{
    left {{ patches (left); origin (0 0 {-p['h0']:g}); }}
}}
surfaceSnapshots ({times});
""")


def dambreak_check(case):
    p = DAM
    w = thickness(case)
    d = read_table(case, "discharge", "discharge.dat")
    t, q, V = d[:, 0], d[:, 1] / w, d[:, 2] / w
    ritter = 8.0 / 27.0 * p["h0"] * math.sqrt(G * p["h0"])
    sdir = os.path.join(case, "postProcessing", "surface")
    vol = {}
    for n in os.listdir(sdir):
        s = np.loadtxt(os.path.join(sdir, n))
        m = s[:, 0] > p["x0"]
        vol[float(n[:-4])] = ((s[m, 3] - s[m, 2]) * p["dx"]).sum()
    ts = sorted(vol)
    dv = [(tk, vol[tk] - vol[ts[0]], np.interp(tk, t, V) - np.interp(ts[0], t, V)) for tk in ts[1:]]
    f = read_table(case, "forces", "left.dat")
    F = -f[:, 1] / w
    return dict(t=t, q=q, ritter=ritter, qmean=q[(t > 1.0)].mean(), q1=np.interp(0.5, t, q),
                volumes=dv, Fleft=F[f[:, 0] < 3.0].mean() / (RHO * G * p["h0"] ** 2 / 2),
                Fspread=np.ptp(F[f[:, 0] < 3.0]) / (RHO * G * p["h0"] ** 2 / 2))


# -------------------------------------------------------------------------
def build(root):
    for kh, nz in STANDING:
        standing(os.path.join(root, f"st_kh{kh:g}_L{nz}"), kh, nz)
    for H in SOLITARY:
        solitary(os.path.join(root, f"sol_{H:g}"), H)
    dambreak(os.path.join(root, "dam"))


def check(root, out=None):
    print("standing wave: mean force / (rho g h^2/2), force amplitude / linear theory,"
          " mean moment / (rho g h^3/6), moment amplitude / linear theory")
    for kh, nz in STANDING:
        for name, f0, f1, m0, m1 in standing_check(os.path.join(root, f"st_kh{kh:g}_L{nz}"), kh):
            print(f"  kh {kh:g}, {nz} layers, {name:5s}: {f0:.6f} {f1:.4f} {m0:.6f} {m1:.4f}")
        dv, v = standing_volume(os.path.join(root, f"st_kh{kh:g}_L{nz}"), kh)
        print(f"    volume beyond L/4 against the integral of the discharge: largest difference {dv:.1e} m2"
              f" (volume change {v:.1e} m2)")
    sol = [solitary_check(os.path.join(root, f"sol_{H:g}"), H) for H in SOLITARY]
    print("solitary wave at a wall")
    for r in sol:
        print(f"  H/h {r['H']:g}: run-up/h {r['runup']:.4f} (Su & Mirie {r['su_mirie']:.4f}), "
              f"c/sqrt(gh) {r['c']:.4f} ({r['c3']:.4f}), (Fmax-F0)/F0 {r['Fmax']:.4f} "
              f"(hydrostatic at the run-up {r['Fhyd']:.4f}), t of Fmax {r['tF']:.2f}, of run-up {r['tR']:.2f}, "
              f"impulse / 2 rho c m {r['impulse']:.4f}")
    dam = dambreak_check(os.path.join(root, "dam"))
    print(f"dam break: q at the dam, mean over 1-3 s {dam['qmean']:.5f} m2/s, at 0.5 s {dam['q1']:.5f}, "
          f"Ritter {dam['ritter']:.5f} ({dam['qmean'] / dam['ritter']:.4f})")
    for tk, a, b in dam["volumes"]:
        print(f"  t = {tk:g} s: volume beyond the dam {a:.8f} m2, integral of q {b:.8f} m2, difference {a - b:.2e}")
    print(f"  force on the wall behind / (rho g h0^2/2): {dam['Fleft']:.8f}, range {dam['Fspread']:.1e}")
    if out:
        from latex_style import use_latex, save
        use_latex()
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 3, figsize=(12.6, 3.4))
        for r in sol:
            ax[0].plot(r["t"], r["F"], label=f"$H/h = {r['H']:g}$")
        ax[0].set_xlim(3, 10)
        ax[0].set_xlabel(r"$t$ [s]")
        ax[0].set_ylabel(r"$(F - F_0)/F_0$")
        ax[0].legend(fontsize=7)
        e = np.linspace(0.05, 0.35, 50)
        ax[1].plot(e, 2 * e + 0.5 * e ** 2 + 0.75 * e ** 3, "k-", lw=1, label="Su \\& Mirie (1980)")
        ax[1].plot([r["H"] for r in sol], [r["runup"] for r in sol], "o", label="run-up, NHFOAM")
        ax[1].plot([r["H"] for r in sol], [r["Fmax"] for r in sol], "s", label=r"$(F_{\max} - F_0)/F_0$")
        ax[1].plot([r["H"] for r in sol], [r["Fhyd"] for r in sol], "x", label="hydrostatic at the run-up")
        ax[1].set_xlabel(r"$H/h$")
        ax[1].set_ylabel(r"run-up$/h$, force")
        ax[1].legend(fontsize=7)
        ax[2].plot(dam["t"], dam["q"] / dam["ritter"], label="NHFOAM")
        ax[2].axhline(1.0, color="k", lw=1, label="Ritter")
        ax[2].set_ylim(0, 1.3)
        ax[2].set_xlabel(r"$t$ [s]")
        ax[2].set_ylabel(r"$q/(\frac{8}{27}h_0\sqrt{gh_0})$ at the dam")
        ax[2].legend(fontsize=7)
        for a, tl in zip(ax, "abc"):
            a.set_title(f"({tl})", loc="left", fontsize=9)
            a.grid(alpha=0.3)
        fig.tight_layout()
        save(fig, out)


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build(sys.argv[2])
    else:
        check(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
