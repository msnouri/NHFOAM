#!/usr/bin/env python3
"""Sediment transport and bed change against van Rijn's flume experiments
at Delft Hydraulics, with his closures: the parabolic-constant mixing
coefficient, the factor beta, the skin friction from the depth-averaged
velocity, the reference concentration or the pick-up function, and his
bedload formula.

pickup   Clear water flows onto a loose sand bed (van Rijn 1986c, Fig. 3):
         development of the suspended load.
trench   Three trenches across a sand-laden flow (van Rijn 1986b, Fig. 16;
         1987): bed level after 15 hours.

The measurements are the digitized points of the ANUGA validation tests
(anuga-community/anuga_core, validation_tests/sediment), read from
DATA = /home/claude/data_vr and not distributed here.

usage: van_rijn.py build <dir> [names]
       van_rijn.py check <dir> [out.png]
"""
import os, sys, math, re, subprocess
import numpy as np
import make_case as mc
from sediment import sed_dict, write_C, schemes, SOLVER, ZG, read_field, series
from wave_current import cur_bc

G, RHOS = 9.81, 2650.0
DATA = os.environ.get("VANRIJN_DATA", "/home/claude/data_vr")


def dstar(d50, nu=1e-6, s=2.65):
    return d50 * ((s - 1) * G / nu ** 2) ** (1 / 3)


def shields_cr(Ds):
    """Shields curve in van Rijn's (1984) fit."""
    if Ds <= 4:
        return 0.24 / Ds
    if Ds <= 10:
        return 0.14 * Ds ** -0.64
    if Ds <= 20:
        return 0.04 * Ds ** -0.10
    if Ds <= 150:
        return 0.013 * Ds ** 0.29
    return 0.055


def equilibrium(h, u, d50, d90, ws, ks, a):
    """van Rijn (1984): skin friction, transport stage, bedload, reference
    concentration and suspended load [m2/s] of a uniform flow."""
    Ds = dstar(d50)
    us_skin = math.sqrt(G) * u / (18 * math.log10(12 * h / (3 * d90)))
    T = max(us_skin ** 2 / (1.65 * G * d50) / shields_cr(Ds) - 1, 0)
    qb = 0.053 * math.sqrt(1.65 * G) * d50 ** 1.5 * T ** 2.1 / Ds ** 0.3
    ca = 0.015 * d50 / a * T ** 1.5 / Ds ** 0.3
    us = 0.41 * u / math.log(30 * h / (math.e * ks))
    beta = min(1 + 2 * (ws / us) ** 2, 1.5)
    Z = ws / (beta * 0.41 * us)
    A = a / h
    F = (A ** Z - A ** 1.2) / ((1 - A) ** Z * (1.2 - Z))
    return dict(T=T, us_skin=us_skin, us=us, qb=qb, ca=ca, qs=F * u * h * ca, Z=Z, beta=beta)


def channel(case, xs, hs, h0, u0, ks, sed, L, dx, Nz, dt, endTime, write, inletC=None, ramp=15.0):
    """Channel with the bed slope of the uniform flow (u*^2/(g h0)), the
    discharge at the inflow and the level at the outflow."""
    us = 0.41 * u0 / math.log(30 * h0 / (math.e * ks))
    S = us ** 2 / (G * h0)
    hs = np.asarray(hs, float) - S * (L - np.asarray(xs, float))
    mc.constant_files(case, nh_extra=f"""
bottomFriction
{{
    ks          {ks:g};
}}

channelMixing
{{
    ks          {ks:g};
}}
""" + sed)
    mc.system_files(case, endTime=endTime, deltaT=dt, writeInterval=int(round(write / dt)), nCorr=2,
                    libs=True, extraSolver=SOLVER, conv="Gauss limitedLinearV 1")
    schemes(case)
    mc.blockmesh_profile(case, list(xs), list(hs), dx, dx, Nz)
    mc.common_fields(case)
    extra = f"currentRoughness {ks / 30:.6g};"
    for patch, mean in (("left", 20.0), ("right", 0.0)):
        bc = cur_bc(patch, h0, u0, ramp, mean=mean)
        bc = bc.replace("            current ", f"            {extra}\n            current ")
        if mean:
            bc = bc.replace("        activeAbsorption yes;", f"        activeAbsorption yes;\n        fixedDischarge  yes;\n        stillWaterLevel {S * L:.6g};")
        mc.set_patch(case, "U", patch, bc)
    if inletC is not None:
        write_C(case, "uniform 0", dict(surface=ZG, bottom=ZG, right=ZG,
                                        left=f"type            fixedValue;\n        value           uniform {inletC:g};"))
    mc.allrun(case, "runApplication blockMesh\nrunApplication NHFOAM\n")


def vec(case, t, name, n):
    txt = open(os.path.join(case, t, name)).read()
    i = txt.index("internalField")
    v = np.array(re.findall(r"\(([-0-9.eE+]+) ([-0-9.eE+]+) ([-0-9.eE+]+)\)", txt[i:txt.index("boundaryField")]), float)
    assert len(v) == n
    return v


def last(case):
    return max((d for d in os.listdir(case) if re.fullmatch(r"[0-9.]+", d) and d != "0"), key=float)


# ------------------------------------------------------- pick-up flume
PU = dict(h=0.25, u=0.67, d50=2.3e-4, d90=3.2e-4, ws=0.022, ks=0.01, x0=4.0, L=16.0, dx=0.05, Nz=20,
          dt=0.02, endTime=90.0, qs_inf=0.036, a=0.005)


def pickup(case, model="reference", p=PU, Nz=None):
    Nz = Nz or p["Nz"]
    kw = dict(d50=p["d50"], settlingVelocity=p["ws"], ks=3 * p["d90"], skinFriction="depthAveraged",
              criticalShields=f"{shields_cr(dstar(p['d50'])):.5f}", pickup=model, bedload="none", bedChange="no",
              erodibleRange=f"({p['x0']:g} 1e9)", thickness=1.0)
    if model == "reference":
        kw["referenceHeight"] = p["a"]
    else:
        kw["pickupHeight"] = 2 * p["d50"]
    xs = np.linspace(0, p["L"], int(round(p["L"] / p["dx"])) + 1)       # one block per column, as the trench
    channel(case, xs, np.full(len(xs), p["h"]), p["h"], p["u"], p["ks"], sed_dict(**kw), p["L"], p["dx"], Nz,
            p["dt"], p["endTime"], p["endTime"], inletC=0.0)


def pickup_check(case, p=PU, Nz=None):
    Nz = Nz or p["Nz"]
    Nx = int(round(p["L"] / p["dx"]))
    t = last(case)
    U = vec(case, t, "U", Nx * Nz).reshape(Nx, Nz, 3)[:, :, 0]
    C = read_field(case, t, "C", Nx * Nz).reshape(Nx, Nz)
    eta = read_field(case, t, "eta", Nx * Nz).reshape(Nx, Nz)[:, 0]
    x = (np.arange(Nx) + 0.5) * p["dx"]
    us = 0.41 * p["u"] / math.log(30 * p["h"] / (math.e * p["ks"]))
    D = p["h"] - us ** 2 / (G * p["h"]) * (p["L"] - x) + eta
    qs = (U * C).mean(axis=1) * D * RHOS                  # kg/s/m
    z = (np.arange(Nz) + 0.5) / Nz
    d = np.loadtxt(os.path.join(DATA, "van_rijn_pickup_flume_van_rijn_1986_fig3.csv"), delimiter=",", comments="#")
    xm = p["x0"] + d[:, 0] * p["h"]
    return dict(x=x, qs=qs, xm=xm, qm=d[:, 1] * p["qs_inf"], q_at=np.interp(xm, x, qs), U=U, C=C, z=z, D=D,
                ustar=0.41 * U[Nx // 2, 0] / math.log(30 * 0.5 * p["h"] / Nz / p["ks"]))


# -------------------------------------------------------------- trench
TR = dict(h=0.39, u=0.51, d50=1.6e-4, d90=2.0e-4, ws=0.013, ks=0.025, a=0.0125, xup=6.0, xdown=26.0, dx=0.1,
          Nz=20, dt=0.025, morFac=90.0, morStart=60.0, hours=15.0, por=0.4)


def trench_geometry(test):
    d = np.loadtxt(os.path.join(DATA, "van_rijn_trench_van_rijn_1986_fig16_initial.csv"), delimiter=",", comments="#")
    d = d[d[:, 0] == test]
    return d[:, 1], d[:, 2]


def trench_measured(test):
    d = np.loadtxt(os.path.join(DATA, "van_rijn_trench_van_rijn_1986_fig16_measured.csv"), delimiter=",", comments="#")
    d = d[d[:, 0] == test]
    return d[:, 1], d[:, 2]


def trench(case, test, p=TR, slope=1.0, fs=1.0, fb=1.0):
    """fs, fb: factors on the reference concentration and the bedload (1:
    van Rijn's formulas as they are; FEED: the measured feed upstream)."""
    xv, zv = trench_geometry(test)
    Nx = int(round((p["xup"] + p["xdown"]) / p["dx"]))
    xs = np.linspace(-p["xup"], p["xdown"], Nx + 1)
    hs = p["h"] + np.interp(xs, xv, zv)
    end = p["morStart"] + p["hours"] * 3600 / p["morFac"]
    sed = sed_dict(d50=p["d50"], settlingVelocity=p["ws"], ks=3 * p["d90"], skinFriction="depthAveraged",
                   criticalShields=f"{shields_cr(dstar(p['d50'])):.5f}", pickup="reference",
                   referenceHeight=p["a"], bedload="vanRijn", slopeFactor=slope, porosity=p["por"],
                   pickupFactor=fs, bedloadFactor=fb,
                   morFac=p["morFac"], morStart=p["morStart"])
    channel(case, xs + p["xup"], hs, p["h"], p["u"], p["ks"], sed, p["xup"] + p["xdown"], p["dx"], p["Nz"],
            p["dt"], end, end / 2)


def trench_check(case, test, p=TR):
    if case.rstrip("/").endswith("_12"):
        p = TR12
    Nx = int(round((p["xup"] + p["xdown"]) / p["dx"]))
    x = -p["xup"] + (np.arange(Nx) + 0.5) * p["dx"]
    xv, zv = trench_geometry(test)
    z0 = np.interp(x, xv, zv)
    t, B = series(case, Nx * p["Nz"], "bedChange")
    beds = [(float(ti - p["morStart"]) * p["morFac"] / 3600, z0 - b.reshape(Nx, p["Nz"])[:, 0]) for ti, b in zip(t, B)]
    xm, zm = trench_measured(test)
    zmod = np.interp(xm, x, beds[-1][1])
    tl = last(case)
    U = vec(case, tl, "U", Nx * p["Nz"]).reshape(Nx, p["Nz"], 3)[:, :, 0]
    C = read_field(case, tl, "C", Nx * p["Nz"]).reshape(Nx, p["Nz"])
    i0 = int(np.argmin(abs(x + 2.0)))
    D = p["h"]
    qs = (U[i0] * C[i0]).mean() * D * RHOS
    return dict(x=x, z0=z0, beds=beds, xm=xm, zm=zm, zmod=zmod, rms=float(np.sqrt(np.mean((zmod - zm) ** 2))),
                bias=float(np.mean(zmod - zm)), qs_up=qs, vol=float(((z0 - beds[-1][1]) * p["dx"]).sum()))


def plot(root, out):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 2, figsize=(12, 7.2))
    a = ax[0, 0]
    p = PU
    for n, st, lab in (("pickup_fun", "C3-", "pick-up function"), ("pickup_ref", "C0--", "reference concentration")):
        c = os.path.join(root, n)
        if os.path.exists(os.path.join(c, "log.NHFOAM")):
            r = pickup_check(c)
            a.plot((r["x"] - p["x0"]) / p["h"], r["qs"], st, lw=1.2, label="NHFOAM, " + lab)
    a.plot((r["xm"] - p["x0"]) / p["h"], r["qm"], "ko", mfc="none", label="measured (van Rijn 1986)")
    a.set_xlim(-2, 46); a.set_ylim(0, 0.27)
    a.set_xlabel("distance over the loose bed / depth"); a.set_ylabel("suspended load [kg/s/m]")
    a.legend(fontsize=8.5, loc="upper left"); a.set_title("(a) pick-up flume", loc="left")
    for k, a in zip((1, 2, 3), (ax[0, 1], ax[1, 0], ax[1, 1])):
        xv, zv = trench_geometry(k)
        a.plot(xv, -zv * 100, "k:", lw=1, label="initial bed")
        for n, st, lab in ((f"trench{k}", "C3-", "NHFOAM, van Rijn's formulas"),
                           (f"trench{k}_feed", "C0--", "NHFOAM, loads scaled to the feed")):
            c = os.path.join(root, n)
            if os.path.exists(os.path.join(c, "log.NHFOAM")):
                r = trench_check(c, k)
                a.plot(r["x"], -r["beds"][-1][1] * 100, st, lw=1.2, label=lab)
        xm, zm = trench_measured(k)
        a.plot(xm, -zm * 100, "kx", ms=5, label="measured, 15 h")
        a.set_xlim(-1, 16); a.set_ylim(-19, 2)
        a.set_xlabel("$x$ [m]"); a.set_ylabel("bed level [cm]")
        a.set_title(f"({'abcd'[k]}) trench, test {k} (side slopes 1:{(3, 7, 10)[k - 1]})", loc="left")
        if k == 1:
            a.legend(fontsize=8.5, loc="lower right")
    fig.tight_layout()
    save(fig, out)


TR12 = dict(TR, Nz=12)
# factors that give the measured feed of 0.03 (suspended) and 0.01 kg/s/m
# (bedload) in the approach flow; the model has 0.0400 and 0.0052 without
FEED = dict(fs=0.03 / 0.0400, fb=0.01 / 0.0052)

NAMES = dict(trench1_12=lambda c: trench(c, 1, TR12), trench1_feed=lambda c: trench(c, 1, **FEED),
             trench2_feed=lambda c: trench(c, 2, **FEED), trench3_feed=lambda c: trench(c, 3, **FEED), pickup_ref=lambda c: pickup(c, "reference"), pickup_fun=lambda c: pickup(c, "vanRijn"),
             trench1=lambda c: trench(c, 1), trench2=lambda c: trench(c, 2), trench3=lambda c: trench(c, 3))

if __name__ == "__main__":
    cmd, root = sys.argv[1], sys.argv[2]
    if cmd == "build":
        for n in sys.argv[3:] or list(NAMES):
            c = os.path.join(root, n)
            NAMES[n](c)
            for f in ("log.NHFOAM", "log.blockMesh"):
                if os.path.exists(os.path.join(c, f)):
                    os.remove(os.path.join(c, f))
            subprocess.run([os.path.join(c, "Allrun")], check=True)
    elif cmd == "check":
        e = equilibrium(PU["h"], PU["u"], PU["d50"], PU["d90"], PU["ws"], PU["ks"], PU["a"])
        print(f"pick-up flume, van Rijn (1984) for the uniform flow: T {e['T']:.2f}, u* {e['us']:.4f}, c_a {e['ca']:.3e}, q_s {e['qs']*RHOS:.4f} kg/s/m")
        for n in ("pickup_ref", "pickup_fun"):
            c = os.path.join(root, n)
            if os.path.exists(os.path.join(c, "log.NHFOAM")):
                r = pickup_check(c)
                print(f"{n}: u* {r['ustar']:.4f}; load at x/d 4, 10, 20, 40 [kg/s/m]: " +
                      ", ".join(f"{a:.4f} ({b:.4f})" for a, b in zip(r["q_at"], r["qm"])) +
                      "; relative to 40 d: " + ", ".join(f"{a / r['q_at'][-1]:.2f} ({b / r['qm'][-1]:.2f})" for a, b in zip(r["q_at"], r["qm"])))
        e = equilibrium(TR["h"], TR["u"], TR["d50"], TR["d90"], TR["ws"], TR["ks"], TR["a"])
        print(f"trench, van Rijn (1984) for the approach flow: T {e['T']:.2f}, u* {e['us']:.4f}, q_b {e['qb']*RHOS:.4f}, q_s {e['qs']*RHOS:.4f} kg/s/m (fed: 0.01 and 0.03)")
        for k, tag in [(k, t) for t in ("", "_feed", "_12") for k in (1, 2, 3)]:
            c = os.path.join(root, f"trench{k}{tag}")
            if os.path.exists(os.path.join(c, "log.NHFOAM")):
                r = trench_check(c, k)
                xx, zz = r["x"], r["beds"][-1][1]
                m = xx > 2
                fr = lambda x, z: float(np.interp(0.03, z[:int(np.argmax(z)) + 1], x[:int(np.argmax(z)) + 1]))
                print(f"trench{k}{tag}: {r['beds'][-1][0]:.1f} h, suspended load upstream {r['qs_up']:.4f} kg/s/m, bed against {len(r['xm'])} measured points: rms {r['rms']*1e3:.1f} mm, bias {r['bias']*1e3:+.1f} mm (z positive down), deposited in the frame {r['vol']*1e3:.2f} l/m")
                print(f"   front (bed 3 cm deep): measured {fr(r['xm'], r['zm']):.2f} m, model {fr(xx[m], zz[m]):.2f} m; deepest: measured {r['zm'].max()*1e3:.0f} mm, model {zz.max()*1e3:.0f} mm; mean depth at the measured points: {r['zm'].mean()*1e3:.0f} and {r['zmod'].mean()*1e3:.0f} mm")
        if len(sys.argv) > 3:
            plot(root, sys.argv[3])
