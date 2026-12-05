#!/usr/bin/env python3
"""Sediment transport and bed change against van Rijn's flume experiments
at Delft Hydraulics, with the closures he used for them.

pickup   Clear water flows onto a loose sand bed (van Rijn 1986c, Figs. 2
         and 3): concentrations at four heights and the suspended load.
trench   Three trenches across a sand-laden flow (van Rijn 1986b, Fig. 16;
         1987): bed level after 15 hours.

Closure: beta = 1 (van Rijn's choice for these tests; the default is his
1984 formula) and the damping of the mixing by the suspension (van Rijn
1984), the reference concentration of van Rijn (1984) as an upward flux
w_s c_a at the level a (van Rijn 1986b, E_a method), his bedload formula and
Shields curve, the skin friction from the depth-averaged velocity with
k_s' = 3 d90, and the viscosity of the water at the temperature of the test.
The pick-up flume has the parabolic-constant mixing (channelMixing); the
trenches have the k-omega closure, which carries the turbulence of the
approach flow over the trench, and the fluctuating bed shear stress of van
Rijn (1986b), sigma' = 0.4 times the mean skin stress of the approach flow.

The measurements: the suspended load of Fig. 3 (1986c) and the bed after 15
hours (1986b, Fig. 16) as digitized for the validation tests of ANUGA
(anuga-community/anuga_core, validation_tests/sediment), and the
concentrations of Fig. 2 (1986c) read from the scanned paper. They are read
from DATA = /home/claude/data_vr and not distributed here.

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


def skin_stress(h, u, d90):
    """van Rijn's (1984) skin shear stress [Pa] of a uniform flow."""
    return 1000.0 * G * (u / (18 * math.log10(12 * h / (3 * d90)))) ** 2


def closure(p, **kw):
    """The sediment settings common to both tests."""
    d = dict(d50=p["d50"], settlingVelocity=p["ws"], ks=3 * p["d90"], skinFriction="depthAveraged",
             nu=f"{p['nu']:g}", criticalShields=f"{shields_cr(dstar(p['d50'], p['nu'])):.5f}",
             beta=1, mixingDamping="vanRijn")
    d.update(kw)
    return d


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
    open(os.path.join(case, "Nz"), "w").write(str(Nz))


def k_omega(case, h, u, ks, Nz):
    """k-omega (kOmegaLF) instead of the channel mixing and the quadratic
    friction: a no-slip bed with rough wall functions (Cs = 0.327 gives the
    log law of Nikuradse, u/u* = ln(30 z/k_s)/kappa) and at the inflow the k
    and omega of the parabolic eddy viscosity kappa u* z (1 - z/h)."""
    path = os.path.join(case, "constant/NHFOAMProperties")
    s = open(path).read()
    s = re.sub(r"\nbottomFriction\n\{[^}]*\}\n", "\n", s)
    s = re.sub(r"\nchannelMixing\n\{[^}]*\}\n", "\n", s)
    open(path, "w").write(s)
    mc.rans_files(case, model="kOmegaLF", k0=1e-4, omega0=1.0, walls=("left", "right"))
    path = os.path.join(case, "0/nut")
    s = open(path).read().replace("type nutkWallFunction; value uniform 0;",
                                  f"type nutkRoughWallFunction; Ks uniform {ks:g}; Cs uniform 0.327; value uniform 0;")
    open(path, "w").write(s)
    us = 0.41 * u / math.log(30 * h / (math.e * ks))
    z = (np.arange(Nz) + 0.5) / Nz * h
    for name, vals in (("k", np.maximum(us ** 2 * (1 - z / h) / 0.3, 1e-6)), ("omega", us / (0.3 * 0.41 * z))):
        path = os.path.join(case, "0", name)
        s = open(path).read()
        i = s.index("    left")
        j = s.index("}", i)
        lst = f"nonuniform List<scalar> {Nz} (" + " ".join(f"{v:.6g}" for v in vals) + ")"
        s = s[:i] + "    left\n    {\n        type fixedValue; value " + lst + ";\n    " + s[j:]
        open(path, "w").write(s)


def vec(case, t, name, n):
    txt = open(os.path.join(case, t, name)).read()
    i = txt.index("internalField")
    v = np.array(re.findall(r"\(([-0-9.eE+]+) ([-0-9.eE+]+) ([-0-9.eE+]+)\)", txt[i:txt.index("boundaryField")]), float)
    assert len(v) == n
    return v


def last(case):
    return max((d for d in os.listdir(case) if re.fullmatch(r"[0-9.]+", d) and d != "0"), key=float)


def finished(case):
    f = os.path.join(case, "log.NHFOAM")
    return os.path.exists(f) and open(f).read().rstrip().endswith("End")


def layers(case, default):
    f = os.path.join(case, "Nz")
    return int(open(f).read()) if os.path.exists(f) else default


# ------------------------------------------------------- pick-up flume
# 9 degrees C (water viscosity 1.35e-6 m2/s); w_s of the suspended grains
PU = dict(h=0.25, u=0.67, d50=2.3e-4, d90=3.2e-4, ws=0.022, ks=0.01, x0=4.0, L=16.0, dx=0.05, Nz=20,
          dt=0.02, endTime=90.0, qs_inf=0.036, a=0.005, nu=1.35e-6)
ZM = np.array([0.015, 0.025, 0.05, 0.10])        # heights of the samples


def pickup(case, model="reference", p=PU, Nz=None, **kw):
    """model: reference (c_a at a as the flux w_s c_a) or vanRijn (the
    pick-up function at 2 d50, van Rijn's set-up of 1986); kw: other
    sediment settings (beta, mixingDamping)."""
    Nz = Nz or p["Nz"]
    sk = closure(p, pickup=model, bedload="none", bedChange="no", erodibleRange=f"({p['x0']:g} 1e9)", thickness=1.0)
    if model == "reference":
        sk["referenceHeight"] = p["a"]
    else:
        sk["pickupHeight"] = 2 * p["d50"]
    sk.update(kw)
    xs = np.linspace(0, p["L"], int(round(p["L"] / p["dx"])) + 1)       # one block per column, as the trench
    channel(case, xs, np.full(len(xs), p["h"]), p["h"], p["u"], p["ks"], sed_dict(**sk), p["L"], p["dx"], Nz,
            p["dt"], p["endTime"], p["endTime"], inletC=0.0)


def profile_above(zc, C, U, a, D, n=2000):
    """Concentration and velocity from a to the surface: log-log between
    the cell centres, the slope of the two lowest cells below them."""
    lz, lc = np.log(zc), np.log(np.maximum(C, 1e-12))
    z = np.geomspace(a, 0.999 * D, n)
    l = np.log(z)
    c = np.exp(np.interp(l, lz, lc))
    u = np.interp(l, lz, U)
    lo = l < lz[0]
    c[lo] = np.exp(lc[0] + (lc[1] - lc[0]) / (lz[1] - lz[0]) * (l[lo] - lz[0]))
    u[lo] = np.maximum(U[0] + (U[1] - U[0]) / (lz[1] - lz[0]) * (l[lo] - lz[0]), 0)
    return z, c, u


def conc_measured():
    d = np.loadtxt(os.path.join(DATA, "van_rijn_pickup_flume_van_rijn_1986_fig2_conc.csv"), delimiter=",", comments="#")
    return {z: (d[d[:, 1] == z, 0], d[d[:, 1] == z, 2]) for z in ZM}


def pickup_check(case, p=PU):
    """Suspended load above a [kg/s/m] at the four stations (and of all
    cells), concentrations [mg/l] at the four heights."""
    Nz = layers(case, p["Nz"])
    Nx = int(round(p["L"] / p["dx"]))
    t = last(case)
    U = vec(case, t, "U", Nx * Nz).reshape(Nx, Nz, 3)[:, :, 0]
    C = read_field(case, t, "C", Nx * Nz).reshape(Nx, Nz)
    eta = read_field(case, t, "eta", Nx * Nz).reshape(Nx, Nz)[:, 0]
    x = (np.arange(Nx) + 0.5) * p["dx"]
    us = 0.41 * p["u"] / math.log(30 * p["h"] / (math.e * p["ks"]))
    D = p["h"] - us ** 2 / (G * p["h"]) * (p["L"] - x) + eta
    s = (np.arange(Nz) + 0.5) / Nz
    d = np.loadtxt(os.path.join(DATA, "van_rijn_pickup_flume_van_rijn_1986_fig3.csv"), delimiter=",", comments="#")
    xm = p["x0"] + d[:, 0] * p["h"]
    qa, cz, qall = [], [], (U * C).mean(axis=1) * D * RHOS
    xs = np.linspace(p["x0"], p["L"] - 0.5, 120)
    qline, cline = [], []
    for xx in xs:
        i = int(np.argmin(abs(x - xx)))
        z, c, u = profile_above(s * D[i], C[i], U[i], p["a"], D[i])
        qline.append(np.trapezoid(u * c, z) * RHOS)
        cline.append(np.exp(np.interp(np.log(ZM), np.log(z), np.log(c))) * RHOS * 1e3)
    qline, cline = np.array(qline), np.array(cline)
    q_at = np.interp(xm, xs, qline)
    c_at = np.array([np.interp(xm, xs, cline[:, k]) for k in range(len(ZM))])      # [height, station]
    return dict(x=x, xs=xs, q=qline, c=cline, xm=xm, qm=d[:, 1] * p["qs_inf"], q_at=q_at, c_at=c_at,
                qall_at=np.interp(xm, x, qall), U=U, C=C, D=D, Nz=Nz)


# -------------------------------------------------------------- trench
# 15 degrees C (1.14e-6 m2/s); sigma' = 0.4 times the skin stress of the
# approach flow (van Rijn 1986b)
TR = dict(h=0.39, u=0.51, d50=1.6e-4, d90=2.0e-4, ws=0.013, ks=0.025, a=0.0125, xup=6.0, xdown=26.0, dx=0.1,
          Nz=20, dt=0.025, morFac=90.0, morStart=60.0, hours=15.0, por=0.4, nu=1.14e-6)
SIGMA = 0.4 * skin_stress(TR["h"], TR["u"], TR["d90"])

# Loads of the approach flow without factors (kg/s/m, at x = -2 m): with
# k-omega 0.0248 suspended and 0.00568 bedload, with the channel mixing
# 0.0272 and 0.00518, with k-omega and the mean stress alone 0.0210 and
# 0.00414. The factors give the measured feed, 0.03 and 0.01, as van Rijn
# set the constants of his formulas for these tests.
FEED = dict(fs=0.03 / 0.0248, fb=0.01 / 0.00568)
FEED_CM = dict(fs=0.03 / 0.0272, fb=0.01 / 0.00518)
FEED_MEAN = dict(fs=0.03 / 0.0210, fb=0.01 / 0.00414)


def trench_geometry(test):
    d = np.loadtxt(os.path.join(DATA, "van_rijn_trench_van_rijn_1986_fig16_initial.csv"), delimiter=",", comments="#")
    d = d[d[:, 0] == test]
    return d[:, 1], d[:, 2]


def trench_measured(test):
    d = np.loadtxt(os.path.join(DATA, "van_rijn_trench_van_rijn_1986_fig16_measured.csv"), delimiter=",", comments="#")
    d = d[d[:, 0] == test]
    return d[:, 1], d[:, 2]


def trench(case, test, p=TR, fs=1.0, fb=1.0, turbulence="kOmega", sigma=SIGMA, Nz=None):
    """fs, fb: factors on the reference concentration and the bedload;
    turbulence: kOmega or channelMixing; sigma: the standard deviation of
    the skin stress [Pa] (0: the mean stress alone)."""
    Nz = Nz or p["Nz"]
    xv, zv = trench_geometry(test)
    Nx = int(round((p["xup"] + p["xdown"]) / p["dx"]))
    xs = np.linspace(-p["xup"], p["xdown"], Nx + 1)
    hs = p["h"] + np.interp(xs, xv, zv)
    end = p["morStart"] + p["hours"] * 3600 / p["morFac"]
    sk = closure(p, pickup="reference", referenceHeight=p["a"], bedload="vanRijn", slopeFactor=1.0,
                 porosity=p["por"], pickupFactor=f"{fs:.4f}", bedloadFactor=f"{fb:.4f}", morFac=p["morFac"],
                 morStart=p["morStart"])
    if sigma > 0:
        sk["shearStressDeviation"] = f"{sigma:.4g}"
    channel(case, xs + p["xup"], hs, p["h"], p["u"], p["ks"], sed_dict(**sk), p["xup"] + p["xdown"], p["dx"], Nz,
            p["dt"], end, end / 2)
    if turbulence == "kOmega":
        k_omega(case, p["h"], p["u"], p["ks"], Nz)


def front(x, z, depth=0.03):
    """Upstream side of the deposit: where the bed is `depth` below the old
    bed level, coming from the deepest point."""
    i = int(np.argmax(z))
    return float(np.interp(depth, z[:i + 1], x[:i + 1]))


def trench_check(case, test, p=TR):
    Nz = layers(case, p["Nz"])
    Nx = int(round((p["xup"] + p["xdown"]) / p["dx"]))
    x = -p["xup"] + (np.arange(Nx) + 0.5) * p["dx"]
    xv, zv = trench_geometry(test)
    z0 = np.interp(x, xv, zv)
    t, B = series(case, Nx * Nz, "bedChange")
    beds = [(float(ti - p["morStart"]) * p["morFac"] / 3600, z0 - b.reshape(Nx, Nz)[:, 0]) for ti, b in zip(t, B)]
    xm, zm = trench_measured(test)
    zmod = np.interp(xm, x, beds[-1][1])
    tl = last(case)
    U = vec(case, tl, "U", Nx * Nz).reshape(Nx, Nz, 3)[:, :, 0]
    C = read_field(case, tl, "C", Nx * Nz).reshape(Nx, Nz)
    qb = vec(case, tl, "qBed", Nx * Nz).reshape(Nx, Nz, 3)[:, 0, 0] * RHOS
    i0 = int(np.argmin(abs(x + 2.0)))
    m = x > 2
    return dict(x=x, z0=z0, beds=beds, xm=xm, zm=zm, zmod=zmod, rms=float(np.sqrt(np.mean((zmod - zm) ** 2))),
                qs_up=(U[i0] * C[i0]).mean() * p["h"] * RHOS, qb_up=qb[i0],
                front=front(x[m], beds[-1][1][m]), front_m=front(xm, zm), deep=beds[-1][1].max(), deep_m=zm.max(),
                mean=zmod.mean(), mean_m=zm.mean())


# ------------------------------------------------------------------ plot
def plot(root, out):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 3, figsize=(15, 7.8))
    p = PU
    a = ax[0, 0]
    runs = (("pickup_ref", "C3-", r"$\beta = 1$, damping (closure of the tests)"),
            ("pickup_nodamp", "C0--", r"$\beta = 1$, no damping"),
            ("pickup_1984", "C2:", r"$\beta = 1 + 2(w_s/u_*)^2$, no damping"),
            ("pickup_fun", "C1-.", "pick-up function at $2d_{50}$, as in 1986"))
    r = None
    for n, st, lab in runs:
        c = os.path.join(root, n)
        if finished(c):
            r = pickup_check(c)
            a.plot((r["xs"] - p["x0"]) / p["h"], r["q"], st, lw=1.3, label=lab)
    d = np.loadtxt(os.path.join(DATA, "van_rijn_pickup_flume_van_rijn_1986_fig3.csv"), delimiter=",", comments="#")
    a.plot(d[:, 0], d[:, 1] * p["qs_inf"], "ko", mfc="none", label="measured")
    a.set_xlim(0, 46); a.set_ylim(0, 0.17)
    a.set_xlabel(r"distance over the loose bed / depth"); a.set_ylabel(r"suspended load above $a$ [kg/s/m]")
    a.legend(fontsize=8, loc="upper left"); a.set_title("(a) pick-up flume: load", loc="left")
    a = ax[0, 1]
    cm = conc_measured()
    c = os.path.join(root, "pickup_ref")
    if finished(c):
        r = pickup_check(c)
    for k, (z, col) in enumerate(zip(ZM, ("C3", "C0", "C2", "C1"))):
        xm_, cm_ = cm[z]
        a.semilogy(xm_, cm_, "o", color=col, mfc="none")
        if r is not None:
            a.semilogy((r["xs"] - p["x0"]) / p["h"], r["c"][:, k], "-", color=col, lw=1.2, label=f"{z * 100:g} cm")
    a.set_xlim(0, 46); a.set_ylim(8, 1e4)
    a.set_xlabel(r"distance over the loose bed / depth"); a.set_ylabel(r"concentration [mg/l]")
    a.legend(fontsize=8, loc="lower right", title="above the bed", title_fontsize=8)
    a.set_title("(b) concentrations (lines: closure of the tests)", loc="left")
    a = ax[0, 2]
    for n, st, lab in (("pickup_ref10", "C0--", "10 layers"), ("pickup_ref", "C3-", "20 layers"),
                       ("pickup_ref40", "C2:", "40 layers")):
        c = os.path.join(root, n)
        if finished(c):
            rr = pickup_check(c)
            i = int(np.argmin(abs(rr["x"] - rr["xm"][-1])))
            zc = (np.arange(rr["Nz"]) + 0.5) / rr["Nz"] * rr["D"][i]
            a.semilogx(rr["C"][i] * RHOS * 1e3, zc * 100, st, marker=".", lw=1.2, label=lab)
    a.semilogx([cm[z][1][-1] for z in ZM], ZM * 100, "ko", mfc="none", label="measured")
    a.set_xlim(30, 1e5); a.set_ylim(0, 25)
    a.set_xlabel("concentration [mg/l]"); a.set_ylabel("height above the bed [cm]")
    a.legend(fontsize=8); a.set_title("(c) profile at 40 depths, cell values", loc="left")
    for k, a in zip((1, 2, 3), (ax[1, 0], ax[1, 1], ax[1, 2])):
        xv, zv = trench_geometry(k)
        a.plot(xv, -zv * 100, "k:", lw=1, label="initial bed")
        for n, st, lab in ((f"trench{k}", "C3-", r"$k$--$\omega$, fluctuating stress"),
                           (f"trench{k}_cm", "C0--", "channel mixing, fluctuating stress"),
                           (f"trench{k}_mean", "C2:", r"$k$--$\omega$, mean stress")):
            c = os.path.join(root, n)
            if finished(c):
                rr = trench_check(c, k)
                a.plot(rr["x"], -rr["beds"][-1][1] * 100, st, lw=1.2, label=lab)
        xm, zm = trench_measured(k)
        a.plot(xm, -zm * 100, "kx", ms=5, label="measured, 15 h")
        a.set_xlim(-1, 16); a.set_ylim(-19, 4)
        a.set_xlabel("$x$ [m]"); a.set_ylabel("bed level [cm]")
        a.set_title(f"({'cdef'[k]}) trench, test {k} (side slopes 1:{(3, 7, 10)[k - 1]})", loc="left")
        if k == 1:
            a.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    save(fig, out)


NAMES = dict(
    pickup_ref=lambda c: pickup(c),
    pickup_ref10=lambda c: pickup(c, Nz=10),
    pickup_ref40=lambda c: pickup(c, Nz=40),
    pickup_nodamp=lambda c: pickup(c, mixingDamping="none"),
    pickup_1984=lambda c: pickup(c, mixingDamping="none", beta="vanRijn"),
    pickup_fun=lambda c: pickup(c, "vanRijn", mixingDamping="none"),
    trench1=lambda c: trench(c, 1, **FEED), trench2=lambda c: trench(c, 2, **FEED), trench3=lambda c: trench(c, 3, **FEED),
    trench1_12=lambda c: trench(c, 1, Nz=12, **FEED),
    trench1_cm=lambda c: trench(c, 1, turbulence="channelMixing", **FEED_CM),
    trench2_cm=lambda c: trench(c, 2, turbulence="channelMixing", **FEED_CM),
    trench3_cm=lambda c: trench(c, 3, turbulence="channelMixing", **FEED_CM),
    trench1_mean=lambda c: trench(c, 1, sigma=0.0, **FEED_MEAN),
)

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
        cm = conc_measured()
        print("pick-up flume, measured: load at x/d 4, 10, 20, 40: " + ", ".join(f"{q:.4f}" for q in
              np.loadtxt(os.path.join(DATA, "van_rijn_pickup_flume_van_rijn_1986_fig3.csv"), delimiter=",", comments="#")[:, 1] * PU["qs_inf"]))
        print("   concentrations at 40 d (1.5, 2.5, 5, 10 cm): " + ", ".join(f"{cm[z][1][-1]:.0f}" for z in ZM) + " mg/l")
        for n in ("pickup_ref", "pickup_ref10", "pickup_ref40", "pickup_nodamp", "pickup_1984", "pickup_fun"):
            c = os.path.join(root, n)
            if finished(c):
                r = pickup_check(c)
                ratio = r["c_at"] / np.array([cm[z][1] for z in ZM])
                print(f"{n} ({r['Nz']} layers): load above a: " + ", ".join(f"{q:.4f}" for q in r["q_at"]) +
                      f"; of all cells at 40 d {r['qall_at'][-1]:.4f}; relative to 40 d: " + ", ".join(f"{q / r['q_at'][-1]:.2f}" for q in r["q_at"]))
                print("   concentrations at 40 d: " + ", ".join(f"{v:.0f}" for v in r["c_at"][:, -1]) +
                      " mg/l; model/measured over the 16 points: mean " + f"{np.exp(np.mean(np.log(ratio))):.2f}, range {ratio.min():.2f} to {ratio.max():.2f}")
        print(f"trench: sigma' = {SIGMA:.3f} Pa; measured feed 0.03 and 0.01 kg/s/m")
        for n in ("trench1", "trench2", "trench3", "trench1_12", "trench1_cm", "trench2_cm", "trench3_cm", "trench1_mean"):
            c = os.path.join(root, n)
            if finished(c):
                k = int(n[6])
                r = trench_check(c, k)
                print(f"{n}: {r['beds'][-1][0]:.1f} h, approach loads {r['qs_up']:.4f} and {r['qb_up']:.4f} kg/s/m; front {r['front']:.2f} m "
                      f"(measured {r['front_m']:.2f}), deepest {r['deep'] * 1e3:.0f} mm ({r['deep_m'] * 1e3:.0f}), mean depth at the "
                      f"measured points {r['mean'] * 1e3:.0f} mm ({r['mean_m'] * 1e3:.0f}), rms {r['rms'] * 1e3:.0f} mm")
        if len(sys.argv) > 3:
            plot(root, sys.argv[3])
