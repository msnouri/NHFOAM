#!/usr/bin/env python3
"""Open-channel flow through submerged rigid stems: runs R31 and R32 of
Shimizu & Tsujimoto (1994), the calibration of the canopy turbulence of
Ma et al. (2013, section 5).

A periodic column of 16 cells (dx = 2 cm) and 50 uniform layers, driven to
the measured depth-averaged velocity u0 (meanVelocityForce; with
drive="slope" by g S of the reported energy slope S instead), k-epsilon
with the canopy terms of
Lopez & Garcia (2001): C_fk Pv in the k and C_fe eps/k Pv in the epsilon
equation, Pv = (C_D lambda/2) |u|^3 (vegetation dictionary, Cfk and Cfe).
The slope reported for the runs does not balance the measured profiles:
the measured stress at the top of the canopy needs about twice that slope
above it, and the pressure gradient the force needs is reported.
Measured profiles and the NHWAVE curves are read from Figs. 1 and 4 of Ma
et al. (2013) by digitize_ma2013_2014.py (data directory, not in the
repository).

    canopy.py build <root>
    canopy.py table <root> <data>
    canopy.py plot <out> <root> <data>
"""
import os
import sys
import numpy as np
import make_case as mc
import structures

# h [m], canopy height [m], lambda = N b [1/m], u0 [m/s], energy slope
# (Ma et al. 2013 fitted C_fe = 1.28 for R31 and 1.33 for R32)
RUNS = {
    "R31": dict(h=0.0631, hv=0.041, lam=10.0, u0=0.1121, S=1.63e-3),
    "R32": dict(h=0.0747, hv=0.041, lam=10.0, u0=0.1387, S=2.13e-3),
}
CD = 1.2
CFE = 1.85          # default of the solver (vegetation, Cfe)
NX, NZ, DX = 16, 50, 0.02


def case_dir(root, run, Cfe=None, Cfk=1.0, model="kEpsilon"):
    tag = run if Cfe is None else f"{run}_Cfe{Cfe:g}"
    if Cfk != 1.0:
        tag += f"_Cfk{Cfk:g}"
    if model != "kEpsilon":
        tag += f"_{model}"
    return os.path.join(root, tag)


def build(case, run, Cfe=None, Cfk=1.0, model="kEpsilon", endTime=180.0, dt=0.005, drive="u0"):
    p = RUNS[run]
    Cfe = CFE if Cfe is None else Cfe
    h = p["h"]
    mc.blockmesh_flat(case, NX * DX, h, 0.01, NX, NZ)
    bm = os.path.join(case, "system/blockMeshDict")
    s = open(bm).read()
    s = s.replace("""    left
    {
        type wall;""", """    left
    {
        type cyclic;
        neighbourPatch right;""").replace("""    right
    {
        type wall;""", """    right
    {
        type cyclic;
        neighbourPatch left;""")
    open(bm, "w").write(s)
    mc.common_fields(case, walls=(), constraint_types=True)
    mc.constant_files(case)
    mc.system_files(case, endTime, dt, int(round(30.0 / dt)))
    # start from the depth-averaged velocity of the run
    u = open(os.path.join(case, "0/U")).read()
    open(os.path.join(case, "0/U"), "w").write(
        u.replace("internalField   uniform (0 0 0);", f"internalField   uniform ({p['u0']:g} 0 0);"))
    mc.rans_files(case, model=model, k0=1e-4, omega0=1.0, walls=())
    for f in os.listdir(os.path.join(case, "0")):
        path = os.path.join(case, "0", f)
        t = open(path).read()
        if "setConstraintTypes" not in t:
            open(path, "w").write(t.replace("boundaryField\n{\n",
                                            "boundaryField\n{\n    #includeEtc \"caseDicts/setConstraintTypes\"\n", 1))
    if drive == "slope":
        gS = 9.81 * p["S"]
        mc.write(case, "system/fvOptions", "dictionary", f"""
slope
{{
    type            vectorSemiImplicitSource;
    active          yes;

    vectorSemiImplicitSourceCoeffs
    {{
        selectionMode   all;
        volumeMode      specific;
        injectionRateSuSp
        {{
            U           (({gS:.6g} 0 0) 0);
        }}
    }}
}}
""")
    else:
        mc.write(case, "system/fvOptions", "dictionary", f"""
meanFlow
{{
    type            meanVelocityForce;
    active          yes;

    meanVelocityForceCoeffs
    {{
        selectionMode   all;
        fields          (U);
        Ubar            ({p['u0']:g} 0 0);
        relaxation      0.2;
    }}
}}
""")
    # Shimizu & Tsujimoto: stems 1 mm wide, 1 cm apart (lambda = 0.1/cm)
    bv = 0.001
    structures.append(case, f"""
vegetation
{{
    stems
    {{
        height    {p['hv']:g};
        density   {p['lam'] / bv:g};
        diameter  {bv:g};
        Cd        {CD:g};
        Cfk       {Cfk:g};
        Cfe       {Cfe:g};
    }}
}}
""")
    # the log keeps the pressure gradient of the force every 6000 steps
    mc.allrun(case, "blockMesh > log.blockMesh 2>&1\n"
              "NHFOAM 2>&1 | awk '/pressure gradient =/{n++; if (n % 6000 == 0) print; next} "
              "/FATAL|^End/{print}' > log.NHFOAM\n")


def read_internal(path):
    s = open(path).read().split("internalField")[1]
    if s.lstrip().startswith("uniform"):
        raise ValueError(path)
    n = int(s.split("(")[0].split()[-1])
    body = s.split("(", 1)[1]
    if "volVectorField" in open(path).read(2000):
        vals = body.replace("(", " ").replace(")", " ").split()[: 3 * n]
        return np.array(vals, float).reshape(n, 3)
    return np.array(body.split(")")[0].split(), float)[:n]


def last_time(case):
    ts = [d for d in os.listdir(case) if d.replace(".", "").isdigit() and d != "0"]
    return max(ts, key=float)


def profiles(case, run):
    """z/h at cell centres, u/u0, and -u'w'/u0^2 at the interfaces, for the
    middle column; u0 is the measured depth-averaged velocity.  Also the
    computed depth-averaged velocity."""
    p = RUNS[run]
    t = last_time(case)
    U = read_internal(os.path.join(case, t, "U"))
    nut = read_internal(os.path.join(case, t, "nut"))
    # cells are numbered x fastest, then z (blockMesh, one block)
    u = U[:, 0].reshape(NZ, NX).mean(axis=1)
    nu = nut.reshape(NZ, NX).mean(axis=1)
    dz = p["h"] / NZ
    zc = (np.arange(NZ) + 0.5) / NZ
    zi = np.arange(1, NZ) / NZ
    uw = 0.5 * (nu[1:] + nu[:-1]) * np.diff(u) / dz
    return dict(zc=zc, u=u / p["u0"], zi=zi, uw=uw / p["u0"] ** 2, ubar=u.mean(), time=float(t))


def load(data, name):
    return np.loadtxt(os.path.join(data, name))


def compare(case, run, data):
    r = profiles(case, run)
    out = dict(ubar=r["ubar"], u0=RUNS[run]["u0"])
    for q, z, v in (("u", r["zc"], r["u"]), ("uw", r["zi"], r["uw"])):
        lab = load(data, f"st_{run}_{q}_lab.txt")
        nhw = load(data, f"st_{run}_{q}_nhwave.txt")
        d = np.interp(lab[:, 1], z, v) - lab[:, 0]
        nh = nhw[np.argsort(nhw[:, 1])]
        dn = np.interp(lab[:, 1], nh[:, 1], nh[:, 0]) - lab[:, 0]
        ok = (lab[:, 1] >= nh[0, 1]) & (lab[:, 1] <= nh[-1, 1])
        out[q] = (float(np.sqrt(np.mean(d * d))), float(np.sqrt(np.mean(dn[ok] ** 2))))
        out[q + "_bias"] = float(np.mean(d))
    # peak of the Reynolds stress and its height
    lab = load(data, f"st_{run}_uw_lab.txt")
    i = np.argmax(r["uw"])
    out["uw_peak"] = (float(r["uw"][i]), float(r["zi"][i]), float(lab[:, 0].max()),
                      float(lab[np.argmax(lab[:, 0]), 1]))
    return out


def gradient(case):
    """Pressure gradient [m/s2] the force needs at the end of the run."""
    t = last_time(case)
    for l in open(os.path.join(case, t, "uniform", "meanFlowProperties")):
        if l.strip().startswith("gradient"):
            return float(l.split()[1].rstrip(";"))
    return float("nan")


def build_all(root):
    for run in RUNS:
        build(case_dir(root, run), run)
        build(case_dir(root, run, 1.33), run, Cfe=1.33)
        build(case_dir(root, run, 0.0, Cfk=0.0), run, Cfk=0.0, Cfe=0.0)
        build(case_dir(root, run, model="kOmegaSST"), run, model="kOmegaSST")


def table(root, data):
    for name in sorted(os.listdir(root)):
        case = os.path.join(root, name)
        run = name.split("_")[0]
        if run not in RUNS or not os.path.isdir(case):
            continue
        try:
            c = compare(case, run, data)
        except Exception as e:      # noqa: BLE001
            print(f"{name:24s} {e}")
            continue
        G = gradient(case)
        print(f"{name:24s} dp/dx/rho {G:.4f} m/s2 (S {G / 9.81:.2e}, reported {RUNS[run]['S']:.2e})  "
              f"rms u/u0 {c['u'][0]:.3f} (NHWAVE {c['u'][1]:.3f}) bias {c['u_bias']:+.3f}  "
              f"rms uw {c['uw'][0]:.4f} (NHWAVE {c['uw'][1]:.4f}) bias {c['uw_bias']:+.4f}  "
              f"peak {c['uw_peak'][0]:.4f} at {c['uw_peak'][1]:.3f} (meas {c['uw_peak'][2]:.4f} at {c['uw_peak'][3]:.3f})")


def plot(out, root, data):
    import matplotlib.pyplot as plt
    from latex_style import use_latex, save
    use_latex()
    fig, axs = plt.subplots(1, 4, figsize=(7.0, 3.1), sharey=True)
    for j, run in enumerate(("R31", "R32")):
        p = RUNS[run]
        for k, q in enumerate(("u", "uw")):
            ax = axs[2 * j + k]
            lab = load(data, f"st_{run}_{q}_lab.txt")
            nhw = load(data, f"st_{run}_{q}_nhwave.txt")
            ax.plot(lab[:, 0], lab[:, 1], "o", mfc="none", ms=3.5, color="k", label="measured")
            ax.plot(nhw[:, 0], nhw[:, 1], "--", color="0.45", lw=1, label="NHWAVE")
            for name, sty, col, lbl in ((run, "-", "C0", r"$k$--$\varepsilon$, $C_{f\varepsilon} = 1.85$"),
                                        (f"{run}_Cfe1.33", "-.", "C3", r"$C_{f\varepsilon} = 1.33$"),
                                        (f"{run}_Cfe0_Cfk0", ":", "C2", "no canopy terms")):
                case = os.path.join(root, name)
                if not os.path.isdir(case):
                    continue
                r = profiles(case, run)
                z, v = (r["zc"], r["u"]) if q == "u" else (r["zi"], r["uw"])
                ax.plot(v, z, sty, color=col, lw=1.2, label=lbl)
            ax.axhline(p["hv"] / p["h"], color="0.6", lw=0.6)
            ax.set_xlabel(r"$u/u_0$" if q == "u" else r"$-\overline{u'w'}/u_0^2$")
            ax.set_ylim(0, 1)
            ax.set_xlim(0, 2.0 if q == "u" else 0.085)
            ax.set_title(f"{run} ($h_v/h = {p['hv'] / p['h']:.2f}$)", fontsize=8)
    axs[0].set_ylabel(r"$z/h$")
    h, l = axs[0].get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.legend(h, l, loc="lower center", ncol=5, fontsize=7, frameon=False)
    save(fig, out)


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build_all(sys.argv[2])
    elif sys.argv[1] == "table":
        table(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == "plot":
        plot(sys.argv[2], sys.argv[3], sys.argv[4])
