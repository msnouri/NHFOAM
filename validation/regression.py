#!/usr/bin/env python3
"""Regression suite: short NHFOAM runs whose gauge records are compared with
stored references (regression_ref.json), plus parallel and restart checks.

usage: regression.py [--update] [--np N] [--keep] <workDir> [case ...]

    --update   store the results as the new references
    --np N     processors of the parallel check (default 2; 0: skip it)

Each case writes a fingerprint: for up to 8 gauges the elevation at the end
and its maximum and minimum over the run (and the same of the bed shear
stress, of the skin friction of the sediment and of the suspended load
where a case records them), the shoreline (wetting and drying
runs), the water volume change of closed runs, and the mean, spread and
range of the scalar fields S, C, bedChange, k and nut where a case writes
them.  A case passes when every
number is within its absolute tolerance of the reference.  On one machine
the runs repeat to round-off; the tolerances allow for other compilers and
platforms, and are wide for the breaking cases, where the on/off breaking
flags turn a perturbation of 1e-10 into millimetres within seconds.  Six checks need
no reference: the parallel run (decomposePar, mpirun) and the restart (run
to half time, restart from the written fields) must reproduce the serial,
continuous run to round-off, the recorded bed shear stress must be the
one of the recorded velocity of the bottom layer (a slip bed with the
quadratic friction, and a no-slip bed without a turbulence model), and the
recorded skin friction of the sediment under waves (skinFriction wave)
must be the one of its law applied to the recorded velocity of the bottom
cell, a law that must give the log law for a steady velocity and the wave
friction factor under a sinusoid, and the suspended load with the
near-bed mixing of the waves (waveMixing) must be that of a column that
resolves the profile above the reference level, with a bottom-cell
integral that gives the Rouse and the exponential profile, and the record
of the concentration at heights above the bed must be the profile that
the bottom cell carries and keep the balance of the load.  The
OpenFOAM environment must be sourced and
NHFOAM built; gmsh is needed for the unstructured case (skipped without it).
Run time: about 13 minutes with the checks (7 for the cases).  The copies
of the restart and parallel checks are removed as each has passed, so the
suite needs the room of the cases and of one copy (--keep keeps them).
"""
import json, os, re, shutil, subprocess, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_case as mc
import wetdry

REF = os.path.join(HERE, "regression_ref.json")
SEDWAVE_X = [1.975, 5.975, 7.975]       # gauges of sedwave, at column centres
SEDIRR_SETTING = "c"                     # setting of wave_concentration.py for sedirr


# ------------------------------------------------------------------ cases
def c_standing(case):
    mc.standing_case(case, kh=1.0, nLayers=3, Nx=32, nPeriods=2, stepsPerPeriod=100)


def c_solitary(case):
    mc.solitary_case(case, H=0.1, h=1.0, nLayers=5, dx=0.1, dt=0.02, L=30.0, x0=5.0,
                     endTime=4.0)


def c_bar_bc(case):
    # gauges near the wavemaker: the waves reach about 8 m in 10 s
    mc.bar_case(case, nLayers=5, dx=0.04, dt=0.01, endTime=10.0, H=0.041, T=1.01,
                wavemaker="bc", returnCurrent=True, gauges=[1.5, 3.0, 4.5])


def c_irregular(case):
    import wavemaker as wm
    wm.DX, wm.NZ = 0.04, 5
    wm.flume(case, 10.0, 8.0, [1.0, 3.0, 5.0], zones=[wm.zone("outlet", 7, 10)],
             left=wm.bc("left", wm.IRR, ramp=1.5))


def c_second(case):
    # the same waves with their bound long waves (secondOrder)
    import wavemaker as wm
    wm.DX, wm.NZ = 0.04, 5
    wm.flume(case, 10.0, 8.0, [1.0, 3.0, 5.0], zones=[wm.zone("outlet", 7, 10)],
             left=wm.bc("left", wm.IRR + "\n        secondOrder yes;", ramp=1.5))


def c_dambreak(case):
    wetdry.dambreak(case, dx=0.05, nz=3, tend=1.0)


def c_runup(case):
    wetdry.runup_nhfoam(case, Cd=0.0, tstar_end=30.0)


# The three tk cases keep the bed of their references, the 1:35 slope from
# x_TK = 0 (wetdry.TK_TOE is the measured bed since README 6.31).
def c_tk(case):
    wetdry.tingkirby(case, nz=5, dx=0.05, dt=0.01, nPeriods=6, brk_model="hybrid",
                     alpha=0.6, beta=0.3, x_toe=0.0,
                     brk_extra="\n    betaFinal   0.15;\n    Tstar       5;\n    delta       1.2;")


def c_tkw(case):
    # the default set: the whole broken wave hydrostatic, with the mixing
    # length of the depth and SWASH's cap
    wetdry.tingkirby(case, nz=5, dx=0.05, dt=0.01, nPeriods=6, brk_model="hybrid",
                     alpha=0.6, beta=0.3, brk_defaults=True, x_toe=0.0)


def c_tkb(case):
    # tkw with the blended convection scheme (README 6.18)
    wetdry.tingkirby(case, nz=5, dx=0.05, dt=0.01, nPeriods=6, brk_model="hybrid",
                     alpha=0.6, beta=0.3, brk_defaults=True, x_toe=0.0,
                     conv="Gauss localBlended filteredLinear2V 0.2 0 limitedLinearV 1")


def c_tkr(case):
    # tkw with the eddy viscosity that grows after breaking and the roller
    # stress (README 6.32)
    wetdry.tingkirby(case, nz=5, dx=0.05, dt=0.01, nPeriods=6, brk_model="hybrid",
                     alpha=0.6, beta=0.3, brk_defaults=True, x_toe=0.0,
                     brk_extra="\n    verticalViscosity 0.01;\n    rollerStress 1;")


def c_tkq(case):
    # tkr with the mass flux of the roller (README 6.34)
    wetdry.tingkirby(case, nz=5, dx=0.05, dt=0.01, nPeriods=6, brk_model="hybrid",
                     alpha=0.6, beta=0.3, brk_defaults=True, x_toe=0.0,
                     brk_extra="\n    verticalViscosity 0.01;\n    rollerStress 1;"
                               "\n    rollerFlux 0.9;")


def c_tkn(case):
    # tkw with the blended convection scheme and the time scheme
    # nhCrankNicolson 1 1 (README 6.40)
    wetdry.tingkirby(case, nz=5, dx=0.05, dt=0.01, nPeriods=6, brk_model="hybrid",
                     alpha=0.6, beta=0.3, brk_defaults=True, x_toe=0.0,
                     conv="Gauss localBlended filteredLinear2V 0.2 0 limitedLinearV 1")
    f = os.path.join(case, "system", "fvSchemes")
    txt = open(f).read()
    assert "backward 1" in txt
    open(f, "w").write(txt.replace("backward 1", "nhCrankNicolson 1 1"))


def c_tkm(case):
    # tkq with the momentum flux of the roller (README 6.36)
    wetdry.tingkirby(case, nz=5, dx=0.05, dt=0.01, nPeriods=6, brk_model="hybrid",
                     alpha=0.6, beta=0.3, brk_defaults=True, x_toe=0.0,
                     brk_extra="\n    verticalViscosity 0.01;\n    rollerStress 1;"
                               "\n    rollerFlux 0.9;\n    rollerMomentum 1;")


def c_tkk(case):
    # tkw with the k-omega closure, the turbulence of the breaking fronts
    # through the surface with its length scale and a surface free of
    # tangential stress (README 6.42, 6.44)
    wetdry.tingkirby(case, nz=5, dx=0.05, dt=0.01, nPeriods=6, brk_model="hybrid",
                     alpha=0.6, beta=0.3, brk_defaults=True, x_toe=0.0, Cd=0,
                     rans=dict(model="kOmegaLF"), stress_free=True,
                     brk_extra="\n    kSurfaceFlux 0.1;\n    kSurfaceLength 3;")


def c_tkbed(case):
    # the k-omega closure on a no-slip bed with the quadratic friction as
    # well, and the velocity and the bed shear stress at three gauges
    # (README 6.45)
    wetdry.tingkirby(case, nz=5, dx=0.05, dt=0.01, nPeriods=6, brk_model="hybrid",
                     alpha=0.6, beta=0.3, brk_defaults=True, x_toe=0.0, Cd=0.006,
                     rans=dict(model="kOmegaLF"), gauges=[2.0, 6.0, 8.0],
                     records=True)


def c_sedwave(case, **kw):
    # sand under the waves with the skin friction of the wave boundary layer
    # (skinFriction wave), its record at three gauges (README 6.46)
    wetdry.tingkirby(case, nz=5, dx=0.05, dt=0.01, nPeriods=6, brk_model="hybrid",
                     alpha=0.6, beta=0.3, brk_defaults=True, x_toe=0.0, Cd=0.006,
                     gauges=SEDWAVE_X, records=True,
                     sediment=dict(d50=2e-4, bedload="vanRijn", bedChange="no",
                                   skinFriction="wave", wavePeriod=wetdry.TK_T, **kw))


def c_sedmix(case):
    # the same with the reference concentration of van Rijn 1 cm above the
    # bed and the near-bed mixing of the waves (waveMixing), with the record
    # of the suspended load at the gauges (README 6.47)
    c_sedwave(case, pickup="reference", waveMixing="yes")


def c_sedirr(case):
    # sand under irregular waves in a flat flume, the wave flume of Lesser
    # et al. (2004) of README 6.48 for twelve peak periods: JONSWAP waves
    # of the boundary wavemaker, the reference concentration at half van
    # Rijn's ripple roughness from his time-averaged effective stress
    # (referenceStress timeAveraged, README 6.49), the near-bed mixing with
    # the amplitude of the significant wave (waveMixingAmplitude
    # significant) and the record of the concentration at heights above
    # the bed
    import wave_concentration as wc
    wc.flume(case, "lesser", SEDIRR_SETTING, 5, periods=12)


def c_veg(case):
    # waves over rigid stems (README 5.12), shortened
    import resistance
    resistance.vegetation(case, 0.3, dict(resistance.VEG, L=24.0, sponge=6.0, endTime=20.0, tStat=15.0))


def c_por(case):
    # long waves through a porous block (README 5.12), shortened
    import resistance
    resistance.porous(case, 2.0, dict(resistance.POR, x0=20.0, x1=21.0, L=40.0, sponge=15.0,
                                      endTime=40.0, tStat=30.0))


def c_canopy(case):
    # channel flow through submerged stems with k-epsilon and the canopy
    # terms (README 6.35, run R31), shortened
    import canopy
    canopy.build(case, "R31", endTime=10.0, dt=0.01)
    set_dict(case, "system/controlDict", "writeInterval", 1000)


def c_porke(case):
    # long waves through a porous block with k-epsilon and the turbulence
    # of the pores (README 6.35)
    c_por(case)
    mc.rans_files(case, model="kEpsilon", k0=1e-6, omega0=1.0, noslip_bottom=False)


def c_lock(case):
    # lock exchange with salinity, buoyancy and the Smagorinsky model (README 5.13), shortened
    import stratified
    stratified.lock(case, dict(stratified.LOCK, L=1.5, Nx=100, Nz=20, endTime=4.0), les=True)


def c_twoscal(case):
    # lock exchange driven by salinity and temperature together (README 5.16)
    import two_scalars
    two_scalars.small(case)


def c_current(case):
    # waves on an opposing current over a slope (README 5.14), shortened
    import wave_current
    wave_current.shoal(case, -0.05, dict(wave_current.SHOAL, x1=3.0, x2=6.0, L=12.0, sponge=3.0,
                                         endTime=16.0, ramp=4.0, dx=0.04, Nz=5, dt=0.02))


def c_spread(case):
    # short-crested waves with their bound long waves between periodic sides (README 6.26)
    import directional
    directional.small(case)


def c_nest(case):
    # a long wave from station records of eta and u (README 3, 6.23)
    import nesting
    nesting.synthetic(case)


def c_sedsusp(case):
    # pick-up, settling and mixing of suspended sediment (README 5.15), shortened
    import sediment
    sediment.entrain(case, dict(sediment.ENT, L=10.0, x0=2.0, endTime=30.0, ramp=5.0), Nz=10)


def c_sedbed(case):
    # bedload and bed change: a migrating hump (README 5.15), shortened
    import sediment
    sediment.hump(case, dict(sediment.HUMP, L=8.0, x0=3.0, dx=0.1, sig=0.6, endTime=50.0, ramp=10.0,
                             morStart=25.0))


def c_vanrijn(case):
    # channel flow with van Rijn's mixing, reference concentration and bedload over a trench (README 6.24)
    import van_rijn
    van_rijn.trench(case, 3, dict(van_rijn.TR, xup=2.0, xdown=8.0, Nz=10, dt=0.04, morStart=20.0, hours=0.5))


def c_kw(case):
    wetdry.tingkirby(case, nz=10, dx=0.05, dt=0.01, nPeriods=1, breaking=False,
                     rans=dict(model="kOmegaLF"), x_toe=0.0)


def c_uplift(case):
    mc.uplift_case(case)
    cd = os.path.join(case, "system/controlDict")
    txt = open(cd).read()
    end = float(re.search(r"\nendTime\s+([^;]+);", txt).group(1))
    open(cd, "w").write(re.sub(r"\nendTime\s+[^;]+;", f"\nendTime         {0.25 * end:.6g};", txt))


def c_strip(case):
    import unstructured
    unstructured.runup_strip(case, W=0.08, lc=0.04, tstar_end=20.0, dt=0.004)


def c_ts_eta(case):
    # solitary wave (H/h = 0.3) from the record of its elevation at the inflow
    import timeseries_input as ti
    ti.flat_case(case, "eta", Hh=0.3, dx=0.04, nz=3, dt=0.01, endTime=5.0)


def c_ts_paddle(case):
    # the same wave from a piston-paddle record, without absorption
    import timeseries_input as ti
    ti.flat_case(case, "paddle", Hh=0.3, dx=0.04, nz=3, dt=0.01, endTime=5.0)


# Gauges of c_gaugelin: (x, y); gE on the processor boundary of the
# parallel check (12 of the 24 columns), gF at a column centre, gG outside
GAUGELIN_PB = 0.48 + 2 * 0.72 / 14
GAUGELIN = {"gA": (0.3, 0.17), "gB": (0.48, 0.31), "gC": (0.61, 0.0),
            "gD": (1.2, 0.6), "gE": (GAUGELIN_PB, 0.27), "gF": (0.024, 0.0242910206728), "gG": (1.3, 0.3)}


def c_gaugelin(case):
    """A closed basin, 1.2 m by 0.6 m and 0.3 m deep, with an oblique
    standing wave on columns of two widths in x (4.8 and 5.1 cm) and graded
    in y, and its elevation interpolated linearly at the gauges
    (gaugeInterpolation linear, README 6.50)"""
    gt = "\n".join(f"    {n}    ({x:.12g} {y:.12g} 0);" for n, (x, y) in GAUGELIN.items())
    mc.constant_files(case, nh_extra=f"""
gaugeInterpolation  linear;

gauges
{{
{gt}
}}
""")
    mc.system_files(case, endTime=1.0, deltaT=0.01, writeInterval=100)
    mc.blockmesh_profile(case, [0.0, 0.48, 1.2], [0.3, 0.3, 0.3], 0.6, 0.05, 3, Ny=10, ygrade=1.5)
    mc.common_fields(case, walls=("left", "right", "axis", "side"), empty=False)
    mc.write(case, "system/nhSetWavesDict", "dictionary", """
type            standing;
amplitude       0.003;
wavelength      0.8;
origin          (0.1 0.05 0);
direction       (0.8660254 0.5 0);
""")
    mc.allrun(case, """
    runApplication blockMesh
    runApplication nhSetWaves
    runApplication NHFOAM
    """)


# Grid and record times of c_bedfile, uneven on purpose
BEDFILE_X = [0.1, 0.25, 0.35, 0.5, 0.7, 0.85, 1.0]
BEDFILE_Y = [0.05, 0.15, 0.3, 0.45, 0.55]
BEDFILE_T = [0.0, 0.1, 0.25, 0.5, 0.7]


def bedfile_records():
    """A mound that grows and moves in x (zero on the edges of the grid)."""
    X, Y = np.meshgrid(BEDFILE_X, BEDFILE_Y)
    recs = []
    for t in BEDFILE_T:
        a = 0.005 + 0.015 * (t / 0.7) ** 2
        r = a * np.exp(-((X - 0.4 - 0.3 * t) / 0.15) ** 2 - ((Y - 0.3) / 0.12) ** 2)
        r[0, :] = r[-1, :] = r[:, 0] = r[:, -1] = 0.0
        recs.append(r)
    return recs


def c_bedfile(case):
    """The basin of gaugelin with a bed displacement read from files
    (bottomMotion type file, README 6.51): a mound on a grid of 7 by 5
    uneven points, five records at uneven times, pchip in time, held after
    the last record (0.7 s) and zero outside the grid."""
    from bed_file import write_bed
    mc.constant_files(case, nh_extra="""
gauges
{
    g0    (0.3 0.3 0);
    g1    (0.6 0.3 0);
    g2    (0.9 0.1 0);
    g3    (1.1 0.5 0);
}

bottomMotion
{
    type        file;
    directory   "constant/bottomMotion";
}
""")
    mc.system_files(case, endTime=1.0, deltaT=0.01, writeInterval=20, libs=True)
    # all the digits of the mesh, for the check against the files
    set_dict(case, "system/controlDict", "writePrecision", 17)
    mc.blockmesh_profile(case, [0.0, 0.48, 1.2], [0.3, 0.3, 0.3], 0.6, 0.05, 3, Ny=10, ygrade=1.5)
    mc.common_fields(case, walls=("left", "right", "axis", "side"), empty=False)
    p = os.path.join(case, "0/U")
    txt = open(p).read()
    old = "    bottom\n    {\n        type            slip;\n    }"
    assert old in txt
    open(p, "w").write(txt.replace(old, "    bottom\n    {\n        type            nhMovingSlipVelocity;\n"
                                        "        value           uniform (0 0 0);\n    }"))
    write_bed(os.path.join(case, "constant", "bottomMotion"), BEDFILE_X, BEDFILE_T, bedfile_records(),
              y=BEDFILE_Y)
    mc.allrun(case, """
    runApplication blockMesh
    runApplication NHFOAM
    """)


CASES = {
    "standing": (c_standing, 1e-8),
    "solitary": (c_solitary, 1e-7),
    "bar_bc": (c_bar_bc, 1e-6),
    "irregular": (c_irregular, 1e-6),
    "second": (c_second, 1e-6),
    "dambreak": (c_dambreak, 1e-6),
    "runup": (c_runup, 1e-3),
    "tk": (c_tk, 5e-3),
    "tkw": (c_tkw, 5e-3),
    "tkb": (c_tkb, 5e-3),
    "tkr": (c_tkr, 5e-3),
    "tkq": (c_tkq, 5e-3),
    "tkm": (c_tkm, 5e-3),
    "tkn": (c_tkn, 5e-3),
    "tkk": (c_tkk, 5e-3),
    "tkbed": (c_tkbed, 5e-3),
    "sedwave": (c_sedwave, 5e-3),
    "sedmix": (c_sedmix, 5e-3),
    "sedirr": (c_sedirr, 5e-3),
    "veg": (c_veg, 1e-6),
    "por": (c_por, 1e-6),
    "canopy": (c_canopy, 1e-6),
    "porke": (c_porke, 1e-6),
    "lock": (c_lock, 1e-6),
    "twoscal": (c_twoscal, 1e-6),
    "current": (c_current, 1e-6),
    "spread": (c_spread, 1e-6),
    "nest": (c_nest, 1e-6),
    "sedsusp": (c_sedsusp, 1e-6),
    "sedbed": (c_sedbed, 1e-6),
    "vanrijn": (c_vanrijn, 1e-6),
    "kw": (c_kw, 1e-5),
    "uplift": (c_uplift, 1e-8),
    "strip": (c_strip, 1e-4),
    "ts_eta": (c_ts_eta, 1e-6),
    "ts_paddle": (c_ts_paddle, 1e-6),
    "gaugelin": (c_gaugelin, 1e-8),
    "bedfile": (c_bedfile, 1e-8),
}


# ------------------------------------------------------------------ running
def run(case, cmd, log):
    with open(os.path.join(case, log), "w") as f:
        r = subprocess.run(cmd, cwd=case, stdout=f, stderr=subprocess.STDOUT)
    return r.returncode == 0


def run_case(case):
    """Mesh, initial conditions and NHFOAM, as the case's Allrun would."""
    allrun = open(os.path.join(case, "Allrun")).read() if os.path.exists(
        os.path.join(case, "Allrun")) else ""
    if "blockMesh" in allrun and not os.path.exists(os.path.join(case, "constant/polyMesh/points")):
        if not run(case, ["blockMesh"], "log.blockMesh"):
            return False
    if "nhSetWaves" in allrun and not run(case, ["nhSetWaves"], "log.nhSetWaves"):
        return False
    return run(case, ["NHFOAM"], "log.NHFOAM")


def set_dict(case, rel, key, value):
    p = os.path.join(case, rel)
    txt = open(p).read()
    new, n = re.subn(rf"\n{key}\s+[^;]+;", f"\n{key}    {value};", txt)
    if n == 0:
        new = txt.replace("\napplication", f"\n{key}    {value};\n\napplication", 1)
    open(p, "w").write(new)


# ------------------------------------------------------------------ fingerprints
def gauge_file(case, start="0"):
    return os.path.join(case, "postProcessing/gauges", start, "eta.dat")


def fingerprint(case):
    out = {}
    gf = gauge_file(case)
    if os.path.exists(gf):
        d = np.loadtxt(gf, comments="#", ndmin=2)
        n = d.shape[1] - 1
        idx = np.unique(np.linspace(0, n - 1, min(n, 8)).round().astype(int))
        for i in idx:
            e = d[:, i + 1]
            out[f"g{i}_end"] = float(e[-1])
            out[f"g{i}_max"] = float(e.max())
            out[f"g{i}_min"] = float(e.min())
    for name, key, step in (("tauBed.dat", "tau", 2), ("tauSkin.dat", "skin", 4)):
        tf = os.path.join(os.path.dirname(gf), name)
        if os.path.exists(tf):
            # bed shear stress of the flow and skin friction of the sediment
            # at the gauges (x components) in 1e-3 m2/s2
            s = 1e3 * np.loadtxt(tf, comments="#", ndmin=2)[:, 1::step]
            for i in range(min(s.shape[1], 8)):
                out[f"{key}{i}_end"] = float(s[-1, i])
                out[f"{key}{i}_max"] = float(s[:, i].max())
                out[f"{key}{i}_min"] = float(s[:, i].min())
    lf = os.path.join(os.path.dirname(gf), "sedLoad.dat")
    if os.path.exists(lf):
        # suspended load of the gauge columns in 1e-4 m
        s = 1e4 * np.loadtxt(lf, comments="#", ndmin=2)[:, 1::4]
        for i in range(min(s.shape[1], 8)):
            out[f"load{i}_end"] = float(s[-1, i])
            out[f"load{i}_max"] = float(s[:, i].max())
    cf = os.path.join(os.path.dirname(gf), "sedConc.dat")
    if os.path.exists(cf):
        # concentration at the heights of the record (the first ones of the
        # first gauge) in 1e-4 of the volume
        s = 1e4 * np.loadtxt(cf, comments="#", ndmin=2)[:, 1:]
        for i in range(min(s.shape[1], 8)):
            out[f"conc{i}_end"] = float(s[-1, i])
            out[f"conc{i}_max"] = float(s[:, i].max())
    sf = os.path.join(case, "postProcessing/wettingDrying/0/shoreline.dat")
    if os.path.exists(sf):
        s = np.loadtxt(sf, comments="#", ndmin=2)
        out["shore_max"] = float(s[:, 2].max())
        out["shore_end"] = float(s[-1, 2])
    for name in ("S", "C", "bedChange", "k", "nut"):
        times = [d for d in os.listdir(case) if re.fullmatch(r"[0-9.]+", d) and float(d) > 0
                 and os.path.exists(os.path.join(case, d, name))]
        if times:
            try:
                F = internal(case, max(times, key=float), name)
            except AttributeError:
                continue                                    # uniform field
            for k, v in (("mean", F.mean()), ("std", F.std()), ("max", F.max()), ("min", F.min())):
                out[f"{name}_{k}"] = float(v)
    log = open(os.path.join(case, "log.NHFOAM")).read()
    v = re.findall(r"water volume change = ([-0-9.eE+]+)", log)
    if v:
        out["volume_end"] = float(v[-1])
    return out


def internal(case, time, name):
    """Internal field values of a scalar field."""
    txt = open(os.path.join(case, time, name)).read()
    i = txt.index("internalField")
    m = re.search(r"nonuniform\s+List<scalar>\s*(\d+)\s*\(", txt[i:])
    a = i + m.end()
    return np.array(txt[a:txt.index(")", a)].split(), float)


def last_gauges(case, start):
    d = np.loadtxt(gauge_file(case, start), comments="#", ndmin=2)
    return d[-1, 0], d[-1, 1:]


# ------------------------------------------------------------------ checks
def mpirun(nproc):
    """mpirun with the options that Open MPI needs as root and on few cores;
    the mpirun of MPICH (as in the conda-forge OpenFOAM) takes none of them."""
    try:
        v = subprocess.run(["mpirun", "--version"], capture_output=True, text=True)
        v = v.stdout + v.stderr
    except OSError:
        v = ""
    extra = ["--allow-run-as-root", "--oversubscribe"] if ("Open MPI" in v or "OpenRTE" in v) else []
    return ["mpirun"] + extra + ["-np", str(nproc)]


# Tolerances of the parallel check for the elevation [m] and for the
# suspended load and the concentration at heights (of the largest value):
# the parallel runs differ from the serial ones by about 1e-7 m at the
# processor boundary, which grows over the 30 s of the irregular waves of
# sedirr to 3.5e-6 m at its gauge, next to that boundary (README 6.48)
PAR_TOL = {"sedirr": (1e-5, 1e-4)}
# Tolerance of the restart check for the elevation [m]: the restart of the
# three-dimensional gaugelin on OpenFOAM v2412 with the backward scheme
# differs from the continuous run by 1.8e-6 m at its end (by 3e-11 m on
# v1912, and not at all with Euler time steps on v2412; README 6.50), and
# bedfile, three-dimensional with a moving bottom, by 1.3e-5 m (by 7e-17 m
# on v1912; two-dimensional cases with a bottom read from files restart
# exactly on v2412; README 6.51)
RESTART_TOL = {"gaugelin": 1e-5, "bedfile": 5e-5}


def check_parallel(work, base, nproc, build=None):
    """A tk case (breaking, wetting and drying) on nproc processors."""
    etol, ltol = PAR_TOL.get(os.path.basename(base), (1e-6, 1e-5))
    case = base + "_par"
    shutil.rmtree(case, ignore_errors=True)
    (build or c_tk)(case)
    mc.write(case, "system/decomposeParDict", "dictionary", f"""numberOfSubdomains {nproc};
method          structured;     // whole columns on one processor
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
    if not run(case, ["blockMesh"], "log.blockMesh"):
        return False, "blockMesh failed"
    if "nhSetWaves" in open(os.path.join(case, "Allrun")).read() and \
            not run(case, ["nhSetWaves"], "log.nhSetWaves"):
        return False, "nhSetWaves failed"
    if not run(case, ["decomposePar", "-force"], "log.decomposePar"):
        return False, "decomposePar failed"
    t0 = time.time()
    ok = run(case, mpirun(nproc) + ["NHFOAM", "-parallel"], "log.NHFOAM")
    wall = time.time() - t0
    if not ok:
        return False, "parallel run failed"
    ts, es = last_gauges(base, "0")
    tp, ep = last_gauges(case, "0")
    diff = float(np.abs(es - ep).max())
    ok = abs(ts - tp) < 1e-9 and diff < etol
    msg = f"max |eta_serial - eta_parallel| at t = {tp:g} s: {diff:.2e} m"
    for name, what in (("tauBed.dat", "bed shear stress"), ("tauSkin.dat", "skin friction")):
        tf = os.path.join(os.path.dirname(gauge_file(base)), name)
        if os.path.exists(tf):
            # the records of the gauges, written by the master
            a = np.loadtxt(tf, comments="#", ndmin=2)
            b = np.loadtxt(os.path.join(os.path.dirname(gauge_file(case)), name),
                           comments="#", ndmin=2)
            n = 2 if name == "tauBed.dat" else 4
            cols = [1 + n * i + k for i in range((a.shape[1] - 1) // n) for k in (0, 1)]
            dtau = float(np.abs(a[-1, cols] - b[-1, cols]).max()) if a.shape == b.shape else np.inf
            ok = ok and dtau < 1e-7
            msg += f", {what} {dtau:.2e} m2/s2"
    lf = os.path.join(os.path.dirname(gauge_file(base)), "sedLoad.dat")
    if os.path.exists(lf):
        a = np.loadtxt(lf, comments="#", ndmin=2)[-1, 1::4]
        b = np.loadtxt(os.path.join(os.path.dirname(gauge_file(case)), "sedLoad.dat"),
                       comments="#", ndmin=2)[-1, 1::4]
        dload = float(np.abs(a - b).max() / np.abs(a).max())
        ok = ok and dload < ltol
        msg += f", suspended load {dload:.1e} of the largest"
    cf = os.path.join(os.path.dirname(gauge_file(base)), "sedConc.dat")
    if os.path.exists(cf):
        a = np.loadtxt(cf, comments="#", ndmin=2)[-1, 1:]
        b = np.loadtxt(os.path.join(os.path.dirname(gauge_file(case)), "sedConc.dat"),
                       comments="#", ndmin=2)[-1, 1:]
        dconc = float(np.abs(a - b).max() / np.abs(a).max())
        ok = ok and dconc < ltol
        msg += f", concentration at the heights {dconc:.1e} of the largest"
    return ok, f"{msg} ({wall:.0f} s wall)"


def check_restart(work, base, build=None):
    """A tk case run to half time, then restarted from the written fields."""
    case = base + "_rst"
    shutil.rmtree(case, ignore_errors=True)
    (build or c_tk)(case)
    cd = os.path.join(case, "system/controlDict")
    txt = open(cd).read()
    end = float(re.search(r"\nendTime\s+([^;]+);", txt).group(1))
    dt = float(re.search(r"\ndeltaT\s+([^;]+);", txt).group(1))
    half = round(0.5 * end / dt) * dt
    # the mesh as in the continuous run (blockMesh writes the points with
    # writePrecision: a different precision is a different mesh)
    if not run(case, ["blockMesh"], "log.blockMesh"):
        return False, "blockMesh failed"
    set_dict(case, "system/controlDict", "endTime", f"{half:.10g}")
    set_dict(case, "system/controlDict", "writeInterval", str(int(round(half / dt))))
    # exact restarts need the fields at full precision (17 digits, or binary)
    set_dict(case, "system/controlDict", "writePrecision", "17")
    if not run_case(case):
        return False, "first half failed"
    set_dict(case, "system/controlDict", "startFrom", "latestTime")
    set_dict(case, "system/controlDict", "endTime", f"{end:.10g}")
    if not run(case, ["NHFOAM"], "log.NHFOAM.restart"):
        return False, "restart failed"
    starts = sorted(os.listdir(os.path.join(case, "postProcessing/gauges")), key=float)
    ts, es = last_gauges(base, "0")
    tr, er = last_gauges(case, starts[-1])
    diff = float(np.abs(es - er).max())
    tname = f"{end:g}"
    dfield = float(np.abs(internal(base, tname, "eta") - internal(case, tname, "eta")).max())
    rtol = RESTART_TOL.get(os.path.basename(base), 1e-9)
    ok = abs(ts - tr) < 1e-9 and diff < rtol and dfield < rtol
    msg = (f"max |eta_continuous - eta_restart| at t = {tr:g} s: gauges {diff:.2e} m,"
           f" field {dfield:.2e} m")
    tf = os.path.join(os.path.dirname(gauge_file(base)), "tauSkin.dat")
    if os.path.exists(tf):
        # the skin friction of the sediment, which rests on running values
        # kept with the fields, and the concentration that it picks up
        a = np.loadtxt(tf, comments="#", ndmin=2)[-1, 1:]
        b = np.loadtxt(os.path.join(os.path.dirname(gauge_file(case, starts[-1])),
                                    "tauSkin.dat"), comments="#", ndmin=2)[-1, 1:]
        dskin = float(np.abs(a - b).max())
        dC = float(np.abs(internal(base, tname, "C") - internal(case, tname, "C")).max())
        ok = ok and dskin < 1e-10 and dC < 1e-9
        msg += f", skin friction {dskin:.2e} m2/s2, concentration {dC:.2e}"
        lf = os.path.join(os.path.dirname(tf), "sedLoad.dat")
        if os.path.exists(lf):
            a = np.loadtxt(lf, comments="#", ndmin=2)[-1, 1::4]
            b = np.loadtxt(os.path.join(os.path.dirname(gauge_file(case, starts[-1])),
                                        "sedLoad.dat"), comments="#", ndmin=2)[-1, 1::4]
            dload = float(np.abs(a - b).max() / np.abs(a).max())
            ok = ok and dload < 1e-8
            msg += f", suspended load {dload:.1e} of the largest"
        cf = os.path.join(os.path.dirname(tf), "sedConc.dat")
        if os.path.exists(cf):
            a = np.loadtxt(cf, comments="#", ndmin=2)[-1, 1:]
            b = np.loadtxt(os.path.join(os.path.dirname(gauge_file(case, starts[-1])),
                                        "sedConc.dat"), comments="#", ndmin=2)[-1, 1:]
            dconc = float(np.abs(a - b).max() / np.abs(a).max())
            ok = ok and dconc < 1e-8
            msg += f", concentration at the heights {dconc:.1e} of the largest"
    return ok, msg


def check_bed_stress(work):
    """The bed shear stress at the gauges (gaugeBedStress) against the
    velocity of the bottom layer (gaugeVelocity): on a slip bed with the
    quadratic friction it is Cd |u| u with the speed of the step before, and
    on a no-slip bed without a turbulence model nu u/z1, z1 half the height
    of the bottom cell."""
    out = []
    for name, Cd, noslip in (("bed_slip", 0.006, False), ("bed_noslip", 0.0, True)):
        case = os.path.join(work, name)
        shutil.rmtree(case, ignore_errors=True)
        wetdry.tingkirby(case, nz=5, dx=0.05, dt=0.01, nPeriods=3, brk_model="hybrid",
                         alpha=0.6, beta=0.3, brk_defaults=True, x_toe=0.0, Cd=Cd,
                         gauges=[2.0, 4.0], records=True)
        if noslip:
            f = os.path.join(case, "0", "U")
            txt = open(f).read()
            old = "    bottom\n    {\n        type            slip;\n    }"
            assert txt.count(old) == 1
            open(f, "w").write(txt.replace(
                old, "    bottom\n    {\n        type            noSlip;\n    }"))
        if not run_case(case):
            return False, f"{name}: run failed"
        d = os.path.dirname(gauge_file(case))
        e = np.loadtxt(os.path.join(d, "eta.dat"), comments="#", ndmin=2)
        u = np.loadtxt(os.path.join(d, "U.dat"), comments="#", ndmin=2)[:, 5::6]
        tau = np.loadtxt(os.path.join(d, "tauBed.dat"), comments="#", ndmin=2)[:, 1::2]
        if noslip:
            # depth of the gauge columns: the bed of tingkirby with x_toe = 0
            h = wetdry.tk_depth(np.array([2.0, 4.0]), 0.0)
            z1 = (h + e[:, 1:3]) / 10.0
            ref = 1e-6 * u / z1
            err = float(np.abs(tau - ref).max() / np.abs(ref).max())
            out.append((err < 0.01, f"no-slip bed {err:.1e} of nu u/z1"))
        else:
            ref = Cd * np.abs(u[:-1]) * u[1:]
            err = float(np.abs(tau[1:] - ref).max() / np.abs(ref).max())
            out.append((err < 1e-6, f"slip bed {err:.1e} of Cd |u| u"))
    return all(o for o, m in out), "largest difference: " + ", ".join(m for o, m in out)


def check_skin_friction(base):
    """The recorded skin friction of sedwave (skinFriction wave) against
    the same law applied to the recorded velocity of the bottom cell
    (sediment.wave_skin_friction): the log law at the edge of the wave
    boundary layer for the velocity there, with the running mean and
    amplitude of the velocity of the bottom cell.  The law itself must give
    the log law at the cell centre for a velocity that has become steady
    and f_w/2 u^2 at the crest of a sinusoid."""
    import sediment
    nz, T, ks, kap = 5, wetdry.TK_T, 2.5 * 2e-4, sediment.KAPPA
    d = os.path.dirname(gauge_file(base))
    e = np.loadtxt(os.path.join(d, "eta.dat"), comments="#", ndmin=2)
    s = np.loadtxt(os.path.join(d, "tauSkin.dat"), comments="#", ndmin=2)
    worst = 0.0
    for j, x in enumerate(SEDWAVE_X):
        z1 = np.maximum(wetdry.tk_depth(np.array(x), 0.0) + e[:, 1 + j], 1e-6) / (2 * nz)
        tau = sediment.wave_skin_friction(s[:, 0], s[:, 3 + 4 * j:5 + 4 * j], z1, T, ks)
        rec = s[:, 1 + 4 * j:3 + 4 * j]
        worst = max(worst, float(np.abs(tau - rec).max() / np.abs(rec).max()))
    # a current of 0.5 m/s after a ramp of 5 s, and a sinusoid of 0.3 m/s
    z1, t = 0.02, 0.02 * np.arange(1, 20001)
    log_law = (kap / np.log(30 * z1 / ks)) ** 2
    tau = sediment.wave_skin_friction(t, 0.5 * np.minimum(t / 5.0, 1.0), z1, T, ks)
    steady = abs(tau[-1, 0] / (log_law * 0.25) - 1)
    t = 0.01 * np.arange(1, 6001)
    tau = sediment.wave_skin_friction(t, 0.3 * np.sin(2 * np.pi * t / T), z1, T, ks)
    fw = sediment.wave_friction_factor(0.3, T, ks)
    wave = abs(tau[-200:, 0].max() / (0.5 * max(fw, 2 * log_law) * 0.09) - 1)
    return (worst < 1e-4 and steady < 1e-9 and wave < 0.05,
            f"largest difference {worst:.1e} of the largest skin friction; the law for a"
            f" steady velocity: the log law to {steady:.0e}, for a sinusoid: f_w/2 u^2"
            f" within {100 * wave:.1f}%")


def check_wave_mixing(base):
    """The suspended load of sedmix (waveMixing) against the suspension of
    its gauge columns resolved on 300 cells above the reference level
    (sediment.suspension_1dv), with the recorded skin friction for the
    reference concentration and the mixing of the waves of the recorded
    velocity of the bottom cell: the mean of the last two periods at the
    first gauge, well seaward of the breaking point (the resolved column
    has no turbulence and no flow along the beach).  The profile of the
    bottom cell (sediment.profile_load, as the solver has it) must give
    the profile of Rouse and the exponential one."""
    import sediment
    T, d50, nu, s, g = wetdry.TK_T, 2e-4, 1e-6, 2.65, 9.81
    ks, sgd = 2.5 * d50, (s - 1) * g * d50
    ds = d50 * ((s - 1) * g / nu ** 2) ** (1.0 / 3)
    thcr = 0.30 / (1 + 1.2 * ds) + 0.055 * (1 - np.exp(-0.020 * ds))
    ws = nu / d50 * (np.sqrt(10.36 ** 2 + 1.049 * ds ** 3) - 10.36)
    d = os.path.dirname(gauge_file(base))
    e = np.loadtxt(os.path.join(d, "eta.dat"), comments="#", ndmin=2)
    sk = np.loadtxt(os.path.join(d, "tauSkin.dat"), comments="#", ndmin=2)
    ld = np.loadtxt(os.path.join(d, "sedLoad.dat"), comments="#", ndmin=2)
    t = sk[:, 0]
    m = t > t[-1] - 2 * T + 1e-9
    ratio = []
    for j, x in enumerate(SEDWAVE_X):
        h = float(wetdry.tk_depth(np.array(x), 0.0))
        a = min(0.01, 0.2 * h)
        um, Uw = sediment.running_amplitude(t, sk[:, 3 + 4 * j], T)
        eW, dS = np.zeros(len(t)), np.zeros(len(t))
        for k in range(len(t)):
            eW[k], dS[k] = sediment.wave_mixing(Uw[k], T, ws, h + e[k, 1 + j], ks)
        T15 = np.maximum(np.abs(sk[:, 1 + 4 * j]) / sgd / thcr - 1, 0) ** 1.5
        E = ws * np.minimum(0.015 * d50 / a * T15 / ds ** 0.3, 0.05)
        ref = sediment.suspension_1dv(t, E, eW, dS, h, a, ws, nu)
        ratio.append(ld[m, 1 + 4 * j].mean() / ref[m].mean())
    worst = abs(ratio[0] - 1)
    # the profile of the bottom cell: Rouse (K z (1 - z/D)) and exponential
    D, K, z1, a = 0.3, 0.02, 0.01, 4e-4
    I, p1 = sediment.profile_load(a, z1, 2 * z1, D, K, 0.0, 0.0, ws, 0.0)
    rouse = abs(p1 / ((a / z1) * (D - z1) / (D - a)) ** (ws / K) - 1)
    I, p1 = sediment.profile_load(a, z1, 2 * z1, D, 0.0, 1.5e-4, 0.05, ws, 0.0)
    L = 1.5e-4 / ws
    expo = max(abs(p1 / np.exp(-(z1 - a) / L) - 1), abs(I / (L * (1 - np.exp(-(2 * z1 - a) / L))) - 1))
    return (worst < 0.1 and rouse < 1e-4 and expo < 1e-3,
            "mean load of the last two periods over that of the resolved columns "
            + ", ".join(f"{r:.3f}" for r in ratio) + f" (the first within 10%); profile of"
            f" the bottom cell: Rouse to {rouse:.0e}, exponential to {expo:.0e}")


def check_concentration(base):
    """The record of the concentration at heights above the bed of sedirr
    (gaugeConcentrationHeights, with waveMixing and the amplitude of the
    significant wave).  Within the bottom cell it must be the profile that
    the cell carries, C_1 dz/I phi(z), with the integral of
    sediment.profile_load for the mixing of the recorded velocity of the
    bottom cell (the last step).  And the load of the gauge column must
    grow by the pick-up less the deposition: over the run, w_s times the
    mean reference concentration (of the recorded skin friction, or with
    referenceStress timeAveraged of the time-averaged stress replayed from
    the recorded velocity of the bottom cell, sediment.mean_reference_stress)
    less the mean of the recorded concentration at the reference level is
    the load at the end over the time, within 5% of the mean pick-up (the
    rest is the transport along the flume)."""
    import sediment
    import wave_concentration as wc
    p = wc.CASES["lesser"]
    num = wc.settings("lesser", SEDIRR_SETTING)[1]
    dstar, thcr, _ = wc.sand_numbers(p)
    nz, T, ws, nu, d50 = 5, p["Tp"], num["ws"], p["nu"], p["d50"]
    d = os.path.dirname(gauge_file(base))
    e = np.loadtxt(os.path.join(d, "eta.dat"), comments="#", ndmin=2)
    sk = np.loadtxt(os.path.join(d, "tauSkin.dat"), comments="#", ndmin=2)
    ld = np.loadtxt(os.path.join(d, "sedLoad.dat"), comments="#", ndmin=2)
    cc = np.loadtxt(os.path.join(d, "sedConc.dat"), comments="#", ndmin=2)
    z = np.array(wc.heights("lesser"))
    t = sk[:, 0]
    um, Uw = sediment.running_amplitude(t, sk[:, 3], T)
    a = min(num["a"], 0.2 * p["h"])
    # the last step: the profile of the bottom cell
    D = p["h"] + e[-1, 1]
    dz = D / nz
    eW, dS = sediment.wave_mixing(num["amp"] * Uw[-1], T, ws, D, 2.5 * d50, kw=num["ksw"], nu=nu)
    K = nu / (0.5 * dz * (1 - 0.5 / nz))
    ac = min(a, 0.8 * dz)
    I = sediment.profile_load(ac, ac, dz, D, K, eW, dS, ws, 0.0)[0]
    worst = 0.0
    for k, zz in enumerate(z):
        if zz < dz:
            phi = sediment.profile_load(ac, max(zz, ac), dz, D, K, eW, dS, ws, 0.0)[1]
            worst = max(worst, abs(cc[-1, 1 + k] / (ld[-1, 2] * dz / I * phi) - 1))
    # the balance of the load over the run
    sgd = (2.65 - 1) * 9.81 * d50
    T15 = np.maximum(np.abs(sk[:, 1]) / sgd / thcr - 1, 0) ** 1.5
    if num["mean"]:
        T15 = sediment.mean_reference_stress(t, sk[:, 3], 0.5 * (p["h"] + e[:len(t), 1]) / nz, T,
                                             2.5 * d50, num["ksw"], wc.mu_w(p), num["amp"],
                                             sgd, thcr)[0]
    ca = np.minimum(0.015 * d50 / a * T15 / dstar ** 0.3, 0.05).mean()
    k0 = int(np.argmin(z))
    assert z[k0] <= ac
    res = (ws * (ca - cc[:, 1 + k0].mean()) - ld[-1, 1] / t[-1]) / (ws * ca)
    return (worst < 0.01 and abs(res) < 0.05,
            f"record of the last step over the profile of the bottom cell within {worst:.1e};"
            f" pick-up less deposition less the growth of the load {100 * res:.1f}% of the mean"
            f" pick-up (within 5%)")


# ------------------------------------------------------------------ main
def foam_body(path):
    """The list of an ascii OpenFOAM file, after its header and size."""
    txt = open(path).read()
    txt = txt[txt.index("}", txt.index("FoamFile")) + 1:]
    txt = re.sub(r"//[^\n]*", "", txt)
    m = re.search(r"(\d+)\s*\(", txt)
    return int(m.group(1)), txt[m.end():]


def surface_columns(case):
    """Horizontal centres and corner points of the columns of the patch
    surface, from the mesh of the case: (centres, faces as point lists,
    points, owner cells)."""
    pm = os.path.join(case, "constant/polyMesh")
    n, b = foam_body(os.path.join(pm, "points"))
    pts = np.array([r.split() for r in re.findall(r"\(([^()]+)\)", b)[:n]], float)
    n, b = foam_body(os.path.join(pm, "faces"))
    faces = [[int(v) for v in f.split()] for f in re.findall(r"\d+\(([^()]*)\)", b)[:n]]
    n, b = foam_body(os.path.join(pm, "owner"))
    owner = np.array(b.split(")")[0].split()[:n], int)
    btxt = open(os.path.join(pm, "boundary")).read()
    m = re.search(r"\n\s*surface\s*\{([^}]*)\}", btxt)
    nf = int(re.search(r"nFaces\s+(\d+);", m.group(1)).group(1))
    sf = int(re.search(r"startFace\s+(\d+);", m.group(1)).group(1))
    sfaces = [faces[i] for i in range(sf, sf + nf)]
    centres = []
    for f in sfaces:
        # area-weighted centroid of the triangles about the vertex average
        P = pts[f][:, :2]
        c0 = P.mean(axis=0)
        A, C = 0.0, np.zeros(2)
        for i in range(len(f)):
            a, b2 = P[i], P[(i + 1) % len(f)]
            ar = 0.5 * abs((a[0] - c0[0]) * (b2[1] - c0[1]) - (b2[0] - c0[0]) * (a[1] - c0[1]))
            A += ar
            C += ar * (a + b2 + c0) / 3
        centres.append(C / A)
    return np.array(centres), sfaces, pts, owner[sf:sf + nf]


def interpolate_gauge(P, centres, sfaces, pts, etac):
    """The elevation at the horizontal point P as gaugeInterpolation linear
    takes it: barycentric in the triangle of the column centre and two face
    points, with point values the inverse-distance averages of the columns
    around each point. None if P lies in no column."""
    sumw, sumwv = {}, {}
    for c, f, e in zip(centres, sfaces, etac):
        for v in f:
            w = 1.0 / max(np.hypot(*(c - pts[v, :2])), 1e-300)
            sumw[v] = sumw.get(v, 0.0) + w
            sumwv[v] = sumwv.get(v, 0.0) + w * e
    for c, f, e in zip(centres, sfaces, etac):
        for i in range(len(f)):
            a, b = pts[f[i], :2], pts[f[(i + 1) % len(f)], :2]
            det = (a[0] - c[0]) * (b[1] - c[1]) - (b[0] - c[0]) * (a[1] - c[1])
            if abs(det) < 1e-300:
                continue
            la = ((P[0] - c[0]) * (b[1] - c[1]) - (b[0] - c[0]) * (P[1] - c[1])) / det
            lb = ((a[0] - c[0]) * (P[1] - c[1]) - (P[0] - c[0]) * (a[1] - c[1])) / det
            lc = 1 - la - lb
            if min(la, lb, lc) >= -1e-9:
                va, vb = (sumwv[f[j]] / sumw[f[j]] for j in (i, (i + 1) % len(f)))
                return lc * e + la * va + lb * vb
    return None


def check_gauge_interpolation(base):
    """The interpolated gauges of gaugelin against the same interpolation of
    the elevation written at the end, the gauge at a column centre against
    that column and the gauge outside the basin against the nearest column."""
    times = [d for d in os.listdir(base) if re.fullmatch(r"[0-9.]+", d) and float(d) > 0]
    if not times:
        return False, "no written time"
    tw = max(times, key=float)
    eta = internal(base, tw, "eta")
    centres, sfaces, pts, cells = surface_columns(base)
    etac = eta[cells]
    d = np.loadtxt(gauge_file(base), comments="#", ndmin=2)
    i = int(np.argmin(np.abs(d[:, 0] - float(tw))))
    rec = d[i, 1:]
    names = [l.split()[1] for l in open(gauge_file(base)) if l.startswith("# g")]
    worst, msg = 0.0, []
    for j, n in enumerate(names):
        P = GAUGELIN[n]
        e = interpolate_gauge(P, centres, sfaces, pts, etac)
        if n == "gF":
            # a column centre: the column itself
            e2 = etac[int(np.argmin(np.hypot(*(centres - P).T)))]
            worst = max(worst, abs(rec[j] - e2))
        if e is None:
            e = etac[int(np.argmin(np.hypot(*(centres - P).T)))]
        worst = max(worst, abs(rec[j] - e))
        msg.append(f"{n} {1000 * rec[j]:.4f}")
    ok = abs(d[i, 0] - float(tw)) < 1e-9 and worst < 1e-12
    return ok, (f"largest difference from the replay at t = {tw} s {worst:.1e} m"
                f" ({', '.join(msg)} mm)")


def read_points(path):
    n, b = foam_body(path)
    return np.array([r.split() for r in re.findall(r"\(([^()]+)\)", b)[:n]], float)


def check_bed_file(base):
    """The bottom of the mesh of bedfile at every written time against the
    displacement of its files, interpolated in Python as the solver does
    (bilinear in x and y, pchip in time)."""
    from bed_file import read_bed, displacement
    times = sorted((d for d in os.listdir(base) if re.fullmatch(r"[0-9.]+", d) and float(d) > 0
                    and os.path.exists(os.path.join(base, d, "polyMesh", "points"))), key=float)
    if not times:
        return False, "no written mesh"
    P0 = read_points(os.path.join(base, "constant/polyMesh/points"))
    bot = np.abs(P0[:, 2] - P0[:, 2].min()) < 1e-12
    files = read_bed(os.path.join(base, "constant", "bottomMotion"))
    worst, largest = 0.0, 0.0
    for tw in times:
        P = read_points(os.path.join(base, tw, "polyMesh", "points"))
        dz = P[bot, 2] - P0[bot, 2]
        ref = displacement(files, P0[bot, 0], P0[bot, 1], [float(tw)])[0]
        worst = max(worst, np.abs(dz - ref).max())
        largest = max(largest, np.abs(ref).max())
    return worst < 1e-12 and largest > 0.01, (
        f"largest difference of the bottom from the files at {len(times)} times {worst:.1e} m"
        f" (largest displacement {1000 * largest:.2f} mm, {bot.sum()} bottom points)")


def main(argv):
    update = "--update" in argv
    keep = "--keep" in argv
    nproc = 2
    if "--np" in argv:
        i = argv.index("--np")
        nproc = int(argv[i + 1])
        del argv[i:i + 2]
    argv = [a for a in argv if a not in ("--update", "--keep")]
    work = os.path.abspath(argv[0])
    names = argv[1:] or list(CASES)
    os.makedirs(work, exist_ok=True)
    ref = json.load(open(REF)) if os.path.exists(REF) else {}
    have_gmsh = shutil.which("gmsh") is not None
    results, failed = {}, []
    for n in names:
        make, atol = CASES[n]
        if n == "strip" and not have_gmsh:
            print(f"{n:10s} SKIP (no gmsh)")
            continue
        case = os.path.join(work, n)
        shutil.rmtree(case, ignore_errors=True)
        t0 = time.time()
        make(case)
        ok = run_case(case)
        wall = time.time() - t0
        if not ok:
            print(f"{n:10s} FAIL (run failed, see {case})")
            failed.append(n)
            continue
        fp = fingerprint(case)
        results[n] = dict(atol=atol, values=fp)
        if n in ref and not update:
            rv = ref[n]["values"]
            worst, wk = 0.0, ""
            for k, v in rv.items():
                dv = abs(fp.get(k, np.inf) - v)
                if dv > worst:
                    worst, wk = dv, k
            ok = worst <= ref[n]["atol"]
            what = f"largest difference {worst:.2e} ({wk})" if worst > 0 else "identical"
            print(f"{n:10s} {'PASS' if ok else 'FAIL'}  {what}, tolerance"
                  f" {ref[n]['atol']:.0e}  {wall:.0f} s")
            if not ok:
                failed.append(n)
        else:
            print(f"{n:10s} {'stored' if update else 'no reference'}  {wall:.0f} s")
    for n, build, tag in (("tk", c_tk, ""), ("tkw", c_tkw, " (tkw)"),
                          ("tkb", c_tkb, " (tkb)"), ("tkr", c_tkr, " (tkr)"),
                          ("tkq", c_tkq, " (tkq)"), ("tkm", c_tkm, " (tkm)"),
                          ("tkn", c_tkn, " (tkn)"), ("tkk", c_tkk, " (tkk)"),
                          ("tkbed", c_tkbed, " (tkbed)"),
                          ("sedwave", c_sedwave, " (sedwave)"),
                          ("sedmix", c_sedmix, " (sedmix)"),
                          ("sedirr", c_sedirr, " (sedirr)"),
                          ("gaugelin", c_gaugelin, " (gaugelin)"),
                          ("bedfile", c_bedfile, " (bedfile)")):
        base = os.path.join(work, n)
        if n not in names or not os.path.exists(os.path.join(base, "log.NHFOAM")):
            continue
        # one check at a time, and its copy of the case removed once it
        # has passed, so that the suite needs the room of one copy
        for label, check, ext in (
                ("restart", lambda: check_restart(work, base, build), "_rst"),
                ("parallel", lambda: check_parallel(work, base, nproc, build), "_par")):
            if label == "parallel" and nproc <= 1:
                continue
            ok, msg = check()
            print(f"{label:10s} {'PASS' if ok else 'FAIL'}  {msg}{tag}")
            if not ok:
                failed.append(label + tag)
            elif not keep:
                shutil.rmtree(base + ext, ignore_errors=True)
    if "tkbed" in names:
        ok, msg = check_bed_stress(work)
        print(f"{'bed stress':10s} {'PASS' if ok else 'FAIL'}  {msg}")
        if not ok:
            failed.append("bed stress")
    if "sedwave" in names and os.path.exists(os.path.join(work, "sedwave", "log.NHFOAM")):
        ok, msg = check_skin_friction(os.path.join(work, "sedwave"))
        print(f"{'skin':10s} {'PASS' if ok else 'FAIL'}  {msg}")
        if not ok:
            failed.append("skin friction")
    if "sedmix" in names and os.path.exists(os.path.join(work, "sedmix", "log.NHFOAM")):
        ok, msg = check_wave_mixing(os.path.join(work, "sedmix"))
        print(f"{'mixing':10s} {'PASS' if ok else 'FAIL'}  {msg}")
        if not ok:
            failed.append("wave mixing")
    if "sedirr" in names and os.path.exists(os.path.join(work, "sedirr", "log.NHFOAM")):
        ok, msg = check_concentration(os.path.join(work, "sedirr"))
        print(f"{'heights':10s} {'PASS' if ok else 'FAIL'}  {msg}")
        if not ok:
            failed.append("concentration at heights")
    if "gaugelin" in names and os.path.exists(os.path.join(work, "gaugelin", "log.NHFOAM")):
        ok, msg = check_gauge_interpolation(os.path.join(work, "gaugelin"))
        print(f"{'gauges':10s} {'PASS' if ok else 'FAIL'}  {msg}")
        if not ok:
            failed.append("gauge interpolation")
    if "bedfile" in names and os.path.exists(os.path.join(work, "bedfile", "log.NHFOAM")):
        ok, msg = check_bed_file(os.path.join(work, "bedfile"))
        print(f"{'bed file':10s} {'PASS' if ok else 'FAIL'}  {msg}")
        if not ok:
            failed.append("bed file")
    if update:
        ref.update(results)
        with open(REF, "w") as f:
            json.dump(ref, f, indent=1, sort_keys=True)
        print("references written to", REF)
    if not keep and not failed:
        shutil.rmtree(work, ignore_errors=True)
    print("all passed" if not failed else "failed: " + " ".join(failed))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
