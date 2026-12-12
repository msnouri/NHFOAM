#!/usr/bin/env python3
"""The runs of README 6.43 and 6.44: the k-omega closure kOmegaLF with the turbulence
through the surface of the breaking fronts (kSurfaceFlux 0.05) and the mass
flux, the stress and the momentum flux of the roller (rollerFlux 0.9;
rollerStress 1; rollerMomentum 1;), the set of 6.42, on the beaches that
did not set it:

    ok_<reg|ran>_<run>   Okayasu & Katayama (1992), regular and random
                         waves, five layers (okayasu1992.py)
    hs_L<5|10>_<run>     Hansen & Svendsen (1979), test 061071, stream
                         function waves (make_case.hansen_svendsen_case)
    bw/<variant>         the submerged breakwater of Hieu & Tanimoto (2006),
                         ten and five layers (breakwater.py)

    run: def   the present default breaking set, no closure
         kw    the closure alone
         kwr   the closure with the roller
         kwrk  the closure with the roller and the flux of k
         kwslip, kwrkslip  kw and kwrk on a slip bed with the quadratic
               friction of the case, in place of the no-slip bed (6.44)

All closure runs on the beaches have wall functions on a no-slip bed and no
quadratic friction, as in 6.42.  The logs keep the lines that the
summaries read.

usage: kflux_beaches.py build <dir>
       kflux_beaches.py hs <lab.txt> <dir>           (table of heights)
       kflux_beaches.py bw <dir>                     (table of the breakwater)
       kflux_beaches.py plot <lab.txt> <dir> <out.png> [slip]
    lab.txt: ht_setup_061071.txt of Hansen & Svendsen's test (x, H, setup)
"""
import os
import sys

import numpy as np

import make_case as mc
import okayasu1992 as ok
import breakwater as bw
import swash_flumes as sf

ROLLER = "\n    rollerFlux  0.9;\n    rollerStress 1;\n    rollerMomentum 1;"
KFLUX = "\n    kSurfaceFlux 0.05;"
BRK = {
    "def": "model       hybrid;",
    "kw": "model       hybrid;",
    "kwr": "model       hybrid;" + ROLLER,
    "kwrk": "model       hybrid;" + KFLUX + ROLLER,
}
ALLRUN = """
runApplication blockMesh
NHFOAM 2>&1 | grep -E '^(Time = |Breaking columns:|End)|FATAL' > log.NHFOAM
touch done
"""
HS_T = 1.667
HS_RUNS = ("def", "kw", "kwslip", "kwrk", "kwrkslip")


def build(top):
    os.makedirs(top, exist_ok=True)
    cases = []
    for wave in ("regular", "random"):
        for run in ("kw", "kwr", "kwrk"):
            case = os.path.join(top, f"ok_{wave[:3]}_{run}")
            ok.build(case, wave=wave, roller=run, nz=5, Cd=0, brk=BRK[run],
                     rans={})
            mc.allrun(case, ALLRUN)
            cases.append(case)
    # 6.44: five layers without the closure, and the closure on a slip bed
    # with the quadratic friction
    case = os.path.join(top, "ok_reg_def5")
    ok.build(case, wave="regular", roller="def", nz=5, brk=BRK["def"])
    mc.allrun(case, ALLRUN)
    cases.append(case)
    for wave, run in (("regular", "kw"), ("regular", "kwrk"), ("random", "kwrk")):
        case = os.path.join(top, f"ok_{wave[:3]}_{run}slip")
        ok.build(case, wave=wave, roller=run + "slip", nz=5, brk=BRK[run],
                 rans=dict(noslip_bottom=False))
        mc.allrun(case, ALLRUN)
        cases.append(case)
    for nz in (5, 10):
        for run in HS_RUNS:
            case = os.path.join(top, f"hs_L{nz}_{run}")
            mc.hansen_svendsen_case(case, nLayers=nz, theory="streamFunction",
                                    brk_text=BRK[run.replace("slip", "")])
            if run != "def":
                mc.rans_files(case, noslip_bottom=not run.endswith("slip"))
            mc.allrun(case, ALLRUN)
            cases.append(case)
    names = bw_variants()
    bw.build(os.path.join(top, "bw"), names)
    for name in names:          # keep the lines of the breaking columns too
        f = os.path.join(top, "bw", name, "Allrun")
        txt = open(f).read()
        old = "'FATAL|^End|^Time = [0-9]+$'"
        assert txt.count(old) == 1
        open(f, "w").write(txt.replace(
            old, "'FATAL|^End|^Time = [0-9]+$|^Breaking columns: [0-9]+ in'"))
    print("built", len(cases) + len(names), "cases in", top)


def bw_variants():
    """the breakwater runs: ten layers as in 6.35, and five layers, with
    which the waves meet the onset of the default set"""
    sf.BREAKING["kwrk"] = BRK["kwrk"]
    bw.VARIANTS["rans_kwrk"] = ("kwrk", True, 10, None)
    bw.VARIANTS["default_L5"] = ("default", False, 5, None)
    bw.VARIANTS["rans_L5"] = ("default", True, 5, None)
    bw.VARIANTS["rans_kwrk_L5"] = ("kwrk", True, 5, None)
    # SWASH's rule with the onset 0.6, with which the waves break on the
    # crest (the best set of 6.35)
    sf.BREAKING["swash_kwrk"] = sf.BREAKING["swash"] + KFLUX + ROLLER
    bw.VARIANTS["crest_rans"] = ("swash", True, 10, None)
    bw.VARIANTS["crest_rans_kwrk"] = ("swash_kwrk", True, 10, None)
    return ["default", "rans", "rans_kwrk", "default_L5", "rans_L5",
            "rans_kwrk_L5", "crest", "crest_rans", "crest_rans_kwrk"]


def bw_table(top):
    bw_variants()
    for name in bw_variants():
        try:
            r = bw.analyse(os.path.join(top, "bw", name))
        except (OSError, IndexError):
            continue
        over = r["H"][(r["x"] > -0.1) & (r["x"] < 0.1)].max()
        print(f"{name}: rms of H/H_i {r['Hrms']:.3f} ({r['Hbias']:+.3f}), behind "
              f"{r['lee']:.3f} (lab {r['lee_lab']:.3f}), largest over the crest "
              f"{over:.2f}, gauges {1000 * np.mean(r['gauges']):.1f} mm")


def hs_heights(case):
    import conical_island as ci
    f = os.path.join(case, "postProcessing", "gauges", "0", "eta.dat")
    if not os.path.exists(f):
        f += ".gz"
    with ci.open_text(f) as fh:
        xs = np.array([float(l.split("(")[1].split()[0]) for l in fh
                       if l.startswith("# G")])
    d = np.loadtxt(f, comments="#")
    t, e = d[:, 0], d[:, 1:]
    H = np.mean([np.ptp(e[(t > t[-1] - (p + 1) * HS_T) & (t <= t[-1] - p * HS_T)],
                        axis=0) for p in range(10)], axis=0)
    return xs, H


def hs_edge(case):
    """seaward edge of the breaking columns in each of the last ten periods"""
    per, tt = {}, None
    for l in open(os.path.join(case, "log.NHFOAM")):
        if l.startswith("Time ="):
            tt = float(l.split()[2])
        elif l.startswith("Breaking columns:") and " in (" in l:
            p = int(tt // HS_T)
            per[p] = min(per.get(p, 1e9), float(l.split("in (")[1].split()[0]))
    ed = np.array([per[k] for k in sorted(per)[-10:]])
    return ed.min(), ed.max()


def hs_table(labfile, top):
    lab = np.loadtxt(labfile)
    lx, lH = lab[:, 0], lab[:, 1]
    pre, post = lx < 7.0, lx > 8.3
    for nz in (5, 10):
        for run in HS_RUNS:
            case = os.path.join(top, f"hs_L{nz}_{run}")
            if not os.path.exists(os.path.join(case, "done")):
                continue
            xs, H = hs_heights(case)
            d = np.interp(lx, xs, H) - lH
            i = np.argmax(np.where(xs < 9.5, H, 0))
            e0, e1 = hs_edge(case)
            print(f"hs_L{nz}_{run}: largest H {100 * H[i]:.1f} cm at {xs[i]:.2f} m "
                  f"(lab 10.4 at 8.22); edge {e0:.2f}-{e1:.2f} m; rms < 7 m "
                  f"{100 * np.sqrt(np.mean(d[pre] ** 2)):.2f} ({100 * d[pre].mean():+.2f}), "
                  f"> 8.3 m {100 * np.sqrt(np.mean(d[post] ** 2)):.2f} "
                  f"({100 * d[post].mean():+.2f}) cm")


def plot(labfile, top, out, slip=False):
    """wave heights on Hansen & Svendsen's beach with five and ten layers"""
    from latex_style import use_latex, save
    tex = use_latex()
    import matplotlib.pyplot as plt
    lab = np.loadtxt(labfile)
    kw = "$k$--$\\omega$" if tex else "k-omega"
    sty = {"def": ("0.35", "-", "default set"),
           "kw": ("C0", "--", f"{kw} closure alone"),
           "kwrk": ("C3", "-", f"{kw}, roller, flux of $k$")}
    if slip:
        sty = {"def": ("0.35", "-", "default set"),
               "kwrk": ("C3", "--", "set, no-slip bed"),
               "kwslip": ("C0", "-.", f"{kw} closure alone, slip bed"),
               "kwrkslip": ("C2", "-", "set, slip bed")}
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.0), sharey=True)
    for ax, nz in zip(axs, (5, 10)):
        ax.plot(lab[:, 0], 100 * lab[:, 1], "ko", mfc="none", ms=3.5,
                label="measured")
        for run, (c, ls, lbl) in sty.items():
            case = os.path.join(top, f"hs_L{nz}_{run}")
            if not os.path.exists(os.path.join(case, "done")):
                continue
            xs, H = hs_heights(case)
            ax.plot(xs, 100 * H, ls, color=c, lw=1.1, label=lbl)
        ax.set_xlim(4.0, 10.5)
        ax.set_ylim(0, 12.5)
        ax.set_xlabel("$x$ [m]")
        ax.set_title(("Hansen \\& Svendsen" if tex else "Hansen & Svendsen")
                     + f", {nz} layers", fontsize=9)
    axs[0].set_ylabel("$H$ [cm]")
    axs[0].legend(fontsize=7, loc="lower left", frameon=False)
    fig.tight_layout()
    save(fig, out)


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    if sys.argv[1] == "build":
        build(os.path.abspath(sys.argv[2]))
    elif sys.argv[1] == "hs":
        hs_table(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == "bw":
        bw_table(sys.argv[2])
    elif sys.argv[1] == "plot":
        plot(sys.argv[2], sys.argv[3], sys.argv[4], slip="slip" in sys.argv[5:])
    else:
        sys.exit(__doc__)
