#!/usr/bin/env python3
"""Regular waves breaking over a submerged rubble breakwater (Hieu &
Tanimoto 2006; Ma et al. 2014, section 5.4), the case of ma_lab.py run
with the breaking options of the solver and with the stabilised k-omega
model and the turbulence of the pores (porosity: turbulence, README 6.35).

    breakwater.py build <root>
    breakwater.py table <root>
    breakwater.py plot <out> <root>
"""
import os
import sys
import math
import numpy as np
import ma_lab
import swash_flumes as sf
import make_case as mc

G = 9.81
P = ma_lab.HIEU

BLENDED = "Gauss localBlended filteredLinear2V 0.2 0 limitedLinearV 1"     # 6.26
VARIANTS = {
    # name: (breaking set, RAS model, layers, convection of momentum)
    "default": ("default", False, 10, None),
    "kinematic": ("kinematic", False, 10, None),
    "none": ("none", False, 10, None),
    "rans": ("default", True, 10, None),
    "rans_none": ("none", True, 10, None),
    "threshold": ("hybrid", False, 10, None),     # the set before the default (6.7)
    "crest": ("swash", False, 10, None),          # SWASH's persistence (crest)
    "hfa": ("hfa", False, 10, None),              # front approximation alone, crest
    "crest_L20": ("swash", False, 20, None),
    "crest_blended": ("swash", False, 10, BLENDED),
}
sf.BREAKING["kinematic"] = "model       hybrid;\n    onset       kinematic;"


def build(root, names=None):
    for name in names or VARIANTS:
        brk, rans, nz, conv = VARIANTS[name]
        case = os.path.join(root, name)
        ma_lab.hieu(case, nz=nz, brk=brk, gauge_dx=0.1)
        if conv:
            sch = os.path.join(case, "system/fvSchemes")
            t = open(sch).read()
            i = t.index("div(phi,U)")
            j = t.index(";", i)
            open(sch, "w").write(t[:i] + "div(phi,U)      " + conv + t[j:])
        if rans:
            # k-epsilon blew up under the breaking waves at 9.7 s (with and
            # without the breaking model): the stabilised k-omega model
            mc.rans_files(case, model="kOmegaLF", k0=1e-6, omega0=1.0, walls=("left", "right"),
                          noslip_bottom=False)
        mc.allrun(case, "runApplication blockMesh\n"
                  "NHFOAM 2>&1 | grep -E 'FATAL|^End|^Time = [0-9]+$' > log.NHFOAM\n")


def wavelength():
    k0 = 2 * math.pi / P["T"]
    kk = k0 * k0 / G
    for _ in range(100):
        kk = k0 * k0 / (G * math.tanh(kk * P["h"]))
    return 2 * math.pi / kk


def analyse(case):
    """rms differences at the six gauges (one time shift fitted at the
    first), H/H_i along the flume against the measured, and the mean H/H_i
    behind the breakwater (x/L > 0.3)."""
    t, x, e = ma_lab.gauges(case)
    x = x + P["x0"]
    pr = sf.params(case)
    lab1 = ma_lab.load("hieu_g1_lab.txt")
    e1 = e[int(np.argmin(np.abs(x - P["gauges"][0])))]
    shifts = np.arange(0, P["T"], 0.01)
    tb = pr["tStat"] + 2 * P["T"]
    err = [np.sqrt(np.mean((np.interp(lab1[:, 0] - lab1[0, 0] + tb + s, t, e1) - lab1[:, 1]) ** 2)) for s in shifts]
    sh = shifts[int(np.argmin(err))]
    g = []
    for k, xg in enumerate(P["gauges"], 1):
        lab = ma_lab.load(f"hieu_g{k}_lab.txt")
        eg = e[int(np.argmin(np.abs(x - xg)))]
        r = np.sqrt(np.mean((np.interp(lab[:, 0] - lab1[0, 0] + tb + sh, t, eg) - lab[:, 1]) ** 2))
        g.append(float(r))
    Lw = wavelength()
    s = (t >= pr["tStat"]) & (t < pr["tStat"] + round((t[-1] - pr["tStat"]) / P["T"] - 0.5) * P["T"])
    nper = int(round((t[s][-1] - t[s][0]) / P["T"]))
    idx = np.array_split(np.where(s)[0], nper)
    H = np.mean([e[:, i].max(axis=1) - e[:, i].min(axis=1) for i in idx], axis=0)
    lab = ma_lab.load("hieu_height_lab.txt")
    xl = x / Lw
    m = (lab[:, 0] >= xl.min()) & (lab[:, 0] <= xl.max())
    d = np.interp(lab[m, 0], xl, H / P["H"]) - lab[m, 1]
    lee = lab[:, 0] > 0.3
    return dict(gauges=g, shift=float(sh), Hrms=float(np.sqrt(np.mean(d * d))), Hbias=float(d.mean()),
                lee=float(np.interp(lab[lee, 0], xl, H / P["H"]).mean()),
                lee_lab=float(lab[lee, 1].mean()), x=xl, H=H / P["H"])


def table(root):
    nhw = ma_lab.load("hieu_height_nhwave.txt")
    lab = ma_lab.load("hieu_height_lab.txt")
    lee = lab[:, 0] > 0.3
    print(f"measured H/H_i behind (x/L > 0.3): {lab[lee, 1].mean():.3f}; NHWAVE "
          f"{np.interp(lab[lee, 0], nhw[:, 0], nhw[:, 1]).mean():.3f}")
    for name in VARIANTS:
        case = os.path.join(root, name)
        if not os.path.isdir(os.path.join(case, "postProcessing")):
            continue
        try:
            r = analyse(case)
        except Exception as ex:      # noqa: BLE001
            print(name, ex)
            continue
        gs = " ".join(f"{1000 * v:5.1f}" for v in r["gauges"])
        print(f"{name:10s} gauges [mm] {gs}  mean {1000 * np.mean(r['gauges']):.1f}  "
              f"H/H_i rms {r['Hrms']:.3f} bias {r['Hbias']:+.3f}  behind {r['lee']:.3f}")


def plot(out, root):
    import matplotlib.pyplot as plt
    from latex_style import use_latex, save
    use_latex()
    fig, ax = plt.subplots(figsize=(7.0, 3.0))
    lab, nhw = ma_lab.load("hieu_height_lab.txt"), ma_lab.load("hieu_height_nhwave.txt")
    Lw = wavelength()
    bw = ma_lab.load("hieu_breakwater.txt")
    bw = bw[np.argsort(bw[:, 0])]
    ax.fill_between(bw[:, 0] / Lw, 0, (bw[:, 1] + P["h"]) / P["h"] * 0.6, color="0.85", lw=0)
    ax.plot(lab[:, 0], lab[:, 1], "ko", mfc="none", ms=4, label="measured")
    ax.plot(nhw[:, 0], nhw[:, 1], "--", color="0.45", lw=1, label="NHWAVE")
    sty = {"default": ("C0", "-", r"\texttt{persistence wave} (default), 10 layers"),
           "crest": ("C3", "-", r"\texttt{persistence crest}, 10 layers"),
           "crest_L20": ("C1", "-.", r"\texttt{persistence crest}, 20 layers"),
           "none": ("C2", ":", "no breaking model, 10 layers"),
           "rans": ("C4", "--", r"default with $k$--$\omega$ and pores")}
    for name, (c, ls, lbl) in sty.items():
        case = os.path.join(root, name)
        if not os.path.isdir(os.path.join(case, "postProcessing")):
            continue
        r = analyse(case)
        ax.plot(r["x"], r["H"], ls, color=c, lw=1.1, label=lbl)
    ax.set_xlim(-0.7, 0.7)
    ax.set_ylim(0, 1.9)
    ax.set_xlabel(r"$x/L$")
    ax.set_ylabel(r"$H/H_i$")
    ax.legend(fontsize=6.5, ncol=3, loc="upper center", frameon=False)
    fig.tight_layout()
    save(fig, out)


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build(sys.argv[2], sys.argv[3:] or None)
    elif sys.argv[1] == "table":
        table(sys.argv[2])
    elif sys.argv[1] == "plot":
        plot(sys.argv[2], sys.argv[3])
