#!/usr/bin/env python3
"""Bed motion read from files (bottomMotion { type file; }, README 6.51).

The functions write and read the files of the bed displacement, and
interpolate them as the solver does (bilinear in x and y, zero outside the
grid, pchip or linear in time, the first record before its time and the
last one after it).

The study runs the thin body of slide_theory.py (README 6.29) over a flat
bed in 0.3 m of water:
  an    the body of the solver (type slide)
  f01, f02, f05
        the same body read from files with records every 0.01, 0.02 and
        0.05 s on a grid of 1 cm, pchip in time
  l02   records every 0.02 s, linear in time
  def   a body that spreads as it moves (its length grows and its
        thickness falls in proportion), records every 0.02 s, pchip
  def5  the same with five layers
and compares the gauges with the solver's body and with linear potential
theory for the bed motion of the files.

usage: bed_file.py build <dir>
       bed_file.py table <dir>
       bed_file.py plot <dir> <out.png>
"""
import os
import sys
import math
import numpy as np

# The functions of the files need numpy and scipy only (slide_from_
# sedinterfoam.py uses them on another machine); the study imports
# make_case and slide_theory when it runs.


def _st():
    import slide_theory
    return slide_theory

# ---------------------------------------------------------------- the files


def write_bed(folder, x, times, records, y=None):
    """Write the files of a bed displacement: x (nx), y (ny, optional),
    times (nt) and one record per time, an array (ny, nx) or (nx,)."""
    os.makedirs(folder, exist_ok=True)
    np.savetxt(os.path.join(folder, "x"), np.asarray(x, float), fmt="%.10g")
    if y is not None:
        np.savetxt(os.path.join(folder, "y"), np.asarray(y, float), fmt="%.10g")
    np.savetxt(os.path.join(folder, "times"), np.asarray(times, float), fmt="%.10g")
    for k, r in enumerate(records):
        r = np.atleast_2d(np.asarray(r, float))
        np.savetxt(os.path.join(folder, str(k)), r, fmt="%.10g")


def read_bed(folder):
    """x, y (None without a y file or with one value), times, records
    (nt, ny, nx)."""
    x = np.atleast_1d(np.loadtxt(os.path.join(folder, "x"), comments="#"))
    fy = os.path.join(folder, "y")
    y = np.atleast_1d(np.loadtxt(fy, comments="#")) if os.path.isfile(fy) else None
    if y is not None and y.size <= 1:
        y = None
    t = np.atleast_1d(np.loadtxt(os.path.join(folder, "times"), comments="#"))
    ny = 1 if y is None else y.size
    rec = np.array([np.loadtxt(os.path.join(folder, str(k)), comments="#").reshape(ny, x.size)
                    for k in range(t.size)])
    return x, y, t, rec


def grid_value(x, y, rec, px, py):
    """Bilinear value of the records rec (..., ny, nx) at the points
    (px, py), zero outside the grid, as the solver."""
    px = np.asarray(px, float)
    py = np.asarray(py, float)
    ix = np.clip(np.searchsorted(x, px, side="right") - 1, 0, x.size - 2)
    wx = (px - x[ix]) / (x[ix + 1] - x[ix])
    inside = (px >= x[0]) & (px <= x[-1])
    if y is None:
        v = (1 - wx) * rec[..., 0, ix] + wx * rec[..., 0, ix + 1]
    else:
        iy = np.clip(np.searchsorted(y, py, side="right") - 1, 0, y.size - 2)
        wy = (py - y[iy]) / (y[iy + 1] - y[iy])
        inside &= (py >= y[0]) & (py <= y[-1])
        v = ((1 - wy) * ((1 - wx) * rec[..., iy, ix] + wx * rec[..., iy, ix + 1])
             + wy * ((1 - wx) * rec[..., iy + 1, ix] + wx * rec[..., iy + 1, ix + 1]))
    return np.where(inside, v, 0.0)


def displacement(bedfiles, px, py, t, method="pchip"):
    """The displacement of the files at the points (px, py) and the times t
    (array): shape (len(t), len(px))."""
    from scipy.interpolate import PchipInterpolator
    x, y, tr, rec = bedfiles
    v = grid_value(x, y, rec, px, py)                 # (nt, npts)
    tc = np.clip(np.atleast_1d(np.asarray(t, float)), tr[0], tr[-1])
    if tr.size == 1:
        return np.repeat(v, tc.size, axis=0)
    if method == "linear" or tr.size == 2:
        return np.array([np.interp(tc, tr, v[:, j]) for j in range(v.shape[1])]).T
    return PchipInterpolator(tr, v, axis=0)(tc)


# ---------------------------------------------------------------- the study

GRID = np.round(np.arange(2.7, 8.3 + 1e-9, 0.01), 4)       # covers the body over 4 s
TAU = 1.0                                                    # spreading of the def body


def body_def(x, t, p=None):
    """A body that spreads as it moves: its length grows as 1 + t/TAU and
    its thickness falls in proportion (constant volume)."""
    p = p or _st().P
    t = max(t, 0.0)
    s = p["ut"] ** 2 / p["a0"] * math.log(math.cosh(t * p["a0"] / p["ut"])) if t > 0 else 0.0
    f = 1 + t / TAU
    kb = 2 * math.acosh(1 / p["eps"]) / (p["b"] * f)
    return p["T"] / f * np.maximum(1 / np.cosh(kb * (x - p["x0"] - s)) - p["eps"], 0) / (1 - p["eps"])


RUNS = {
    "an": dict(body=None),
    "f01": dict(body="rigid", dtr=0.01, method="pchip"),
    "f02": dict(body="rigid", dtr=0.02, method="pchip"),
    "f05": dict(body="rigid", dtr=0.05, method="pchip"),
    "l02": dict(body="rigid", dtr=0.02, method="linear"),
    "def": dict(body="def", dtr=0.02, method="pchip"),
    "def5": dict(body="def", dtr=0.02, method="pchip", nz=5),
}


def bodyf(name):
    st = _st()
    return (lambda x, t: st.bed(x, t)) if name == "rigid" else body_def


def build(case, r, p=None, dx=0.025, dt=0.005):
    st = _st()
    p = p or st.P
    nz = r.get("nz", 3)
    st.build(case, nz, dx, dt=dt)
    if r["body"] is None:
        return
    nh = os.path.join(case, "constant", "NHFOAMProperties")
    txt = open(nh).read()
    i = txt.index("bottomMotion")
    j = txt.index("}", i)
    txt = txt[:i] + f"""bottomMotion
{{
    type        file;
    directory   "constant/bottomMotion";
    timeInterpolation  {r['method']};
""" + txt[j:]
    open(nh, "w").write(txt)
    f = bodyf(r["body"])
    times = np.round(np.arange(0, p["endTime"] + 1e-9, r["dtr"]), 6)
    write_bed(os.path.join(case, "constant", "bottomMotion"), GRID, times, [f(GRID, t) for t in times])


def theory_runs(p=None):
    st = _st()
    p = p or st.P
    tg = np.arange(0, p["endTime"] + 1e-9, 0.005)
    xg = np.array(st.GAUGES)
    return tg, {"rigid": st.theory(xg, tg), "def": st.theory(xg, tg, bedf=body_def)}


def table(root, p=None):
    st = _st()
    p = p or st.P
    tg, th = theory_runs(p)
    rec = {}
    for name in RUNS:
        f = os.path.join(root, name, "postProcessing", "gauges", "0", "eta.dat")
        if os.path.isfile(f):
            t, e = st.read(os.path.join(root, name))
            rec[name] = np.array([np.interp(tg, t, e[:, j]) for j in range(e.shape[1])]).T
    out = {}
    print("difference from the body of the solver (an), largest |d eta| over the four gauges [mm]"
          " and as a share of the range of an")
    for name in ("f01", "f02", "f05", "l02"):
        if name in rec and "an" in rec:
            d = np.abs(rec[name] - rec["an"]).max()
            out[name] = d
            print(f"  {name}: {1000 * d:.4f} mm, {d / np.ptp(rec['an']):.2e}")
    for name, body in (("an", "rigid"), ("f02", "rigid"), ("def", "def"), ("def5", "def")):
        if name in rec:
            st.score(f"{name} against linear theory", tg, th[body], lambda j: rec[name][:, j])
    return tg, th, rec


def plot(root, out, p=None):
    st = _st()
    p = p or st.P
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    tg, th, rec = table(root, p)
    fig, axs = plt.subplots(2, 2, figsize=(6.4, 4.4), sharex=True)
    for col, (body, runs) in enumerate((("rigid", (("an", "solver's body", "#1f5fa8", "-"),
                                                     ("f02", "files, 0.02 s, pchip", "#c0392b", "--"),
                                                     ("l02", "files, 0.02 s, linear", "#2e8b57", ":"))),
                                        ("def", (("def", "files, 3 layers", "#c0392b", "--"),
                                                 ("def5", "files, 5 layers", "#1f5fa8", "-."))))):
        for row, j in enumerate((0, 2)):
            ax = axs[row, col]
            ax.plot(tg, 1000 * th[body][:, j], "k", lw=0.9, label="linear theory")
            for name, lab, c, ls in runs:
                if name in rec:
                    ax.plot(tg, 1000 * rec[name][:, j], color=c, lw=0.9, ls=ls, label=lab)
            ax.set_title(("(a) rigid body" if col == 0 else "(b) spreading body") + f", $x = {st.GAUGES[j]:g}$ m",
                         fontsize=8, loc="left", pad=2)
            ax.grid(alpha=0.3)
            if col == 0:
                ax.set_ylabel(r"$\eta$ [mm]")
            if row == 1:
                ax.set_xlabel(r"$t$ [s]")
        axs[0, col].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    save(fig, out)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "build":
        os.makedirs(sys.argv[2], exist_ok=True)
        os.chdir(sys.argv[2])
        for name, r in RUNS.items():
            build(name, r)
    elif cmd == "table":
        table(sys.argv[2])
    elif cmd == "plot":
        plot(sys.argv[2], sys.argv[3])
