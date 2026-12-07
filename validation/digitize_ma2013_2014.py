#!/usr/bin/env python3
"""Measurements and NHWAVE results read from the vector figures of

    Ma, Kirby, Su, Figlus, Shi (2013), Coastal Engineering 80, 68-78
    Ma, Shi, Hsiao, Wu (2014), Coastal Engineering 91, 84-98

for the comparisons of vegetation.py and porous.py.  The PDFs and the files
written here are not part of the repository.

    dubi_<case>_{lab,nhwave}.txt        Fig. 6 of 2013: x, H_rms
    lovas_bed.txt, lovas_canopy.txt     Fig. 10: x, z of the bed and of the
                                        top of the canopy
    lovas_<run>_{kelp,nokelp}_{lab,nhwave}.txt   Fig. 11: x, H_m0
    liu25_<k>_{lab,nhwave}.txt          Fig. 1 of 2014, frame k (t = 0.2 k s):
                                        x, surface level; nhwave is the run
                                        with alpha = 200, beta = 1.1
    liu35_<k>_{lab,nhwave}.txt          Fig. 2, frames at 0, 0.35, 0.75, 1.15,
                                        1.55, 1.95 s (20 layers)
    hieu_breakwater.txt                 Fig. 17: outline x, z
    hieu_g<k>_{lab,nhwave}.txt          Fig. 18: t, eta at the six gauges
                                        (40 layers)
    hieu_height_{lab,nhwave}.txt        Fig. 19: x/L, H/H_i
    lara_g<k>_{lab,nhwave}.txt          Figs. 4-5 of 2014: t, eta at the 15
                                        gauges of the 3D porous block (Lara
                                        et al. 2012; NHWAVE, 10 layers)
    st_<run>_{u,uw}_{lab,nhwave}.txt    Figs. 1 (R31) and 4 (R32) of 2013:
                                        u/u0 or -u'w'/u0^2, z/h (Shimizu &
                                        Tsujimoto 1994; NHWAVE with
                                        C_fe = 1.28 for R31, 1.33 for R32)

usage: digitize_ma2013_2014.py <2013.pdf> <2014.pdf> <output directory>
"""
import os
import sys
import numpy as np
import pymupdf
import figdig

DUBI = ["IR5WD63", "IR8WD57", "IR12WD44", "IR7WD68", "IR6WD75", "IR8WD104"]
SOLID = "[] 0"


def save(out, name, a, header):
    a = np.asarray(a, float)
    np.savetxt(os.path.join(out, name), a, fmt="%.5g", header=header)
    print(f"{name:32s} {len(a):4d} points")


def by_x(a):
    a = np.asarray(a, float)
    return a[np.argsort(a[:, 0], kind="stable")]


def curve(panel, solid=True, min_points=30, color=None):
    """The curve of a frame with the given dash style, its pieces joined."""
    xs, ys = [], []
    for c in panel.curves(min_points=min_points):
        if (c["dashes"] == SOLID) != solid:
            continue
        if color is not None and (c["color"] is None or np.abs(np.array(c["color"]) - color).max() > 0.2):
            continue
        xs.append(c["x"])
        ys.append(c["y"])
    if not xs:
        return np.empty((0, 2))
    return np.c_[np.concatenate(xs), np.concatenate(ys)]


def thin(a, n=200):
    return a[:: max(1, len(a) // n)]


def vegetation(pdf, out):
    for name, p in zip(DUBI, figdig.panels(pdf, 6)):
        save(out, f"dubi_{name}_lab.txt", by_x(p.circles()), "x [m] from the start of the canopy, H_rms [m] (Dubi & Torum 1997)")
        save(out, f"dubi_{name}_nhwave.txt", thin(by_x(curve(p))), "x [m], H_rms [m] (NHWAVE, Ma et al. 2013)")
    ps = figdig.panels(pdf, 8)
    bed = by_x(curve(ps[0], color=(0, 0, 1)))
    bed = bed[np.r_[True, np.diff(bed[:, 0]) > 1e-6]]
    save(out, "lovas_bed.txt", thin(bed, 150), "x [m], z of the bed [m] (Fig. 10)")
    top = curve(ps[0], solid=False, min_points=100)
    # the dashed outline: keep its upper side (above the bed)
    zb = np.interp(top[:, 0], bed[:, 0], bed[:, 1])
    up = top[top[:, 1] > zb + 0.1]
    save(out, "lovas_canopy.txt", thin(by_x(up), 60), "x [m], z of the top of the canopy [m] (Fig. 10)")
    for run, p in zip(("1", "2", "3"), ps[1:]):
        save(out, f"lovas_{run}_kelp_lab.txt", by_x(p.circles()), "x [m], H_m0 [m], kelp (Lovas & Torum 2001)")
        save(out, f"lovas_{run}_kelp_nhwave.txt", thin(by_x(curve(p))), "x [m], H_m0 [m], kelp (NHWAVE)")
        if len(p.plusses()):
            save(out, f"lovas_{run}_nokelp_lab.txt", by_x(p.plusses()), "x [m], H_m0 [m], no kelp (Lovas & Torum 2001)")
            save(out, f"lovas_{run}_nokelp_nhwave.txt", thin(by_x(curve(p, solid=False, min_points=100))),
                 "x [m], H_m0 [m], no kelp (NHWAVE)")


def refit_x(p):
    """x axis from the tick labels that lie on one line (a superscript in
    the axis title can pass for a label)."""
    v = np.array([a for a, _ in p.xticks], float)
    x = np.array([b for _, b in p.xticks], float)
    keep = np.ones(len(v), bool)
    while keep.sum() > 2:
        c = np.polyfit(x[keep], v[keep], 1)
        r = np.abs(np.polyval(c, x) - v)
        r[~keep] = 0
        if r.max() < 1e-3 * np.ptp(v[keep]):
            break
        keep[np.argmax(r)] = False
    p.ax = np.polyfit(x[keep], v[keep], 1)


def channel(pdf, out):
    for run, page, (iu, iw) in (("R31", 4, (0, 1)), ("R32", 5, (2, 3))):
        ps = figdig.panels(pdf, page)
        for q, i in (("u", iu), ("uw", iw)):
            p = ps[i]
            refit_x(p)
            what = "u/u0" if q == "u" else "-u'w'/u0^2"
            lab = p.circles()
            save(out, f"st_{run}_{q}_lab.txt", lab[np.argsort(lab[:, 1])],
                 f"{what}, z/h (Shimizu & Tsujimoto 1994, run {run})")
            c = curve(p, min_points=20, color=(0, 0, 1))
            c = c[np.argsort(c[:, 1])]
            save(out, f"st_{run}_{q}_nhwave.txt", thin(c, 150),
                 f"{what}, z/h (NHWAVE, Ma et al. 2013)")


def refit_y(p):
    """y axis without the tick positions that carry two labels (a label
    such as "0. 1" set in two pieces)."""
    v = np.array([a for a, _ in p.yticks], float)
    y = np.array([b for _, b in p.yticks], float)
    _, inv, cnt = np.unique(np.round(y, 1), return_inverse=True, return_counts=True)
    keep = cnt[inv] == 1
    p.ay = np.polyfit(y[keep], v[keep], 1)


def lara(pdf, out):
    ps = figdig.panels(pdf, 7)
    assert len(ps) == 15, len(ps)
    for k, p in enumerate(ps, 1):
        refit_y(p)
        lab = curve(p, solid=False, min_points=30, color=(0, 0, 1))
        save(out, f"lara_g{k}_lab.txt", by_x(lab), "t [s], eta [m] (Lara et al. 2012, gauge %d)" % k)
        nh = curve(p, solid=True, min_points=20, color=(1, 0, 0))
        save(out, f"lara_g{k}_nhwave.txt", thin(by_x(nh), 400), "t [s], eta [m] (NHWAVE, Ma et al. 2014)")


def porous(pdf, out):
    for tag, page, n in (("liu25", 5, 12), ("liu35", 6, 6)):
        ps = figdig.panels(pdf, page)
        assert len(ps) == n, len(ps)
        for k, p in enumerate(ps):
            save(out, f"{tag}_{k}_lab.txt", by_x(p.circles()), "x [m], surface level [m] (Liu et al. 1999)")
            c = curve(p, min_points=30)
            if len(c):
                save(out, f"{tag}_{k}_nhwave.txt", by_x(c), "x [m], surface level [m] (NHWAVE, alpha 200, beta 1.1)")
    ps = figdig.panels(pdf, 14)
    setup = ps[0]
    page = pymupdf.open(pdf)[13]
    for d in page.get_drawings():
        r = d["rect"]
        if d.get("fill") is not None and setup.rect[0] < r.x0 and r.x1 < setup.rect[2] \
                and setup.rect[1] < r.y0 and 20 < r.width < 80:
            pts = []
            for it in d["items"]:
                if it[0] == "l":
                    pts += [(it[1].x, it[1].y), (it[2].x, it[2].y)]
            if len(pts) >= 4:
                pts = np.array(pts)
                poly = np.c_[setup.X(pts[:, 0]), setup.Y(pts[:, 1])]
                _, i = np.unique(np.round(poly, 4), axis=0, return_index=True)
                save(out, "hieu_breakwater.txt", poly[np.sort(i)], "x [m], z [m] of the outline (Fig. 17)")
                break
    for k, p in enumerate(ps[1:], 1):
        save(out, f"hieu_g{k}_lab.txt", by_x(p.circles()), "t [s], eta [m] (Hieu & Tanimoto 2006)")
        c = [q for q in p.curves(min_points=100) if q["dashes"] == SOLID]
        c = max(c, key=lambda q: len(q["x"]))
        save(out, f"hieu_g{k}_nhwave.txt", thin(np.c_[c["x"], c["y"]], 400), "t [s], eta [m] (NHWAVE, 40 layers)")
    p = figdig.panels(pdf, 15)[0]
    save(out, "hieu_height_lab.txt", by_x(p.circles()), "x/L, H/H_i (Hieu & Tanimoto 2006)")
    c = [q for q in p.curves(min_points=100)]
    c = max(c, key=lambda q: len(q["x"]))
    save(out, "hieu_height_nhwave.txt", np.c_[c["x"], c["y"]], "x/L, H/H_i (NHWAVE)")


if __name__ == "__main__":
    os.makedirs(sys.argv[3], exist_ok=True)
    vegetation(sys.argv[1], sys.argv[3])
    channel(sys.argv[1], sys.argv[3])
    porous(sys.argv[2], sys.argv[3])
    lara(sys.argv[2], sys.argv[3])
