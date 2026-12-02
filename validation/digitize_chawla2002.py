#!/usr/bin/env python3
"""Measured wave heights of the monochromatic tests of Chawla & Kirby (2002,
J. Geophys. Res. 107, C7), read from the vector graphics of their Figure 8:
the 29 circles of each of the 12 panels, with the axes from the grid lines
(x: -5, 0, 5 m; y: steps of 1 or 0.5 as printed in the figure).

usage: digitize_chawla2002.py <paper.pdf> <out dir>

The paper is not distributed here.  Output: chawla2002_H.txt with the
columns test, x [m], H/H1 (H1: wave height at the first gauge, Table 2).
"""
import sys, os
import numpy as np
import pymupdf

TESTS = (3, 4, 5, 6, 9, 10, 11, 12, 15, 16, 17, 18)
YSTEP = (1, 0.5, 0.5, 0.5, 1, 1, 0.5, 0.5, 1, 1, 1, 1)        # value of the first grid line above zero
# Table 2: period [s] and wave height [m] at the first gauge (x = -5.2 m)
TABLE2 = {3: (1.2, 0.033), 4: (1.2, 0.066), 5: (1.2, 0.095), 6: (1.2, 0.126), 9: (1.3, 0.057), 10: (1.3, 0.084),
          11: (1.3, 0.104), 12: (1.3, 0.130), 15: (1.4, 0.071), 16: (1.4, 0.096), 17: (1.4, 0.117), 18: (1.4, 0.141)}


def read(pdf, page=6):
    dr = pymupdf.open(pdf)[page].get_drawings()
    frames = sorted([d["rect"] for d in dr if len(d["items"]) == 1 and d["items"][0][0] == "qu"],
                    key=lambda r: (round(r.y0), r.x0))
    lines = [d for d in dr if d["type"] == "s" and all(i[0] == "l" for i in d["items"])]
    circles = [d for d in dr if d["type"] == "s" and len(d["items"]) == 116]
    assert len(frames) == 12 and len(circles) == 12
    rows = []
    for k, r in enumerate(frames):
        gx, gy = set(), set()
        for d in lines:
            for it in d["items"]:
                p, q = it[1], it[2]
                if not (r.x0 - 1 <= min(p.x, q.x) and max(p.x, q.x) <= r.x1 + 1 and r.y0 - 1 <= min(p.y, q.y)
                        and max(p.y, q.y) <= r.y1 + 1):
                    continue
                if abs(p.x - q.x) < 0.01 and abs(p.y - q.y) > 0.5 * r.height and r.x0 + 1 < p.x < r.x1 - 1:
                    gx.add(round(p.x, 2))
                if abs(p.y - q.y) < 0.01 and abs(p.x - q.x) > 0.5 * r.width and r.y0 + 1 < p.y < r.y1 - 1:
                    gy.add(round(p.y, 2))
        gx, gy = sorted(gx), sorted(gy, reverse=True)
        assert len(gx) == 3, gx
        ax = np.polyfit(gx, [-5.0, 0.0, 5.0], 1)
        ay = np.polyfit([r.y1] + gy, YSTEP[k] * np.arange(len(gy) + 1), 1)
        d = [c for c in circles if r.x0 - 2 <= c["rect"].x0 and c["rect"].x1 <= r.x1 + 2
             and r.y0 - 2 <= c["rect"].y0 and c["rect"].y1 <= r.y1 + 4]
        assert len(d) == 1
        it = d[0]["items"]
        pts = []
        for j in range(0, 116, 4):
            P = np.array([[q.x, q.y] for c in it[j:j + 4] for q in (c[1], c[4])])
            pts.append(0.5 * (P.min(axis=0) + P.max(axis=0)))
        pts = np.array(sorted(pts, key=lambda p: p[0]))
        for px, py in pts:
            rows.append((TESTS[k], np.polyval(ax, px), np.polyval(ay, py)))
    return np.array(rows)


if __name__ == "__main__":
    rows = read(sys.argv[1])
    os.makedirs(sys.argv[2], exist_ok=True)
    np.savetxt(os.path.join(sys.argv[2], "chawla2002_H.txt"), rows, fmt="%d %.3f %.4f",
               header="Chawla & Kirby (2002), Fig. 8: test, x [m], H/H1")
    for t in TESTS:
        d = rows[rows[:, 0] == t]
        print(f"test {t:2d}: {len(d)} gauges, x {d[0,1]:.2f} to {d[-1,1]:.2f}, first H/H1 {d[0,2]:.3f}, max {d[:,2].max():.3f} at x {d[d[:,2].argmax(),1]:.2f}, last {d[-1,2]:.3f}")
