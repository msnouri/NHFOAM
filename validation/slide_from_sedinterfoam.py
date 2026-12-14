#!/usr/bin/env python3
"""The thickness of a granular slide computed by sedInterFoam (or sedFoam),
as the bed displacement of NHFOAM (bottomMotion { type file; },
README 6.51).

For every time directory of a two-dimensional vertical case, the solid
volume fraction is interpolated linearly (on the Delaunay triangles of the
cell centres) onto vertical lines a distance dx apart. On each line the top
of the slide is the highest crossing of the iso-value threshold, and the
thickness is its height above the rigid bed, a piecewise-linear profile
given with --bed. The cell centres are read from <case>/<time>/C, which
OpenFOAM writes with

    postProcess -func writeCellCentres -time 0

The fields may be ascii or binary, compressed or not, and the case may be
decomposed (processor* directories).

usage:
    slide_from_sedinterfoam.py <case> <output folder> --bed "x1,z1 x2,z2 ..."
        [--field alpha.solid] [--threshold 0.3] [--vertical y]
        [--x0 X] [--x1 X] [--dx 0.005] [--dz 0.0005] [--zmax Z]
        [--start T] [--end T] [--time-offset T] [--x-offset X]

For the runs of Grilli et al. (2017) Test 17 (the slope z = 0.756 - 0.7 x
down to the flume bottom at x = 1.08 m, y vertical in the case):

    slide_from_sedinterfoam.py noDilatancy/step1_withSediments slide \\
        --bed "0,0.756 1.08,0 6,0" --vertical y --x0 0.37 --x1 3

The output folder holds the files x, times and 0, 1, ... of the bed
displacement, ready for constant/bottomMotion of an NHFOAM case (x in the
coordinates of the case plus --x-offset, times plus --time-offset).
"""
import argparse
import gzip
import os
import re
import sys
import numpy as np

from bed_file import write_bed

# ------------------------------------------------------- OpenFOAM fields

_NUM = re.compile(rb"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")


def _open(path):
    if os.path.isfile(path):
        return open(path, "rb").read()
    if os.path.isfile(path + ".gz"):
        return gzip.open(path + ".gz", "rb").read()
    raise FileNotFoundError(path)


def read_internal_field(path, ncells=None):
    """internalField of an OpenFOAM volScalarField or volVectorField, ascii
    or binary: an array (n,) or (n, 3)."""
    b = _open(path)
    binary = re.search(rb"format\s+binary\s*;", b[:2000]) is not None
    m = re.search(rb"scalar\s*=\s*(\d+)", b[:2000])
    sbytes = int(m.group(1)) // 8 if m else 8
    i = b.find(b"internalField")
    if i < 0:
        raise ValueError(f"{path}: no internalField")
    j = i + len(b"internalField")
    m = re.match(rb"\s*uniform\s+", b[j:])
    if m:
        k = j + m.end()
        if b[k:k + 1] == b"(":
            v = np.array([float(x) for x in _NUM.findall(b[k:b.find(b")", k)])])
        else:
            v = float(_NUM.match(b[k:]).group(0))
        if ncells is None:
            raise ValueError(f"{path}: uniform field, the number of cells is needed")
        return np.tile(v, (ncells, 1)).squeeze() if np.ndim(v) else np.full(ncells, v)
    m = re.match(rb"\s*nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", b[j:])
    if not m:
        raise ValueError(f"{path}: cannot read the internalField")
    kind, n = m.group(1), int(m.group(2))
    ncomp = {b"scalar": 1, b"vector": 3}[kind]
    k = j + m.end()
    if binary:
        dt = np.dtype("<f8") if sbytes == 8 else np.dtype("<f4")
        v = np.frombuffer(b, dtype=dt, count=n * ncomp, offset=k).astype(float)
    else:
        end = b.find(b"\n)", k)
        v = np.array(_NUM.findall(b[k:end]), dtype=float)
        if v.size != n * ncomp:
            raise ValueError(f"{path}: {v.size} numbers, expected {n * ncomp}")
    return v.reshape(n, 3) if ncomp == 3 else v


def time_dirs(root):
    out = []
    for name in os.listdir(root):
        p = os.path.join(root, name)
        if not os.path.isdir(p):
            continue
        try:
            out.append((float(name), name))
        except ValueError:
            pass
    return sorted(out)


def find_centres(root):
    """The cell centres of a case or processor directory: C in the first
    time directory that has it."""
    for _, name in time_dirs(root):
        p = os.path.join(root, name, "C")
        if os.path.isfile(p) or os.path.isfile(p + ".gz"):
            return read_internal_field(p)
    raise FileNotFoundError(
        f"no cell centres in {root}: run 'postProcess -func writeCellCentres -time 0'"
        + (" -parallel" if os.path.basename(root).startswith("processor") else ""))


# ------------------------------------------------------- the slide surface

def bed_profile(text):
    pts = np.array([[float(v) for v in p.split(",")] for p in text.split()])
    order = np.argsort(pts[:, 0])
    return pts[order, 0], pts[order, 1]


class Sampler:
    """Linear interpolation from the cell centres onto vertical lines."""

    def __init__(self, xc, zc, xs, zbed, zmax, dz):
        from scipy.spatial import Delaunay
        from scipy.sparse import csr_matrix
        self.xs, self.zbed = xs, zbed
        self.z = [np.arange(zb, zmax + 0.5 * dz, dz) for zb in zbed]
        pts = np.column_stack([np.repeat(xs, [len(z) for z in self.z]), np.concatenate(self.z)])
        tri = Delaunay(np.column_stack([xc, zc]))
        s = tri.find_simplex(pts)
        inside = s >= 0
        T = tri.transform[s[inside]]
        bary = np.einsum("ijk,ik->ij", T[:, :2, :], pts[inside] - T[:, 2, :])
        w = np.column_stack([bary, 1 - bary.sum(axis=1)])
        rows = np.repeat(np.nonzero(inside)[0], 3)
        cols = tri.simplices[s[inside]].ravel()
        self.W = csr_matrix((w.ravel(), (rows, cols)), shape=(len(pts), len(xc)))
        self.inside = inside
        self.split = np.cumsum([len(z) for z in self.z])[:-1]

    def thickness(self, alpha, thr):
        a = np.where(self.inside, self.W @ alpha, 0.0)
        out = np.zeros(len(self.xs))
        top = 0
        for i, (z, ai) in enumerate(zip(self.z, np.split(a, self.split))):
            above = np.nonzero(ai >= thr)[0]
            if above.size == 0:
                continue
            k = above[-1]
            if k == len(z) - 1:
                zc = z[-1]
                top += 1
            else:
                zc = z[k] + (thr - ai[k]) * (z[k + 1] - z[k]) / (ai[k + 1] - ai[k])
            out[i] = max(zc - self.zbed[i], 0.0)
        if top:
            print(f"  warning: the slide reaches the top of the scan (zmax) on {top} lines")
        return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case")
    ap.add_argument("out")
    ap.add_argument("--bed", required=True, help='rigid bed "x1,z1 x2,z2 ..." in the coordinates of the case')
    ap.add_argument("--field", default="alpha.solid")
    ap.add_argument("--threshold", type=float, default=0.3)
    ap.add_argument("--vertical", default="y", choices=("y", "z"))
    ap.add_argument("--x0", type=float)
    ap.add_argument("--x1", type=float)
    ap.add_argument("--dx", type=float, default=0.005)
    ap.add_argument("--dz", type=float, default=0.0005)
    ap.add_argument("--zmax", type=float)
    ap.add_argument("--start", type=float, default=-np.inf)
    ap.add_argument("--end", type=float, default=np.inf)
    ap.add_argument("--time-offset", type=float, default=0.0)
    ap.add_argument("--x-offset", type=float, default=0.0)
    a = ap.parse_args(argv)

    procs = sorted((d for d in os.listdir(a.case) if re.fullmatch(r"processor\d+", d)),
                   key=lambda d: int(d[9:]))
    roots = [a.case]
    if not any(os.path.isfile(os.path.join(a.case, n, a.field)) or
               os.path.isfile(os.path.join(a.case, n, a.field + ".gz")) for _, n in time_dirs(a.case)):
        if not procs:
            sys.exit(f"no {a.field} in the time directories of {a.case}")
        roots = [os.path.join(a.case, p) for p in procs]
    iv = {"y": 1, "z": 2}[a.vertical]
    Cs = [find_centres(r) for r in roots]
    C = np.vstack(Cs)
    xc, zc = C[:, 0], C[:, iv]
    print(f"{len(xc)} cells from {len(roots)} director{'y' if len(roots) == 1 else 'ies'}")

    bx, bz = bed_profile(a.bed)
    x0 = xc.min() if a.x0 is None else a.x0
    x1 = xc.max() if a.x1 is None else a.x1
    zmax = zc.max() if a.zmax is None else a.zmax
    xs = np.round(np.arange(x0, x1 + 0.5 * a.dx, a.dx), 10)
    zbed = np.interp(xs, bx, bz)
    keep = (xc >= x0 - 5 * a.dx) & (xc <= x1 + 5 * a.dx) & (zc <= zmax + 5 * a.dz)
    S = Sampler(xc[keep], zc[keep], xs, zbed, zmax, a.dz)

    times = [(t, n) for t, n in time_dirs(roots[0]) if a.start - 1e-9 <= t <= a.end + 1e-9
             and (os.path.isfile(os.path.join(roots[0], n, a.field))
                  or os.path.isfile(os.path.join(roots[0], n, a.field + ".gz")))]
    if not times:
        sys.exit("no time directory with the field")
    recs = []
    for t, n in times:
        alpha = np.concatenate([read_internal_field(os.path.join(r, n, a.field), ncells=len(c))
                                for r, c in zip(roots, Cs)])[keep]
        h = S.thickness(alpha, a.threshold)
        recs.append(h)
        print(f"  t = {t:g} s: largest thickness {1000 * h.max():.1f} mm, "
              f"area {h.sum() * a.dx:.5f} m2")
    write_bed(a.out, xs + a.x_offset, np.array([t for t, _ in times]) + a.time_offset, recs)
    print(f"wrote {len(recs)} records of {len(xs)} points to {a.out}")


# ------------------------------------------------------- a check

HEADER = """FoamFile
{{
    version     2.0;
    format      {fmt};
    arch        "LSB;label=32;scalar=64";
    class       {cls};
    location    "{loc}";
    object      {obj};
}}

dimensions      [0 0 0 0 0 0 0];

internalField   nonuniform List<{kind}> 
{n}
("""


def write_field(path, values, fmt="binary"):
    """An OpenFOAM internalField (boundaryField left empty), as
    sedInterFoam and postProcess write it."""
    v = np.asarray(values, float)
    vec = v.ndim == 2
    head = HEADER.format(fmt=fmt, cls="volVectorField" if vec else "volScalarField",
                         loc=os.path.basename(os.path.dirname(path)), obj=os.path.basename(path),
                         kind="vector" if vec else "scalar", n=len(v))
    with open(path, "wb") as f:
        f.write(head.encode())
        if fmt == "binary":
            f.write(v.astype("<f8").tobytes())
        else:
            f.write(b"\n")
            for row in v:
                f.write((("(%.12g %.12g %.12g)" % tuple(row)) if vec else ("%.12g" % row)).encode() + b"\n")
        f.write(b")\n;\n\nboundaryField\n{\n}\n")


def selftest(folder):
    """A slide of known shape on the slope of Grilli et al. (2017), on
    scattered cell centres with a diffuse interface, written as a
    sedInterFoam case (binary and ascii fields, then decomposed in two
    processor directories); the thickness read back is compared with the
    shape."""
    rng = np.random.default_rng(1)
    h0 = 0.0025
    gx, gz = np.meshgrid(np.arange(0.37, 1.6, h0), np.arange(0.0, 0.5, h0))
    x = (gx + rng.uniform(-0.3, 0.3, gx.shape) * h0).ravel()
    z = (gz + rng.uniform(-0.3, 0.3, gz.shape) * h0).ravel()
    zb = np.maximum(0.756 - 0.7 * x, 0.0)
    keep = z > zb + 0.3 * h0
    x, z, zb = x[keep], z[keep], zb[keep]
    C = np.column_stack([x, z, np.full(x.size, 0.04)])

    def shape(xx, t):
        """A mound that slides down and spreads: half-length 0.08 + 0.3 t,
        height 0.1 m times 0.08/(half-length)."""
        L = 0.08 + 0.3 * t
        xm = 0.73 + 0.9 * t ** 2
        return 0.1 * 0.08 / L * np.maximum(1 - ((xx - xm) / L) ** 2, 0)

    times = (0.0, 0.2, 0.4, 0.6)
    phi, delta = 0.61, 0.0015
    os.makedirs(folder, exist_ok=True)
    for kind in ("serial", "parallel"):
        case = os.path.join(folder, kind)
        parts = [np.arange(x.size)] if kind == "serial" else [np.nonzero(x < 0.9)[0], np.nonzero(x >= 0.9)[0]]
        for ip, idx in enumerate(parts):
            root = case if kind == "serial" else os.path.join(case, f"processor{ip}")
            for i, t in enumerate(times):
                d = os.path.join(root, f"{t:g}")
                os.makedirs(d, exist_ok=True)
                if i == 0:
                    write_field(os.path.join(d, "C"), C[idx])
                top = zb[idx] + shape(x[idx], t)
                a = np.where(shape(x[idx], t) > 0, phi * 0.5 * (1 - np.tanh((z[idx] - top) / delta)), 0.0)
                write_field(os.path.join(d, "alpha.solid"), a, fmt="ascii" if i == 1 else "binary")
        out = os.path.join(folder, kind + "_bed")
        main([case, out, "--bed", "0,0.756 1.08,0 6,0", "--x0", "0.4", "--x1", "1.5", "--dx", "0.005"])
        from bed_file import read_bed
        xs, _, tr, rec = read_bed(out)
        err = [np.abs(rec[k, 0] - shape(xs, t)).max() for k, t in enumerate(tr)]
        print(f"{kind}: largest error of the thickness {1000 * max(err):.3f} mm "
              f"(largest thickness {1000 * rec.max():.1f} mm, cells {h0 * 1000:g} mm)")
    return max(err)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "selftest":
        selftest(sys.argv[2])
    else:
        main()
