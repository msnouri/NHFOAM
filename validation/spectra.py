#!/usr/bin/env python3
"""Wave components for the boundary wavemaker from spectra of a larger
model: SWAN spectral files (1D and 2D; SPECout, appendix D of the SWAN user
manual) or tables of the variance density.

    f, dirs, E = read_swan("point.sp2")           # E(f, theta) [m2/Hz/deg]
    comps = components_2d(f, dirs, E, main=0.0, n=400, seed=1)
    text = wave_entries(comps)                    # entries of theory irregular

Directions are returned in the Cartesian convention (direction towards
which the waves travel, counter-clockwise from the x axis) in degrees.
In the wave dictionary they are angles from `direction`.
"""
import math, sys
import numpy as np


def read_swan(path, location=0, time=0):
    """Read one location (and time) of a SWAN spectral file.

    Returns (f [Hz], dirs [deg] or None, E).  2D: E[nf, nd] in m2/Hz/deg
    with dirs.  1D: dirs None and E[nf, 3] = variance density [m2/Hz], mean
    direction [deg], directional spreading [deg]."""
    L = [l.split("$")[0].rstrip() if not l.lstrip().startswith("$") else "" for l in open(path)]
    L = [l for l in L if l.strip()]
    i = 0

    def key(l):
        return l.split()[0].upper()

    assert key(L[0]).startswith("SWAN"), "not a SWAN spectral file"
    i = 1
    f = dirs = None
    nautical = False
    quant = []
    blocks = []
    while i < len(L):
        k = key(L[i])
        if k in ("TIME",):
            i += 2
        elif k in ("LOCATIONS", "LONLAT"):
            n = int(L[i + 1].split()[0])
            i += 2 + n
        elif k in ("AFREQ", "RFREQ"):
            n = int(L[i + 1].split()[0])
            f = np.array([float(L[i + 2 + j].split()[0]) for j in range(n)])
            i += 2 + n
        elif k in ("NDIR", "CDIR"):
            nautical = k == "NDIR"
            n = int(L[i + 1].split()[0])
            dirs = np.array([float(L[i + 2 + j].split()[0]) for j in range(n)])
            i += 2 + n
        elif k == "QUANT":
            n = int(L[i + 1].split()[0])
            for j in range(n):
                quant.append((L[i + 2 + 3 * j].split()[0], L[i + 3 + 3 * j].split()[0],
                              float(L[i + 4 + 3 * j].split()[0])))
            i += 2 + 3 * n
        else:
            break
    nf = len(f)
    energy = quant[0][0].upper().startswith("EN")           # EnDens [J/m2/Hz]: divide by rho g
    exc = quant[0][2]
    cur = []
    while i < len(L):
        k = key(L[i])
        if len(L[i].split()) == 1 and k[0].isdigit() and "." in k and len(k) >= 15:
            cur = []                                         # time stamp yyyymmdd.hhmmss
            blocks.append(cur)
            i += 1
            continue
        if not blocks:
            blocks.append(cur)
        if k == "FACTOR":
            fac = float(L[i + 1].split()[0])
            rows = []
            vals = []
            i += 2
            while len(vals) < nf * len(dirs):
                vals += [float(v) for v in L[i].split()]
                i += 1
            a = np.array(vals).reshape(nf, len(dirs))
            cur.append(np.where(a == exc, 0.0, a * fac))
        elif k in ("ZERO", "NODATA"):
            cur.append(np.zeros((nf, len(dirs))) if dirs is not None else np.zeros((nf, 3)))
            i += 1
        elif k == "LOCATION":
            a = np.array([[float(v) for v in L[i + 1 + j].split()[:3]] for j in range(nf)])
            a[:, 0] = np.where(a[:, 0] == exc, 0.0, a[:, 0])
            cur.append(a)
            i += 1 + nf
        else:
            raise ValueError(f"unexpected line in {path}: {L[i]}")
    E = blocks[time][location]
    if energy:
        E = E.copy()
        if dirs is None:
            E[:, 0] /= 1025 * 9.81
        else:
            E /= 1025 * 9.81

    def cart(d):
        return (270.0 - d) % 360.0 if nautical else d

    if dirs is None:
        E = E.copy()
        E[:, 1] = cart(E[:, 1])
        return f, None, E
    return f, cart(dirs), E


def write_swan(path, f, dirs, E, x=0.0, y=0.0):
    """Write a 2D (dirs given, E[nf, nd] in m2/Hz/deg, Cartesian directions)
    or 1D (E[nf, 3]) SWAN spectral file with one location."""
    with open(path, "w") as o:
        o.write("SWAN   1                                Swan standard spectral file, version\n")
        o.write("$   written by NHFOAM validation/spectra.py\n")
        o.write(f"LOCATIONS\n     1\n {x:12.4f} {y:12.4f}\n")
        o.write(f"AFREQ\n{len(f):6d}\n" + "".join(f"{v:10.4f}\n" for v in f))
        if dirs is not None:
            o.write(f"CDIR\n{len(dirs):6d}\n" + "".join(f"{v:10.4f}\n" for v in dirs))
            o.write("QUANT\n     1\nVaDens\nm2/Hz/degr\n   -0.9900E+02\n")
            fac = max(E.max(), 1e-30) / 9998.0
            o.write(f"FACTOR\n{fac:18.8E}\n")
            for row in E:
                o.write(" ".join(f"{int(round(v / fac)):5d}" for v in row) + "\n")
        else:
            o.write("QUANT\n     3\nVaDens\nm2/Hz\n   -0.9900E+02\nCDIR\ndegr\n   -0.9990E+03\n"
                    "DSPRDEGR\ndegr\n   -0.9000E+01\nLOCATION     1\n")
            for row in E:
                o.write(f"{row[0]:14.6E} {row[1]:10.2f} {row[2]:10.2f}\n")


def _frequencies(f, n, fmin, fmax, rng):
    fmin = fmin or f[0]
    fmax = fmax or f[-1]
    df = (fmax - fmin) / n
    return fmin + (np.arange(n) + rng.random(n)) * df, df      # one frequency in each bin


def components_1d(f, E, main=0.0, n=300, fmin=None, fmax=None, seed=1, spread=True):
    """Components (amplitude, period, angle from `main` [deg], phase) of a
    1D spectrum E[nf] or E[nf, 3] (density, mean direction, spreading).
    One component per frequency bin, at a random frequency in the bin; with
    spreading its direction is drawn from a normal distribution around the
    mean direction of that frequency (single-summation method)."""
    rng = np.random.default_rng(seed)
    E = np.asarray(E, float)
    fi, df = _frequencies(f, n, fmin, fmax, rng)
    S = np.maximum(np.interp(fi, f, E if E.ndim == 1 else E[:, 0]), 0.0)
    ang = np.zeros(n)
    if E.ndim == 2:
        mean = np.interp(fi, f, np.unwrap(np.radians(E[:, 1])))
        ang = np.degrees(mean) - main
        if spread:
            ang = ang + np.interp(fi, f, E[:, 2]) * rng.standard_normal(n)
    ang = (ang + 180.0) % 360.0 - 180.0
    return np.c_[np.sqrt(2 * S * df), 1.0 / fi, ang, 2 * np.pi * rng.random(n)]


def components_2d(f, dirs, E, main=0.0, n=300, fmin=None, fmax=None, seed=1, maxAngle=85.0):
    """Components of a 2D spectrum E[nf, nd] [m2/Hz/deg]: one per frequency
    bin, its direction drawn from the directional distribution at that
    frequency, its amplitude from the density integrated over the
    directions within maxAngle of `main`."""
    rng = np.random.default_rng(seed)
    d = (np.asarray(dirs, float) - main + 180.0) % 360.0 - 180.0
    o = np.argsort(d)
    d, E = d[o], np.asarray(E, float)[:, o]
    dd = np.gradient(d)
    keep = np.abs(d) <= maxAngle
    fi, df = _frequencies(f, n, fmin, fmax, rng)
    out = []
    for ff in fi:
        row = np.array([np.interp(ff, f, E[:, j]) for j in range(len(d))]) * dd * keep
        tot = row.sum()
        if tot <= 0:
            out.append((0.0, 1.0 / ff, 0.0, 0.0))
            continue
        cdf = np.cumsum(row) / tot
        j = int(np.searchsorted(cdf, rng.random()))
        j = min(j, len(d) - 1)
        ang = d[j] + (rng.random() - 0.5) * dd[j]
        out.append((math.sqrt(2 * tot * df), 1.0 / ff, ang, 2 * math.pi * rng.random()))
    return np.array(out)


def hm0(comps):
    return 4 * math.sqrt(0.5 * (comps[:, 0] ** 2).sum())


def wave_entries(comps, ramp=None):
    """Entries of a wave dictionary (theory irregular with components)."""
    c = comps[comps[:, 0] > 0]
    body = "\n".join(f"    ({a:.8g} {T:.10g} {ang:.6g} {ph:.8g})" for a, T, ang, ph in c)
    r = f"rampTime    {ramp:g};\n" if ramp else ""
    return f"theory      irregular;\n{r}components\n(\n{body}\n);"


if __name__ == "__main__":
    f, dirs, E = read_swan(sys.argv[1])
    comps = components_1d(f, E) if dirs is None else components_2d(f, dirs, E)
    print(f"// Hm0 {hm0(comps):.4f} m, {len(comps)} components")
    print(wave_entries(comps))
