#!/usr/bin/env python3
"""The runs of README 6.42 and 6.44 on the measured bed of Ting & Kirby's beach: the
k-omega closure kOmegaLF alone, with the flux of k through the surface of
the breaking fronts (kSurfaceFlux C), with the surface without tangential
stress (nhStressFreeVelocity), with the mass flux, the stress and the
momentum flux of the roller (rollerFlux 0.9; rollerStress 1;
rollerMomentum 1;), and combinations of these, with five and ten layers.
All use the present default breaking set, wall functions and no
quadratic friction, run for 60 s and average from 40 s (UMean, etaMean,
kMean, nutMean).

usage: tk_kflux.py <dir>
    builds <dir>/L<layers>_<run> and <dir>/Allrun, which runs them one
    after another (about 6 min for five layers and 10 min for ten on one
    core); the figures of 6.42 are
        plot_tke.py <fig7.dat> <out.png> <dir>/L5_base:... <dir>/L5_kf:... ...
        plot_undertow.py <fig5.dat> <out.png> <dir>/L5_base:... ...
"""
import os
import sys

import wetdry

# run: (kSurfaceFlux C, roller: None | "flux" | "flux and stress" |
#       "flux, stress and momentum", stress free)
RUNS = {
    "base": (0, None, False),
    "sf": (0, None, True),
    "kf": (0.25, None, False),
    "kf10": (0.1, None, False),
    "rf": (0, "flux", False),
    "kf10rf": (0.1, "flux", False),
    "rfrs": (0, "flux and stress", False),
    "kf10rfrs": (0.1, "flux and stress", False),
    "rfrsrm": (0, "flux, stress and momentum", False),
    "kf10rfrsrm": (0.1, "flux, stress and momentum", False),
    "kf05rfrsrm": (0.05, "flux, stress and momentum", False),
}
# 6.44: the set with the length scale at the surface (kSurfaceLength L), and
# the closure alone and the set on a slip bed with the quadratic friction
# run: (C, roller, stress free, L, slip bed)
RUNS2 = {
    "c05_l01": (0.05, "flux, stress and momentum", False, 0.1, False),
    "c05_l03": (0.05, "flux, stress and momentum", False, 0.3, False),
    "c05_l10": (0.05, "flux, stress and momentum", False, 1.0, False),
    "c05_l30": (0.05, "flux, stress and momentum", False, 3.0, False),
    "c05_l100": (0.05, "flux, stress and momentum", False, 10.0, False),
    "kw_slip": (0, None, False, 0, True),
    "c05_slip": (0.05, "flux, stress and momentum", False, 0, True),
}
LAYERS2 = {5: list(RUNS2), 10: ["c05_slip"]}
LAYERS = {5: list(RUNS),
          10: ["base", "sf", "kf10", "rf", "rfrs", "kf10rfrs", "rfrsrm",
               "kf10rfrsrm", "kf05rfrsrm"]}


def build(case, nz, C=0.0, roller=None, stress_free=False, length=0.0,
          slip=False):
    extra = ""
    if C > 0:
        extra += f"\n    kSurfaceFlux {C:g};"
    if length > 0:
        extra += f"\n    kSurfaceLength {length:g};"
    if roller:
        extra += "\n    rollerFlux  0.9;"
    if roller and "stress" in roller:
        extra += "\n    rollerStress 1;"
    if roller and "momentum" in roller:
        extra += "\n    rollerMomentum 1;"
    wetdry.tingkirby(case, nz=nz, nPeriods=30, brk_model="hybrid",
                     brk_defaults=True, alpha=None,
                     Cd=0.006 if slip else 0,
                     rans=dict(noslip_bottom=False) if slip else {},
                     averaging=40, avg_fields=["k", "nut"],
                     stress_free=stress_free, brk_extra=extra)


def main(argv):
    top = os.path.abspath(argv[0])
    os.makedirs(top, exist_ok=True)
    cases = []
    for nz, names in LAYERS.items():
        for name in names:
            case = os.path.join(top, f"L{nz}_{name}")
            build(case, nz, *RUNS[name])
            cases.append(os.path.basename(case))
    for nz, names in LAYERS2.items():
        for name in names:
            case = os.path.join(top, f"L{nz}_{name}")
            build(case, nz, *RUNS2[name])
            cases.append(os.path.basename(case))
    with open(os.path.join(top, "Allrun"), "w") as f:
        f.write("#!/bin/sh\ncd \"${0%/*}\" || exit 1\nfor c in "
                + " ".join(cases) + "\ndo\n    (cd $c && ./Allrun)\ndone\n")
    os.chmod(os.path.join(top, "Allrun"), 0o755)
    print("built", len(cases), "cases in", top)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1:])
