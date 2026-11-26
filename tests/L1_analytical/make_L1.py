"""Create L1 Partheniades-Krone single-threshold unit-test inputs.

Geometry: flat 1D channel (nx = 9, dx = 1 m), no waves, cohesive bed.
tau_mw = 0 is the sentinel that deactivates the mass-erosion branch, so the run
exercises the surface branch of Eq. (6) only. The hydrostatic still column keeps
tau_b below tau_ce, which documents the no-erosion path of the same branch.

Usage
-----
    python3 make_L1.py [--workdir DIR] [--xbeach PATH]

Defaults: inputs are written to ``<this file>/runs/L1``. When ``--xbeach`` is
given, the model is executed in that directory after the inputs are written.
"""

from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--workdir",
        type=Path,
        default=HERE / "runs",
        help="Root directory for generated inputs (default: <script>/runs)",
    )
    parser.add_argument(
        "--xbeach",
        type=Path,
        default=None,
        help="Optional path to the xbeach executable; runs the model on completion",
    )
    args = parser.parse_args()

    d = (args.workdir / "L1").resolve()
    d.mkdir(parents=True, exist_ok=True)

    # x.grd
    with open(d / "x.grd", "w") as f:
        f.write(" ".join(str(float(i)) for i in range(10)) + "\n")

    # bed.dep  (depth = 2 m, posdwn = 1)
    with open(d / "bed.dep", "w") as f:
        f.write(" ".join(["2.0"] * 10) + "\n")

    # params.txt -- one key per line, no inline comments after values
    params_lines = [
        "%%% XBeach L1 Verification: Partheniades-Krone surface erosion unit test",
        "%%% Flat 1D channel, no waves, cohesive bed",
        "",
        "xfile       = x.grd",
        "depfile     = bed.dep",
        "nx          = 9",
        "ny          = 0",
        "posdwn      = 1",
        "vardx       = 0",
        "dx          = 1.0",
        "dy          = 1.0",
        "",
        "wavemodel   = 1",
        "thetamin    = 0.0",
        "thetamax    = 0.0",
        "dtheta      = 10.0",
        "",
        "tstop       = 100.0",
        "CFL         = 0.7",
        "",
        "zs0         = 0.0",
        "wbctype     = 0",
        "back        = abs_1d",
        "left        = wall",
        "right       = abs_1d",
        "",
        "morphology  = 1",
        "morfac      = 1",
        "",
        "sedcal      = 1",
        "ngd         = 1",
        "D50         = 0.0002",
        "D90         = 0.0003",
        "rhos        = 1300.0",
        "por         = 0.4",
        "",
        "sedtype     = 1",
        "tau_ce      = 0.3",
        "M_ero       = 1.0e-4",
        "tau_cd      = 0.15",
        "ws_mud      = 5.0e-4",
        "tau_mw      = 0.0",
        "beta_tc     = 0.0",
        "",
        "bedfriccoef = 0.005",
        "bedfriction = cf",
        "",
        "tstart      = 0.0",
        "tintg       = 10.0",
        "nglobalvar  = 6",
        "zb",
        "zs",
        "ero_coh",
        "depo_coh",
        "tau_c_bed",
        "taubx",
    ]

    (d / "params.txt").write_text("\n".join(params_lines) + "\n")

    print("Files created in", d)
    for fn in sorted(d.iterdir()):
        print(" ", fn.name, fn.stat().st_size, "bytes")

    if args.xbeach is not None:
        exe = args.xbeach.resolve()
        print("\nRunning:", exe)
        subprocess.run([str(exe)], cwd=d, check=True)


if __name__ == "__main__":
    main()
