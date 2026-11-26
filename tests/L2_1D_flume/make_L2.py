"""Create L2 inputs: 1D uniform-flow cohesive flume (hydro-morphodynamic coupling).

A water-level slope drives a known bed shear stress, so the model erosion rate
can be compared against the Partheniades surface law.

Reference: Mehta & Partheniades (1982) order-of-magnitude validation.

Usage
-----
    python3 make_L2.py [--workdir DIR] [--xbeach PATH]

Defaults: inputs are written to ``<this file>/runs/L2``.
"""

from __future__ import annotations

import argparse
import math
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

    d = (args.workdir / "L2").resolve()
    d.mkdir(parents=True, exist_ok=True)

    # ---- Geometry ----
    nx = 99  # 100 cells => nx = 99 intervals
    dx = 1.0  # [m]
    length = (nx + 1) * dx  # 100 m
    h0 = 0.3  # water depth [m]

    # ---- x grid ----
    with open(d / "x.grd", "w") as f:
        f.write(" ".join(str(float(i * dx)) for i in range(nx + 1)) + "\n")

    # ---- bed depth (posdwn = 1 => positive downward depth) ----
    with open(d / "bed.dep", "w") as f:
        f.write(" ".join([str(h0)] * (nx + 1)) + "\n")

    # ---- Estimate tau_b for the chosen slope ----
    rho_w = 1025.0  # [kg/m3]
    g = 9.81  # [m/s2]
    cf = 0.005  # bed friction coefficient (same as params.txt)
    # For quadratic friction: tau_b = cf * rho * U^2 with S*g*h = cf*U^2.
    # zs_left > zs_right forces offshore-directed flow.
    dz_ws = 0.06  # [m] water-surface drop over L = 100 m => S = 6e-4
    s = dz_ws / length
    u_est = math.sqrt(s * g * h0 / cf)
    tau_b_est = cf * rho_w * u_est**2
    print(f"Estimated U = {u_est:.4f} m/s,  tau_b = {tau_b_est:.4f} Pa")

    # ---- Analytical erosion rate ----
    tau_ce = 0.3  # [Pa]
    m_ero = 1e-4  # [kg/m2/s]
    e_anal = m_ero * (tau_b_est / tau_ce - 1.0) if tau_b_est > tau_ce else 0.0
    print(f"Analytical E = {e_anal:.6e} kg/m2/s")

    # ---- Tidal boundary: constant water-level slope ----
    zs_left = dz_ws / 2.0
    zs_right = -dz_ws / 2.0

    # tide time series: constant for 200 s (tideloc=2: col1 = sea side, col2 = bay side)
    with open(d / "tide.txt", "w") as f:
        f.write("0.0    %.6f  %.6f\n" % (zs_left, zs_right))
        f.write("200.0  %.6f  %.6f\n" % (zs_left, zs_right))

    # ---- params.txt ----
    params_lines = [
        "%%% XBeach L2 Validation: 1D uniform-flow cohesive flume",
        "",
        "xfile       = x.grd",
        "depfile     = bed.dep",
        "nx          = %d" % nx,
        "ny          = 0",
        "posdwn      = 1",
        "vardx       = 0",
        "dx          = %.1f" % dx,
        "dy          = 1.0",
        "",
        "wavemodel   = 1",
        "thetamin    = 0.0",
        "thetamax    = 0.0",
        "dtheta      = 10.0",
        "",
        "tstop       = 200.0",
        "CFL         = 0.7",
        "",
        "%%% Water level boundaries",
        "left        = abs_1d",
        "right       = abs_1d",
        "back        = abs_1d",
        "wbctype     = 0",
        "zs0         = 0.0",
        "",
        "%%% Tide forcing (constant water-level slope, tideloc=2)",
        "tideloc     = 2",
        "zs0file     = tide.txt",
        "paulrevere  = 0",
        "",
        "%%% Morphology",
        "morphology  = 1",
        "morfac      = 1",
        "",
        "%%% Sediment",
        "sedcal      = 1",
        "ngd         = 1",
        "D50         = 0.0002",
        "D90         = 0.0003",
        "rhos        = 1300.0",
        "por         = 0.4",
        "",
        "%%% Cohesive model",
        "sedtype     = 1",
        "tau_ce      = %.4f" % tau_ce,
        "M_ero       = %.2e" % m_ero,
        "tau_cd      = 0.15",
        "ws_mud      = 5.0e-4",
        "tau_mw      = 0.0",
        "beta_tc     = 0.0",
        "",
        "%%% Bed friction",
        "bedfriccoef = %.4f" % cf,
        "bedfriction = cf",
        "",
        "%%% Output",
        "tstart      = 0.0",
        "tintg       = 20.0",
        # ccg/Susg/Svsg carry the suspended storage and face fluxes that the
        # mass-balance audit (Table 3) needs, so they are always exported.
        "nglobalvar  = 10",
        "zb",
        "zs",
        "ero_coh",
        "depo_coh",
        "tau_c_bed",
        "taubx",
        "ue",
        "ccg",
        "Susg",
        "Svsg",
    ]

    (d / "params.txt").write_text("\n".join(params_lines) + "\n")

    print("\nFiles created in", d)
    for fn in sorted(d.iterdir()):
        print(" ", fn.name, fn.stat().st_size, "bytes")

    print("\n--- Expected values for check_L2.py ---")
    print(f"tau_b_est  = {tau_b_est:.6f} Pa")
    print(f"E_anal     = {e_anal:.6e} kg/m2/s")
    print(f"dz_ws      = {dz_ws} m (water surface drop over {length} m)")

    if args.xbeach is not None:
        exe = args.xbeach.resolve()
        print("\nRunning:", exe)
        subprocess.run([str(exe)], cwd=d, check=True)


if __name__ == "__main__":
    main()
