"""Create L1b inputs: mass-erosion branch (z >= z*) unit test.

Driven 1D flume (L = 100 m, h0 = 0.5 m) with a constant water-level slope.
The resulting bed shear stress sits above tau_mw, so the else branch of Eq. (6)
is active from the first morphological step.

Usage
-----
    python3 make_L1b.py [--workdir DIR] [--xbeach PATH]

Defaults: inputs are written to ``<this file>/runs/L1b``.
"""

from __future__ import annotations

import argparse
import math
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent

NX = 100
L = 100.0
H0 = 0.5
DX = L / NX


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

    d = (args.workdir / "L1b").resolve()
    d.mkdir(parents=True, exist_ok=True)

    # Geometry: flat 1D flume with a prescribed water-level slope
    with open(d / "x.grd", "w") as f:
        f.write(" ".join(str(float(i * DX)) for i in range(NX + 1)) + "\n")

    # bed.dep (depth = h0, posdwn = 1)
    with open(d / "bed.dep", "w") as f:
        f.write(" ".join([str(H0)] * (NX + 1)) + "\n")

    # ---- Forcing: constant water-level slope via tideloc = 2 ----
    # dz_ws chosen so tau_b lands in the mass-erosion branch with clear margin:
    # S = dz_ws / L, U = sqrt(S g h0 / cf), tau_b = cf rho U^2 = S g h0 rho.
    rho_w = 1025.0  # [kg/m3]
    g = 9.81  # [m/s2]
    cf = 0.005
    dz_ws = 0.10  # [m] => S = 1e-3, tau_b = rho g h0 S ~ 5.03 Pa
    s = dz_ws / L
    u_est = math.sqrt(s * g * H0 / cf)
    tau_b_est = cf * rho_w * u_est**2
    print(f"Estimated U = {u_est:.4f} m/s,  tau_b = {tau_b_est:.4f} Pa")

    # ---- Analytical erosion rate: else branch (z >= z*) ----
    # tau_mw = 0.15 < tau_ce = 0.30 => z* = ln(tau_mw/tau_ce)/beta < 0, so the
    # mass-erosion branch is active from the first step at beta = 0.
    # M_mw = M_ero keeps the monotonicity guard satisfied
    # (M_mw/M_ero = 1 >= tau_mw/tau_ce = 0.5).
    tau_ce = 0.30  # [Pa]
    tau_mw = 0.15  # [Pa]
    if tau_b_est > tau_ce:
        e_anal = 1.0e-4 * (tau_b_est - tau_ce) / tau_mw
    else:
        e_anal = 0.0
    print(f"Analytical E (else branch) = {e_anal:.6e} kg/m2/s")

    zs_left = dz_ws / 2.0
    zs_right = -dz_ws / 2.0

    # tide time series: constant for 200 s (tideloc=2: col1 = sea side, col2 = bay side)
    with open(d / "tide.txt", "w") as f:
        f.write("0.0    %.6f  %.6f\n" % (zs_left, zs_right))
        f.write("200.0  %.6f  %.6f\n" % (zs_left, zs_right))

    # params.txt -- one key per line, no inline comments after values
    params_lines = [
        "%%% XBeach L1b Verification: mass-erosion branch z >= z* unit test",
        "%%% Driven 1D flume, cohesive bed, tau_mw < tau_ce (else branch active)",
        "",
        "xfile       = x.grd",
        "depfile     = bed.dep",
        "nx          = %d" % NX,
        "ny          = 0",
        "posdwn      = 1",
        "vardx       = 0",
        "dx          = %.6f" % DX,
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
        "%%% Cohesive parameters (else branch test)",
        "sedtype     = 1",
        "tau_ce      = 0.3",
        "M_ero       = 1.0e-4",
        "tau_cd      = 0.15",
        "ws_mud      = 5.0e-4",
        "tau_mw      = 0.15",
        "M_mw        = 1.0e-4",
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
