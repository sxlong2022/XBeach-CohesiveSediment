"""Create three L1 sub-test inputs for the Partheniades / mass-erosion unit test.

Hydrodynamic setup (identical for A, B, C):
    1D channel, L = 100 m, dx = 1 m, h0 = 0.3 m
    Water-level slope S = 6e-4 (dz = 0.06 m over 100 m)
    => tau_b = rho g h0 S ~ 1.8 Pa
    cf = 0.005; tideloc = 2 forcing (identical method to the L2 test)

Sub-test distinctions (only tau_mw differs):
    A  tau_mw = 0       (Partheniades only, Eq. 1 always active)
    B  tau_mw = 0.5 Pa  (tau_b ~ 1.8 Pa > tau_mw => mass-erosion branch, Eq. 6)
    C  tau_mw = 1000    (effectively inactive => same result as A)

Usage
-----
    python3 make_L1_ABC.py [--workdir DIR] [--xbeach PATH]

Defaults: inputs are written to ``<this file>/runs/`` as L1test_A/B/C.
"""

from __future__ import annotations

import argparse
import math
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent

# ── Geometry ──────────────────────────────────────────────────────────────────
NX = 99
DX = 1.0
L = (NX + 1) * DX  # 100 m
H0 = 0.3
CF = 0.005
RHO = 1025.0
G = 9.81
DZ_WS = 0.06  # same as L2; S = 6e-4
S = DZ_WS / L
U_EST = math.sqrt(S * G * H0 / CF)
TAU_B_EST = CF * RHO * U_EST**2
ZS_LEFT = DZ_WS / 2.0
ZS_RIGHT = -DZ_WS / 2.0
TAU_CE = 0.3
M_ERO = 1e-4
TAU_MW = {"A": 0.0, "B": 0.5, "C": 1000.0}
M_MW = {"A": 1e-4, "B": 5e-4, "C": 1e-4}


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
        help="Optional path to the xbeach executable; runs all three sub-tests",
    )
    args = parser.parse_args()

    root = args.workdir.resolve()
    dirs = {key: root / f"L1test_{key}" for key in ("A", "B", "C")}

    print(f"S={S:.4e}  U_est={U_EST:.4f} m/s  tau_b_est={TAU_B_EST:.4f} Pa")
    for k, tmw in TAU_MW.items():
        if TAU_B_EST > TAU_CE:
            if tmw <= 0.0 or TAU_B_EST <= tmw:
                e_anal = M_ERO * (TAU_B_EST / TAU_CE - 1.0)
                branch = "surface"
            else:
                e_anal = M_ERO * (tmw / TAU_CE - 1.0) + M_MW[k] * (TAU_B_EST - tmw) / tmw
                branch = "MASS (continuous Eq. 6)"
        else:
            e_anal = 0.0
            branch = "none"
        print(f"  {k}: tau_mw={tmw}  branch={branch}  E_anal={e_anal:.4e} kg/m2/s")

    x_vals = [float(i) * DX for i in range(NX + 1)]
    depth_vals = [H0] * (NX + 1)

    for key, d in dirs.items():
        d.mkdir(parents=True, exist_ok=True)

        with open(d / "x.grd", "w") as f:
            f.write(" ".join(f"{v:.1f}" for v in x_vals) + "\n")

        with open(d / "bed.dep", "w") as f:
            f.write(" ".join(f"{v:.2f}" for v in depth_vals) + "\n")

        with open(d / "tide.txt", "w") as f:
            f.write(f"0.0    {ZS_LEFT:.6f}  {ZS_RIGHT:.6f}\n")
            f.write(f"200.0  {ZS_LEFT:.6f}  {ZS_RIGHT:.6f}\n")

        params_lines = [
            f"%%% XBeach L1 Sub-test {key}: Partheniades/mass-erosion unit test",
            f"%%% tau_mw {TAU_MW[key]} Pa for this sub-test",
            "",
            "xfile       = x.grd",
            "depfile     = bed.dep",
            f"nx          = {NX}",
            "ny          = 0",
            "posdwn      = 1",
            "vardx       = 0",
            f"dx          = {DX:.1f}",
            "dy          = 1.0",
            "",
            "wavemodel   = 1",
            "thetamin    = 0.0",
            "thetamax    = 0.0",
            "dtheta      = 10.0",
            "",
            "wbctype     = 0",
            "left        = abs_1d",
            "right       = abs_1d",
            "back        = abs_1d",
            "zs0         = 0.0",
            "tideloc     = 2",
            "zs0file     = tide.txt",
            "paulrevere  = 0",
            "",
            "tstop       = 200.0",
            "CFL         = 0.7",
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
            f"tau_ce      = {TAU_CE}",
            f"M_ero       = {M_ERO:.2e}",
            f"M_mw        = {M_MW[key]:.2e}",
            "tau_cd      = 0.15",
            "ws_mud      = 5.0e-4",
            f"tau_mw      = {TAU_MW[key]}",
            "beta_tc     = 0.0",
            "",
            f"bedfriccoef = {CF}",
            "bedfriction = cf",
            "",
            "tstart      = 0.0",
            "tintg       = 20.0",
            "nglobalvar  = 6",
            "zb",
            "zs",
            "ero_coh",
            "depo_coh",
            "tau_c_bed",
            "taubx",
        ]

        (d / "params.txt").write_text("\n".join(params_lines) + "\n")

    print("\n--- Files created ---")
    for key, d in dirs.items():
        print(f"Sub-test {key}: {d}")
        for fn in sorted(d.iterdir()):
            print(f"  {fn.name}  {fn.stat().st_size} bytes")

    if args.xbeach is not None:
        exe = args.xbeach.resolve()
        for key, d in dirs.items():
            print(f"\nRunning sub-test {key}:", exe)
            subprocess.run([str(exe)], cwd=d, check=True)


if __name__ == "__main__":
    main()
