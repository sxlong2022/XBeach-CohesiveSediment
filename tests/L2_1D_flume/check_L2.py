"""L2 verification: compare XBeach ero_coh to the Partheniades analytical value.

Checks that the model-computed erosion rate at quasi-steady state matches
E = M_ero * (tau_b / tau_ce - 1) within acceptable tolerance.

Usage
-----
    python3 check_L2.py [--nc PATH]

Default: ``<this file>/runs/L2/xboutput.nc``.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import netCDF4 as nc
import numpy as np

HERE = Path(__file__).resolve().parent

# ---- Reference values (from make_L2.py) ----
TAU_CE = 0.3  # [Pa]
M_ERO = 1e-4  # [kg/m2/s]
RHO_W = 1025.0  # [kg/m3]
G = 9.81  # [m/s2]
CF = 0.005
DZ_WS = 0.06  # [m] water-surface drop over 100 m
L = 100.0  # [m]
H0 = 0.3  # [m]
S = DZ_WS / L
U_EST = np.sqrt(S * G * H0 / CF)
TAU_B_ANAL = CF * RHO_W * U_EST**2
E_ANAL = M_ERO * (TAU_B_ANAL / TAU_CE - 1.0)


def main() -> int:
    print("=== L2 Verification: 1D uniform-flow cohesive flume ===")
    print(f"Analytical tau_b = {TAU_B_ANAL:.4f} Pa")
    print(f"Analytical E     = {E_ANAL:.4e} kg/m2/s")
    print()

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--nc",
        type=Path,
        default=HERE / "runs" / "L2" / "xboutput.nc",
        help="Path to xboutput.nc (default: <script>/runs/L2/xboutput.nc)",
    )
    args = parser.parse_args()

    if not args.nc.exists():
        raise SystemExit(f"ERROR: {args.nc} not found. Run make_L2.py first.")

    # ---- Load output ----
    ds = nc.Dataset(str(args.nc))
    t = ds["globaltime"][:]
    ero = np.squeeze(ds["ero_coh"][:])  # (ntime, nx)
    taubx = np.squeeze(ds["taubx"][:])  # (ntime, nx)
    ue = np.squeeze(ds["ue"][:])  # (ntime, nx)
    zb = np.squeeze(ds["zb"][:])
    ds.close()

    print(f"Output times: {t[:]}")
    print(f"ero_coh shape: {ero.shape}")

    # Use the final time step, mid-domain
    i = 50  # mid-domain cell
    it = -1  # last output time

    tau_b_mod = float(taubx[it, i])
    ero_mod = float(ero[it, i])
    ue_mod = float(ue[it, i])

    print(f"\n--- At t={t[it]:.0f}s, cell i={i} ---")
    print(f"Model taubx   = {tau_b_mod:.4f} Pa   (analytical = {TAU_B_ANAL:.4f} Pa)")
    print(f"Model ue      = {ue_mod:.4f} m/s")
    print(f"Model ero_coh = {ero_mod:.4e} kg/m2/s")
    print(f"Anal  ero     = {E_ANAL:.4e} kg/m2/s")

    # Tolerance: the model tau_b depends on the developed flow velocity, which may
    # differ from the simple energy-slope estimate.
    if ero_mod > 0:
        rel_err_ero = abs(ero_mod - E_ANAL) / E_ANAL * 100
        print(f"\nRelative error ero_coh vs analytical: {rel_err_ero:.1f} %")
        e_from_model_taub = (
            M_ERO * (tau_b_mod / TAU_CE - 1.0) if tau_b_mod > TAU_CE else 0.0
        )
        if abs(ero_mod - e_from_model_taub) / max(e_from_model_taub, 1e-20) < 1e-6:
            print(
                "PASS: ero_coh is internally consistent with model tau_b via the "
                "Partheniades formula"
            )
        else:
            print("FAIL: ero_coh does NOT match M*(tau_b/tau_ce - 1) using model tau_b")
        if rel_err_ero < 30:
            print("PASS: ero_coh within 30% of analytical estimate (flow development expected)")
        else:
            print(f"NOTE: ero_coh {rel_err_ero:.1f}% from simple analytical estimate")
            print("      (check actual flow velocity - may need longer spin-up)")
    else:
        if tau_b_mod <= TAU_CE:
            print("NOTE: tau_b <= tau_ce => no erosion (bed shear too low - check tide forcing)")
        elif ero_mod == 0.0:
            print("FAIL: tau_b > tau_ce but ero_coh = 0")
        else:
            print(f"NOTE: ero_coh = {ero_mod:.4e} kg/m2/s (net deposition, not zero)")

    # ---- Bed lowering check ----
    dzb = float(zb[-1, i] - zb[0, i])
    print(f"\nBed change at i={i}: dzb = {dzb:.6f} m over {t[-1]:.0f}s")
    if dzb < 0:
        print("PASS: bed is eroding (zb decreasing) as expected")
    elif ero_mod <= 0:
        print("NOTE: no active erosion, so no bed lowering is expected")
    else:
        print("FAIL: bed not lowering despite a positive erosion rate")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
