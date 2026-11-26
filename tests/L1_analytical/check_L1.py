"""Verify the L1 Partheniades-Krone single-threshold unit test against theory.

Usage
-----
    python3 check_L1.py [--nc PATH]

Default: ``<this file>/runs/L1/xboutput.nc``.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import netCDF4 as nc
import numpy as np

HERE = Path(__file__).resolve().parent

TAU_CE = 0.30  # [Pa]
M_ERO = 1.0e-4  # [kg/m2/s]
RHOS = 1300.0  # [kg/m3]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--nc",
        type=Path,
        default=HERE / "runs" / "L1" / "xboutput.nc",
        help="Path to xboutput.nc (default: <script>/runs/L1/xboutput.nc)",
    )
    args = parser.parse_args()

    if not args.nc.exists():
        raise SystemExit(f"ERROR: {args.nc} not found. Run make_L1.py first.")

    ds = nc.Dataset(args.nc)

    ero = ds["ero_coh"][:]  # (ntime, ny, nx)
    taubx = ds["taubx"][:]
    zb = ds["zb"][:]
    tauc = ds["tau_c_bed"][:]
    t_out = ds["globaltime"][:]

    print("ero_coh shape:", ero.shape, "  (ntime, ny, nx)")
    print("Times:", t_out[:])

    # Squeeze ny=1 dimension -> (ntime, nx)
    ero = np.squeeze(ero, axis=1)
    taubx = np.squeeze(taubx, axis=1)
    zb = np.squeeze(zb, axis=1)
    tauc = np.squeeze(tauc, axis=1)

    # Mid-domain cell
    i = 5
    print("")
    print("=== L1 Verification: mid-domain cell i=%d ===" % i)
    print("taubx  (final): %.6e Pa" % taubx[-1, i])
    print("tau_c  (final): %.6e Pa" % tauc[-1, i])
    print("ero_coh(final): %.6e kg/m2/s" % ero[-1, i])
    print("zb (t=0):       %.6f m" % zb[0, i])
    print("zb (final):     %.6f m" % zb[-1, i])

    # Analytical solution (surface branch only; tau_mw = 0 deactivates mass erosion)
    tau_b = float(taubx[-1, i])
    tstop = float(t_out[-1])

    if tau_b > TAU_CE:
        e_anal = M_ERO * (tau_b / TAU_CE - 1.0)
        dzb_anal = -e_anal / RHOS * tstop
    else:
        e_anal = 0.0
        dzb_anal = 0.0

    print("")
    print("=== Analytical Solution ===")
    print("tau_b used:      %.6e Pa" % tau_b)
    print("E_analytical:    %.6e kg/m2/s" % e_anal)
    print("dzb_analytical:  %.6e m (over %.1f s)" % (dzb_anal, tstop))
    print("dzb_model:       %.6e m" % (zb[-1, i] - zb[0, i]))
    print("")
    if e_anal > 0:
        err_ero = abs(float(ero[-1, i]) - e_anal) / e_anal * 100
        print("Relative error in ero_coh vs analytical: %.2f %%" % err_ero)
        if err_ero < 1.0:
            print("PASS: ero_coh matches analytical solution within 1%%")
        else:
            print("FAIL: discrepancy too large")
    else:
        print("tau_b <= tau_ce: no erosion expected (E=0)")

    ds.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
