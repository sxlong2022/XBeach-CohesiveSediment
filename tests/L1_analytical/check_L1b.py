"""Verify the L1b mass-erosion branch unit test against theory.

Usage
-----
    python3 check_L1b.py [--nc PATH]

Default: ``<this file>/runs/L1b/xboutput.nc``.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import netCDF4 as nc
import numpy as np

HERE = Path(__file__).resolve().parent

TAU_CE = 0.30  # [Pa]
TAU_MW = 0.15  # [Pa]
M_MW = 1.0e-4  # [kg/m2/s]
RHOS = 1300.0  # [kg/m3]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--nc",
        type=Path,
        default=HERE / "runs" / "L1b" / "xboutput.nc",
        help="Path to xboutput.nc (default: <script>/runs/L1b/xboutput.nc)",
    )
    args = parser.parse_args()

    if not args.nc.exists():
        raise SystemExit(f"ERROR: {args.nc} not found. Run make_L1b.py first.")

    ds = nc.Dataset(args.nc)

    ero = ds["ero_coh"][:]  # (ntime, ny, nx)
    taubx = ds["taubx"][:]
    zb = ds["zb"][:]
    tauc = ds["tau_c_bed"][:]
    t_out = ds["globaltime"][:]

    print("ero_coh shape:", ero.shape, "  (ntime, ny, nx)")
    print("Times:", t_out[:])

    ero = np.squeeze(ero, axis=1)
    taubx = np.squeeze(taubx, axis=1)
    zb = np.squeeze(zb, axis=1)
    tauc = np.squeeze(tauc, axis=1)

    # Interior mid-domain cell. taubx is stored on faces, so the value at
    # index i belongs to the face shared by cells i and i+1.
    i = 50
    print("")
    print("=== L1b Verification (mass-erosion branch, tau_ce >= tau_mw): "
          "mid-domain cell i=%d ===" % i)
    print("taubx  (final): %.6e Pa" % taubx[-1, i])
    print("tau_c  (final): %.6e Pa" % tauc[-1, i])
    print("ero_coh(final): %.6e kg/m2/s" % ero[-1, i])
    print("zb (t=0):       %.6f m" % zb[0, i])
    print("zb (final):     %.6f m" % zb[-1, i])

    # Analytical solution: the mass-erosion branch of Eq. (6).
    # tau_ce = 0.30 Pa exceeds tau_mw = 0.15 Pa, so z* = ln(tau_mw/tau_ce)/beta is
    # negative. Inside the mass-erosion block the solver tests
    # (tau_ce_loc < tau_mw); that test is FALSE here, so the else branch runs:
    # E = M_mw (tau_b - tau_ce) / tau_mw from the first step.
    tau_b = float(taubx[-1, i])
    tstop = float(t_out[-1])

    # Mirror the expression the solver uses in morphevolution.F90. The branch
    # gate there is (tau_ce_loc < tau_mw); this deck has tau_ce = 0.30 Pa and
    # tau_mw = 0.15 Pa, so the local strength sits above the mobilization
    # threshold, z* = ln(tau_mw/tau_ce)/beta is negative, and the pure
    # mass-erosion term is active from the first step.
    if tau_b > TAU_CE:
        e_anal = M_MW * (tau_b - TAU_CE) / TAU_MW
        dzb_anal = -e_anal / RHOS * tstop
    else:
        e_anal = 0.0
        dzb_anal = 0.0

    print("")
    print("=== Analytical Solution (else branch: M_mw (tau_b - tau_ce)/tau_mw) ===")
    print("tau_b used:      %.6e Pa" % tau_b)
    print("E_analytical:    %.6e kg/m2/s" % e_anal)
    print("dzb_analytical:  %.6e m (over %.1f s)" % (dzb_anal, tstop))
    print("dzb_model:       %.6e m" % (zb[-1, i] - zb[0, i]))
    print("")
    if e_anal > 0:
        err_ero = abs(float(ero[-1, i]) - e_anal) / e_anal * 100
        print("Relative error in ero_coh vs analytical: %.2f %%" % err_ero)
        if err_ero < 1.0:
            print("PASS: ero_coh matches else-branch analytical solution within 1%%")
        else:
            print("FAIL: discrepancy too large")
    else:
        print("tau_b <= tau_ce: no erosion expected (E=0)")

    ds.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
