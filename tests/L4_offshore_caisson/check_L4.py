#!/usr/bin/env python3
"""
check_L4.py -- R2 Level-4 diagnostic ledger (cohesive scour benchmark)
=====================================================================
Extracts, for each Level-4 case, the quantities required by the R2 rebuttal:

  * S_max      point-maximum scour depth [mm] and its location
  * V_tot      domain-integrated eroded volume [m^3]
  * V_near     eroded volume in the structure envelope [m^3]
  * V_far      eroded volume outside the wave-generation relaxation zone [m^3]
  * tau_b,max  peak bed shear stress [Pa] and its location
  * n_act      number of cells exceeding a 1e-9 m erosion threshold

Region decomposition
--------------------
The numerical wave-maker occupies x < X_WAVEMAKER (=70 m).  Cell-centred
bed-level changes there are contaminated by the absorbing-generating
boundary treatment and are excluded from the physical convergence metrics.
The structure envelope is X_NEAR x Y_NEAR.

Usage
-----
    python3 check_L4.py                 # print ledger for all cases
    python3 check_L4.py --json out.json # additionally write a JSON ledger
"""

import argparse
import json
import os

import netCDF4 as nc
import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))

X_WAVEMAKER = 70.0                 # [m] downstream edge of the relaxation zone
X_NEAR = (70.0, 130.0)             # [m] structure envelope in x
Y_NEAR = (5.0, 35.0)               # [m] structure envelope in y
X_CAISSON = (90.0, 110.0)          # [m] dry caisson footprint in x
Y_CAISSON = (15.0, 25.0)           # [m] dry caisson footprint in y
EROSION_THRESHOLD = 1.0e-9         # [m] active-erosion detection threshold

# case tag -> path relative to this script
CASES = [
    ("L4a_tide",         "L4a_tide/xboutput.nc"),
    ("L4b_wave",         "L4b_wave/xboutput.nc"),
    ("L4_noncohesive",   "L4_noncohesive/xboutput.nc"),
]


def _cell_axes(ds):
    """Return cell-centred x, y and the cell spacings (drop duplicated faces)."""
    x = np.asarray(ds.variables["globalx"][0, :], dtype=float)
    y = np.asarray(ds.variables["globaly"][:, 0], dtype=float)
    dx = float(round(x[1] - x[0], 9))
    dy = float(round(y[1] - y[0], 9))
    return x[:-1], y[:-1], dx, dy


def analyse(path):
    """Compute the diagnostic ledger for one NetCDF output."""
    ds = nc.Dataset(path)
    try:
        xc, yc, dx, dy = _cell_axes(ds)

        zb = np.asarray(ds.variables["zb"][:], dtype=float)
        dz = zb[-1] - zb[0]
        ero = np.maximum(-dz, 0.0)[: len(yc), : len(xc)]      # [m]

        taubx = np.asarray(ds.variables["taubx"][:], dtype=float)
        if "tauby" in ds.variables:
            tauby = np.asarray(ds.variables["tauby"][:], dtype=float)
            taub = np.hypot(taubx, tauby)
        else:
            taub = np.abs(taubx)
        taub = taub[:, : len(yc), : len(xc)]

        cell_area = dx * dy

        j, i = np.unravel_index(np.argmax(ero), ero.shape)
        it, jt, kt = np.unravel_index(np.argmax(taub), taub.shape)

        mask_wave = xc < X_WAVEMAKER
        mask_near = (
            (xc >= X_NEAR[0]) & (xc <= X_NEAR[1])
        )[None, :] & ((yc >= Y_NEAR[0]) & (yc <= Y_NEAR[1]))[:, None]

        v_tot = float(ero.sum() * cell_area)
        v_wave = float(ero[:, mask_wave].sum() * cell_area)
        v_phys = v_tot - v_wave
        v_near = float((ero * mask_near).sum() * cell_area)

        # --- Scour footprint (R2.8): footprint area, pit-mean depth, perimeter mean ---
        active = ero > EROSION_THRESHOLD
        a_pit = float((active & ~mask_wave[None, :]).sum() * cell_area)
        s_bar_mm = (v_phys / a_pit * 1000.0) if a_pit > 0 else 0.0
        # Perimeter ring: one cell immediately outside the dry caisson footprint
        tol_x, tol_y = 0.5 * dx, 0.5 * dy
        xs_in = (xc >= X_CAISSON[0] - tol_x) & (xc <= X_CAISSON[1] + tol_x)
        ys_in = (yc >= Y_CAISSON[0] - tol_y) & (yc <= Y_CAISSON[1] + tol_y)
        row_s = (np.abs(yc - (Y_CAISSON[0] - dy)) <= tol_y)[:, None] & xs_in[None, :]
        row_n = (np.abs(yc - (Y_CAISSON[1] + dy)) <= tol_y)[:, None] & xs_in[None, :]
        col_w = (np.abs(xc - (X_CAISSON[0] - dx)) <= tol_x)[None, :] & ys_in[:, None]
        col_e = (np.abs(xc - (X_CAISSON[1] + dx)) <= tol_x)[None, :] & ys_in[:, None]
        perim = row_s | row_n | col_w | col_e
        n_perim = int(perim.sum())
        perim_mean_mm = float(ero[perim].mean() * 1000.0) if n_perim else 0.0
        perim_max_mm = float(ero[perim].max() * 1000.0) if n_perim else 0.0

        return {
            "path": os.path.relpath(path, BASE_DIR),
            "nx": int(len(xc)),
            "ny": int(len(yc)),
            "dx": dx,
            "dy": dy,
            "s_max_mm": float(ero.max() * 1000.0),
            "s_max_xy": [float(xc[i]), float(yc[j])],
            "tau_max_pa": float(taub.max()),
            "tau_max_xy": [float(xc[kt]), float(yc[jt])],
            "v_tot_m3": v_tot,
            "v_wavemaker_m3": v_wave,
            "v_physical_m3": v_phys,
            "v_near_m3": v_near,
            "v_far_m3": v_phys - v_near,
            "n_active": int((active & ~mask_wave[None, :]).sum()),
            "a_pit_m2": a_pit,
            "s_bar_mm": s_bar_mm,
            "perimeter_n": n_perim,
            "perimeter_mean_mm": perim_mean_mm,
            "perimeter_max_mm": perim_max_mm,
        }
    finally:
        ds.close()


def print_ledger(tag, r):
    print(f"=== {tag} ===")
    print(f"  grid           nx={r['nx']} ny={r['ny']}  dx={r['dx']:.4f} m  dy={r['dy']:.4f} m")
    print(f"  S_max          {r['s_max_mm']:.6f} mm  at (x, y) = "
          f"({r['s_max_xy'][0]:.2f}, {r['s_max_xy'][1]:.2f}) m")
    print(f"  tau_b,max      {r['tau_max_pa']:.4f} Pa  at (x, y) = "
          f"({r['tau_max_xy'][0]:.2f}, {r['tau_max_xy'][1]:.2f}) m")
    print(f"  V_tot          {r['v_tot_m3']:.6e} m^3")
    print(f"  V_wavemaker    {r['v_wavemaker_m3']:.6e} m^3  (x < {X_WAVEMAKER:.0f} m)")
    print(f"  V_physical     {r['v_physical_m3']:.6e} m^3")
    print(f"  V_near         {r['v_near_m3']:.6e} m^3  (structure envelope)")
    print(f"  V_far          {r['v_far_m3']:.6e} m^3")
    print(f"  n_active       {r['n_active']}")
    print(f"  A_pit          {r['a_pit_m2']:.4f} m^2  (scour footprint, R2.8)")
    print(f"  S_bar          {r['s_bar_mm']:.6f} mm  (= V_pit / A_pit)")
    print(f"  perimeter      n={r['perimeter_n']}  mean={r['perimeter_mean_mm']:.6f} mm  "
          f"max={r['perimeter_max_mm']:.6f} mm")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--json", metavar="PATH",
                    help="write the ledger to a JSON file")
    ap.add_argument("--dir", metavar="CASE=NCDIR", action="append", default=[],
                    help="override the run directory of one case (repeatable)")
    args = ap.parse_args()

    overrides = {}
    for item in args.dir:
        if "=" not in item:
            raise SystemExit(f"ERROR: --dir expects CASE=NCDIR, got {item!r}")
        tag, directory = item.split("=", 1)
        overrides[tag.strip()] = directory.strip()

    ledger = {}
    for tag, rel in CASES:
        if tag in overrides:
            path = os.path.join(overrides[tag], "xboutput.nc")
        else:
            path = os.path.join(BASE_DIR, rel)
        if not os.path.isfile(path):
            print(f"=== {tag} ===\n  MISSING: {rel}\n")
            continue
        ledger[tag] = analyse(path)
        print_ledger(tag, ledger[tag])
        print()

    if args.json:
        with open(args.json, "w") as fh:
            json.dump(ledger, fh, indent=2)
        print(f"Wrote {args.json}")


if __name__ == "__main__":
    main()
