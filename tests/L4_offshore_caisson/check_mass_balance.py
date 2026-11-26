#!/usr/bin/env python3
"""check_mass_balance.py -- R2 sediment mass-conservation audit.

Verifies that the cohesive solver conserves sediment mass across all
verification levels. Two independent residuals are reported:

  Bed-Exner residual   (dM_bed/morfac) - (Depo_gross - Ero_gross)
        Isolates the bed-update step. A small value demonstrates that the
        morphological update implements the Exner equation exactly for the
        fluxes the solver computed.

  Total closure        (dM_bed/morfac) + M_suspended(end) + M_boundary_out
        Isolates suspended-transport bookkeeping. A small value demonstrates
        that no suspended mass is created or destroyed by the transport,
        deposition, or truncation operations.

Time base
---------
`globaltime` in the NetCDF output is morphological time:
`ncoutput.F90` writes `par%t * max(morfac, 1)`. The morphological acceleration
factor inflates only the bed update, so the erosion and deposition fluxes are
rates per unit simulation time, and they must be integrated over
`par%t = globaltime / morfac`. Dividing the net bed-mass change by the same
`morfac` therefore puts every term on the simulation-time base, and the budget
closes. Integrating against the raw morphological clock instead rescales the
flux terms by an extra factor of `morfac` (a 200x error at `morfac = 200`).

The total-closure residual is dominated by the suspended storage term whenever
`morfac` is large, because the water-column stock at `t_end` is of the same
order as the net bed change; the bed-Exner residual is the sharper independent
check of the morphological update.

Array layout
------------
NetCDF fields carry (ny+1) x (nx+1) staggered samples. The Fortran bed_update
sweep covers the interior i = 2..nx, j = 2..ny, which is the numpy slice
[1:ny, 1:nx]. Cells on the outer ring receive erosion and deposition rates from
transus but never advance their bed level, so mixing them into a bed-versus-flux
comparison compares two different accounting domains. Every residual is
therefore evaluated on the advanced interior only.

Inputs
------
Each case reads ``xboutput.nc`` from its own run directory. All four are
relative to this script:

    ../L2_1D_flume/runs/L2/xboutput.nc
    ../L3_obstacle_scour/runs/L3/xboutput.nc
    L4a_tide/xboutput.nc
    L4b_wave/xboutput.nc

Usage
-----
    python3 check_mass_balance.py                # print ledger
    python3 check_mass_balance.py --json PATH    # + JSON ledger
    python3 check_mass_balance.py --dir CASE=PATH ...  # override case roots
"""

from __future__ import annotations

import argparse
import json
import os

import netCDF4 as nc
import numpy as np

# np.trapezoid was introduced in NumPy 2.0; NumPy 1.x exposes np.trapz only.
# A plain getattr default would evaluate np.trapz eagerly and fail on NumPy 2.x,
# so resolve the name defensively.
_trapz = getattr(np, "trapezoid", None) or getattr(np, "trapz")

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

CASES = [
    {
        "tag": "L2",
        "title": "One-dimensional uniform-flow flume (morfac = 1)",
        "path": os.path.join(SCRIPT_DIR, "..", "L2_1D_flume", "runs", "L2"),
        "rhos": 1300.0,
        "por": 0.4,
        "morfac": 1.0,
        "dims": 1,
    },
    {
        "tag": "L3",
        "title": "Two-dimensional obstacle benchmark (morfac = 1)",
        "path": os.path.join(SCRIPT_DIR, "..", "L3_obstacle_scour", "runs", "L3"),
        "rhos": 2650.0,
        "por": 0.4,
        "morfac": 1.0,
        "dims": 2,
    },
    {
        "tag": "L4a",
        "title": "Tide-only caisson (morfac = 200)",
        "path": os.path.join(SCRIPT_DIR, "L4a_tide"),
        "rhos": 2650.0,
        "por": 0.4,
        "morfac": 200.0,
        "dims": 2,
    },
    {
        "tag": "L4b",
        "title": "Wave-current caisson (morfac = 200)",
        "path": os.path.join(SCRIPT_DIR, "L4b_wave"),
        "rhos": 2650.0,
        "por": 0.4,
        "morfac": 200.0,
        "dims": 2,
    },
]


def _stack(ds, name, nt):
    """Return an (nt, ny+1, nx+1) view of a possibly sediment-class field.

    Raises KeyError when the deck did not export the mnemonic, which lets the
    caller report an incomplete ledger instead of aborting the whole audit.
    """
    if name not in ds.variables:
        raise KeyError(name)
    a = np.asarray(ds[name][:])
    if a.ndim == 4:  # (t, sedclass, ny+1, nx+1)
        a = a[:, 0]
    return a.reshape(nt, a.shape[-2], a.shape[-1])


def audit(case):
    path = os.path.join(case["path"], "xboutput.nc")
    if not os.path.isfile(path):
        return None

    ds = nc.Dataset(path)
    try:
        dims = case["dims"]
        nt = len(ds.dimensions["globaltime"])

        gx = np.asarray(ds["globalx"][:])
        gy = np.asarray(ds["globaly"][:])
        x = np.squeeze(gx[0, :]) if gx.ndim == 2 else gx
        y = np.squeeze(gy[:, 0]) if gy.ndim == 2 else gy
        dx = float(round(x[1] - x[0], 9))
        nx = len(x) - 1  # interior cells in x
        if dims == 2:
            dy = float(round(y[1] - y[0], 9))
            ny = len(y) - 1  # interior cells in y
        else:
            dy = 1.0
            ny = 1

        def interior(name):
            """Field on the morphological interior: x from 2nd cell, y likewise in 2D."""
            a = _stack(ds, name, nt)
            jlo = 1 if dims == 2 else 0
            return a[:, jlo:ny, 1:nx]

        try:
            zb = interior("zb")
            zs = interior("zs")
            ccg = interior("ccg")
            # Susg is read here so a deck that omits it fails loudly; the y-face
            # budget below re-reads the full Svsg field for its own slicing.
            interior("Susg")
            ero = interior("ero_coh")
            depo = interior("depo_coh")
        except KeyError as missing:
            print(
                f"=== {case['tag']}: INCOMPLETE ({path}) ===\n"
                f"  missing output field: {missing.args[0]}\n"
                f"  add it to nglobalvar in params.txt and rerun\n"
            )
            return None
        t = np.asarray(ds["globaltime"][:], dtype=float)

        rhos = case["rhos"]
        por = case["por"]
        morfac = case["morfac"]
        rho_bulk = rhos * (1.0 - por)

        area = dx * dy
        d_m_bed = float((zb[-1] - zb[0]).sum() * area * rho_bulk)
        hh = np.maximum(zs - zb, 0.0)
        m_susp = float((ccg[-1] * hh[-1]).sum() * area * rhos)

        t_phys = t / morfac

        # Staggered-face geometry (verified empirically on L2, residual ranking of 4
        # candidate conventions): XBeach stores Susg(i) on the RIGHT face of cell i
        # (the bed update uses Sus(i)-Sus(i-1) as the divergence of cell i). The
        # morphological interior spans Fortran i = 2..nx, i.e. numpy columns 1..nx-1,
        # so its bounding faces are Fortran face 1 (numpy index 0) and Fortran face nx
        # (numpy index nx-1). Telescoping the interior divergence therefore equals
        # Susg[nx-1] - Susg[0]; the outer domain faces (numpy 1 and nx) bound a
        # different (outer-ring-inclusive) reservoir and close the budget worse
        # (|residual| 0.00185 kg vs 0.00155 kg on L2). Same convention for y.
        full_sus = _stack(ds, "Susg", nt)  # presence checked above
        jrows = slice(1, ny) if dims == 2 else slice(0, 1)
        out_x = (full_sus[:, jrows, nx - 1] - full_sus[:, jrows, 0]).sum(axis=1) * dy
        if dims == 2:
            full_svs = _stack(ds, "Svsg", nt)
            out_y = (full_svs[:, ny - 1, 1:nx] - full_svs[:, 0, 1:nx]).sum(axis=1) * dx
        else:
            out_y = 0.0
        m_bnd = float(_trapz((out_x + out_y) * rhos, t_phys))

        ero_int = float(_trapz(ero.sum(axis=(1, 2)) * area, t_phys))
        depo_int = float(_trapz(depo.sum(axis=(1, 2)) * area, t_phys))

        res_bed = d_m_bed / morfac - (depo_int - ero_int)
        res_tot = d_m_bed / morfac + m_susp + m_bnd

        def pct(v, ref):
            return abs(v) / ref * 100.0 if ref > 0 else float("nan")

        return {
            "tag": case["tag"],
            "title": case["title"],
            "n_times": nt,
            "morfac": morfac,
            "nx": nx,
            "ny": ny,
            "ero_gross_kg": ero_int,
            "depo_gross_kg": depo_int,
            "d_m_bed_over_morfac_kg": d_m_bed / morfac,
            "m_susp_end_kg": m_susp,
            "m_boundary_out_kg": m_bnd,
            "bed_exner_residual_kg": res_bed,
            "bed_exner_residual_pct": pct(res_bed, ero_int),
            "total_residual_kg": res_tot,
            "total_residual_pct": pct(res_tot, ero_int),
            "boundary_export_pct": (m_bnd / ero_int * 100.0) if ero_int > 0 else float("nan"),
        }
    finally:
        ds.close()


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--json", metavar="PATH")
    ap.add_argument(
        "--dir",
        metavar="CASE=PATH",
        action="append",
        default=[],
        help="override the run directory of one case (repeatable)",
    )
    args = ap.parse_args()

    overrides = {}
    for item in args.dir:
        if "=" not in item:
            raise SystemExit(f"ERROR: --dir expects CASE=PATH, got {item!r}")
        tag, path = item.split("=", 1)
        overrides[tag.strip()] = path.strip()

    ledger = {}
    for case in CASES:
        if case["tag"] in overrides:
            case = {**case, "path": overrides[case["tag"]]}
        r = audit(case)
        if r is None:
            print(f"=== {case['tag']}: MISSING ({case['path']}) ===\n")
            continue
        ledger[case["tag"]] = r
        print(f"=== {r['tag']}: {r['title']} ===")
        print(f"  grid {r['nx']} x {r['ny']} cells, {r['n_times']} time levels, "
              f"morfac = {r['morfac']:.0f}")
        print(f"  Ero_gross          {r['ero_gross_kg']:14.6f} kg")
        print(f"  Depo_gross         {r['depo_gross_kg']:14.6f} kg")
        print(f"  dM_bed/morfac      {r['d_m_bed_over_morfac_kg']:14.6f} kg")
        print(f"  M_susp(t_end)      {r['m_susp_end_kg']:14.6f} kg")
        print(f"  M_boundary_out     {r['m_boundary_out_kg']:14.6f} kg "
              f"({r['boundary_export_pct']:.2f}% of gross erosion)")
        print(f"  Bed-Exner residual {r['bed_exner_residual_kg']:14.6f} kg "
              f"({r['bed_exner_residual_pct']:.4f}%)")
        print(f"  Total closure      {r['total_residual_kg']:14.6f} kg "
              f"({r['total_residual_pct']:.4f}%)")
        print()

    if args.json:
        with open(args.json, "w") as fh:
            json.dump(ledger, fh, indent=2)
        print(f"Wrote {args.json}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
