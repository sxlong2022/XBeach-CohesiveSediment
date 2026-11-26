#!/usr/bin/env python3
"""make_grid_convergence.py -- R2 grid-convergence ledger for the Level-4 benchmark.

Builds a three-level systematic refinement study for both Level-4 cases and
evaluates the observed order of accuracy, the Richardson-extrapolated limit and
the Grid Convergence Index (GCI) of the volume-integrated erosion metrics.

What is assessed
----------------
Two response quantities are tracked per case:

  S_max  [mm]  point-maximum scour depth at the caisson corner
  V_phys [m^3] eroded volume restricted to the physical region x >= 70 m

Only V_phys is used for the formal GCI statement. A point maximum located on a
geometric singularity (a sharp convex corner) has no well-defined continuum
limit in a 2DH shallow-water model and is therefore reported alongside V_phys as
a monotonically refining quantity rather than as a converged one.

Region decomposition
--------------------
The wave-generation/relaxation zone occupies x < 70 m and is excluded from the
physical metrics; its cell-centred bed change is a numerical boundary artefact.

Usage
-----
    python3 make_grid_convergence.py                     # analyse existing runs
    python3 make_grid_convergence.py --json out.json     # + JSON ledger
    python3 make_grid_convergence.py --csv  out.csv      # + flat CSV table
    python3 make_grid_convergence.py --prepare           # write the level inputs
    python3 make_grid_convergence.py --prepare --run     # write inputs and run them

The ``--prepare`` mode synthesises the missing grid levels from the baseline
Level-4 configurations in ``L4a_tide/`` and ``L4b_wave/``. Every ``params.txt``
keeps single-line ``%`` comments and 10-character numeric tokens, so the model
parser accepts the generated decks unchanged.

Inputs are located through the case registry below; each entry is a directory
holding an xboutput.nc produced by an identical physical configuration.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys

import netCDF4 as nc
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

X_WAVEMAKER = 70.0
EROSION_THRESHOLD = 1.0e-9

# ---------------------------------------------------------------------------
# Case registry. Each case is a list of (level-tag, directory) refinement
# levels ordered fine -> coarse for the GCI arithmetic.
# ---------------------------------------------------------------------------
STUDIES = {
    "L4a_tide_only": [
        ("dx025", "grid_convergence_L4a/dx025"),
        ("dx050", "grid_convergence_L4a/dx050"),
        ("dx100", "grid_convergence_L4a/dx100"),
    ],
    "L4b_wave_current": [
        ("dx050", "grid_convergence_L4b/dx050"),
        ("dx067", "grid_convergence_L4b/dx067"),
        ("dx100", "grid_convergence_L4b/dx100"),
    ],
}

# Levels excluded from the formal GCI because the finest grid is limited by
# nonhydrostatic wave-maker stability (see the Phase-1 verification ledger).
EXCLUDED = {"L4b_wave_current": {"dx050"}}

# ---------------------------------------------------------------------------
# --prepare registry. Baseline case directory -> (refinement tag, cell size).
# The domain is fixed at 200 x 40 m for every level (verified against the
# archived reference grids), so nx and ny follow from the target cell size.
# ---------------------------------------------------------------------------
SPATIAL_PLAN = [
    # (study key, baseline case, tag, dx, extra parameters)
    ("L4a_tide_only", "L4a_tide", "dx100", 1.0, {}),
    ("L4a_tide_only", "L4a_tide", "dx050", 0.5, {}),
    ("L4a_tide_only", "L4a_tide", "dx025", 0.25, {}),
    ("L4b_wave_current", "L4b_wave", "dx100", 1.0, {}),
    ("L4b_wave_current", "L4b_wave", "dx067", 200.0 / 300.0, {}),
    # The dx = 0.5 m non-hydrostatic deck needs the wave-maker taper. That level
    # is documented and excluded from the GCI series because the wave maker is
    # stability-limited at that resolution.
    ("L4b_wave_current", "L4b_wave", "dx050", 0.5, {"taper": ("2000.0", "Hrms")}),
]

# Temporal control: the tide-only baseline re-run with the Courant number halved.
# It sits outside the spatial series, so it carries its own tag and directory.
TEMPORAL_PLAN = [
    ("L4a_tide_only", "L4a_tide", "temporal_control", 1.0, 0.35, {}),
]

# Flat view used by the generator loop: (study, baseline, tag, dx, cfl, extra).
PREPARE_PLAN = [
    (study, base, tag, dx, None, extra) for study, base, tag, dx, extra in SPATIAL_PLAN
] + TEMPORAL_PLAN

DOMAIN_X = 200.0
DOMAIN_Y = 40.0
CAISSON_X = (90.0, 110.0)
CAISSON_Y = (15.0, 25.0)
BED_DEEP = 10.0
BED_CAISSON = -2.0
NE_CAISSON = 0.0
NE_WET = 10.0


# The temporal-control deck lives beside the spatial levels, not inside the GCI
# series, so it has its own directory name.
TEMPORAL_CONTROL_DIR = "L4a_tide_cfl035"


def _study_dir(study: str, tag: str) -> str:
    if tag == "temporal_control":
        return os.path.join(SCRIPT_DIR, TEMPORAL_CONTROL_DIR)
    for level_tag, rel in STUDIES[study]:
        if level_tag == tag:
            return os.path.join(SCRIPT_DIR, rel)
    raise KeyError(f"{study}/{tag} is not a registered level")


def _set_param(text: str, key: str, value: str, anchor: str | None = None) -> str:
    """Set one ``key = value`` line, preserving every other line.

    When ``key`` is absent and ``anchor`` names an existing parameter, the new
    line is inserted directly after that anchor so the deck keeps its logical
    grouping instead of growing a stray trailing block.
    """
    out = []
    replaced = False
    insert_at = None
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped.startswith("%") and "=" in stripped:
            lhs = stripped.split("=", 1)[0].strip()
            if lhs == key:
                # Keep the original key-field width so aligned decks stay aligned.
                prefix = line.split("=", 1)[0]
                out.append(f"{prefix}= {value}")
                replaced = True
                continue
            if anchor is not None and lhs == anchor:
                insert_at = len(out)
        out.append(line)
    if not replaced:
        if insert_at is not None:
            out.insert(insert_at + 1, f"{key} = {value}")
        else:
            out.append(f"{key} = {value}")
    return "\n".join(out) + "\n"


def _grid_decimals(dx: float) -> int:
    """Fewest decimals that print the cell spacing to 1e-6 relative accuracy.

    Dyadic spacings (1.0, 0.5, 0.25 m) are exact at three decimals and keep the
    compact ``%.3f`` layout. A non-dyadic spacing such as 200/300 m is only
    accurate to 5e-4 relative at three decimals, so the rule escalates to six
    decimals, which reproduces the archived reference decks byte for byte.
    """
    for nd in (3, 4, 5, 6, 7, 8):
        if abs(round(dx, nd) - dx) <= 1e-6 * abs(dx):
            return nd
    return 9



def _write_grid(path: str, arr: np.ndarray, decimals: int) -> None:
    fmt = f"%.{decimals}f"
    with open(path, "w") as fh:
        for row in arr:
            fh.write(" ".join(fmt % v for v in row) + "\n")


def prepare_inputs(verbose: bool = True) -> dict[str, str]:
    """Synthesise the grid-convergence input decks from the baselines.

    The caisson footprint, tidal forcing and constitutive parameters are copied
    from the baseline case; only the grid spacing, cell counts and Courant
    number are rescaled. Returns a map from case label to output directory.
    """
    written: dict[str, str] = {}

    for study, baseline, tag, dx, cfl, extra in PREPARE_PLAN:
        src_dir = os.path.join(SCRIPT_DIR, baseline)
        dst_dir = _study_dir(study, tag)
        os.makedirs(dst_dir, exist_ok=True)

        nx = int(round(DOMAIN_X / dx))
        ny = int(round(DOMAIN_Y / dx))
        xi = np.arange(nx + 1) * dx
        yi = np.arange(ny + 1) * dx
        xg, yg = np.meshgrid(xi, yi)

        obs = np.outer(
            (yi >= CAISSON_Y[0]) & (yi <= CAISSON_Y[1]),
            (xi >= CAISSON_X[0]) & (xi <= CAISSON_X[1]),
        )
        bed = np.where(obs, BED_CAISSON, BED_DEEP)
        ne = np.where(obs, NE_CAISSON, NE_WET)

        nd = _grid_decimals(dx)
        _write_grid(os.path.join(dst_dir, "x.grd"), xg, nd)
        _write_grid(os.path.join(dst_dir, "y.grd"), yg, nd)
        _write_grid(os.path.join(dst_dir, "bed.dep"), bed, 2)
        _write_grid(os.path.join(dst_dir, "ne.dep"), ne, 2)

        # Forcing and constitutive decks are level-independent: copy verbatim so
        # the sweep cannot drift from the calibrated baseline.
        for name in ("tide.txt",):
            with open(os.path.join(src_dir, name), "rb") as fh:
                payload = fh.read()
            with open(os.path.join(dst_dir, name), "wb") as fh:
                fh.write(payload)

        with open(os.path.join(src_dir, "params.txt")) as fh:
            params = fh.read()

        params = _set_param(params, "nx", str(nx))
        params = _set_param(params, "ny", str(ny))
        if cfl is not None:
            params = _set_param(params, "CFL", f"{cfl:g}")
        for key, (value, anchor) in extra.items():
            params = _set_param(params, key, value, anchor)
        first = params.splitlines()[0]
        if first.startswith("%"):
            if cfl is None:
                label = (
                    f"% {study}: baseline grid-convergence level {tag} "
                    f"(cell size {dx:g} m)"
                )
            else:
                label = (
                    f"% {study}: temporal-control case at 1 m cells, "
                    f"Courant {cfl:g}"
                )
            params = label + "\n" + "\n".join(params.splitlines()[1:]) + "\n"

        with open(os.path.join(dst_dir, "params.txt"), "w") as fh:
            fh.write(params)

        written[f"{study}/{tag}"] = dst_dir
        if verbose:
            print(f"PREPARED {study}/{tag}: nx={nx} ny={ny} dx={dx:g} m -> {dst_dir}")

    return written


def _run_case(case_dir: str, exe: str) -> None:
    print(f"RUN      {case_dir}")
    proc = subprocess.run([exe], cwd=case_dir)
    if proc.returncode != 0:
        raise SystemExit(f"ERROR: xbeach failed in {case_dir} (exit {proc.returncode})")


def _two_level(fine, coarse):
    """Mesh-sensitivity band from the two admissible finest levels."""
    out = {"fine_tag": fine["tag"], "coarse_tag": coarse["tag"],
           "h_fine": fine["h"], "h_coarse": coarse["h"]}
    for key in ("s_max_mm", "v_phys_m3"):
        v1, v2 = fine[key], coarse[key]
        out[key] = {
            "values": [v1, v2],
            "rel_diff_pct": abs(v2 - v1) / abs(v1) * 100.0 if v1 else float("nan"),
        }
    return out


SAFETY_FACTOR = 1.25          # standard GCI safety factor for 3-level studies


def _metrics(path):
    """Return the physical metrics of one Level-4 NetCDF output."""
    ds = nc.Dataset(path)
    try:
        x = np.asarray(ds.variables["globalx"][0, :], dtype=float)
        y = np.asarray(ds.variables["globaly"][:, 0], dtype=float)
        xc, yc = x[:-1], y[:-1]
        dx = float(round(x[1] - x[0], 9))
        dy = float(round(y[1] - y[0], 9))

        zb = np.asarray(ds.variables["zb"][:], dtype=float)
        ero = np.maximum(-(zb[-1] - zb[0]), 0.0)[: len(yc), : len(xc)]

        area = dx * dy
        mask_phys = ~(xc < X_WAVEMAKER)

        e_phys = ero[:, mask_phys]
        return {
            "h": dx,
            "dy": dy,
            # All point/integral metrics restricted to the physical region so the
            # wave-generation zone cannot enter the convergence series.
            "s_max_mm": float(e_phys.max() * 1000.0),
            "v_phys_m3": float(e_phys.sum() * area),
            "a_phys_m2": float(mask_phys.sum() * len(yc) * area),
            "n_active": int((e_phys > EROSION_THRESHOLD).sum()),
        }
    finally:
        ds.close()


def _gci(fine, mid, coarse, f=SAFETY_FACTOR):
    """Three-level GCI on a monotone sequence (fine, mid, coarse)."""
    r21 = mid["h"] / fine["h"]
    r32 = coarse["h"] / mid["h"]

    out = {"r21": r21, "r32": r32}

    for key in ("s_max_mm", "v_phys_m3"):
        v1, v2, v3 = fine[key], mid[key], coarse[key]
        eps21 = v2 - v1
        eps32 = v3 - v2

        if eps21 == 0.0 or eps32 == 0.0 or eps21 / eps32 <= 0.0:
            out[key] = {"converged": False,
                        "note": "non-monotone or zero difference; no observed order"}
            continue

        p = abs(np.log(abs(eps32 / eps21)) / np.log(r21))
        denom = r21 ** p - 1.0
        if denom == 0.0 or not (0.5 <= p <= 4.0):
            # Zero observed order, or an order outside the physically admissible
            # range: monotone but no trustworthy Richardson limit. With only
            # three grids, an observed order above 4 does not bound the error
            # meaningfully; a point maximum on the corner singularity (p_obs ~
            # 0.15) also lands here and is reported as non-convergent.
            out[key] = {"converged": False,
                        "note": ("zero observed order; Richardson extrapolation undefined"
                                 if denom == 0.0 else
                                 f"observed order p={p:.3f} outside [0.5, 4.0]; "
                                 "series monotone but no trustworthy asymptotic limit"),
                        "p_obs": float(p)}
            continue
        f_ext = v1 + (v1 - v2) / denom
        # Roache (1994/1998) GCI: error estimate uses eps = v2 - v1, i.e. the
        # fine-medium difference itself already carries the 1/(r^p - 1) factor.
        e_fine = abs(eps21 / v1) if v1 else np.nan      # |eps_21| / f_1
        e_med = abs(eps32 / v2) if v2 else np.nan       # |eps_32| / f_2

        gci_fine = f * e_fine / denom
        gci_medium = f * e_med / denom
        # Asymptotic-ratio check (Celik et al. 2008): GCI_23 /(r^p * GCI_12)
        # should approach 1 when all three levels share the asymptotic range.
        asym = gci_medium / (r21 ** p * gci_fine) if gci_fine else np.nan

        out[key] = {
            "converged": True,
            "values": [v1, v2, v3],
            "p_obs": float(p),
            "f_extrapolated": float(f_ext),
            "e_fine_rel": float(e_fine),
            "e_med_rel": float(e_med),
            "gci_fine": float(gci_fine),
            "gci_medium": float(gci_medium),
            "asymptotic_ratio": float(asym),
            "gci_fine_below_1pct": bool(gci_fine < 0.01),
        }
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--json", metavar="PATH")
    ap.add_argument("--csv", metavar="PATH")
    ap.add_argument("--prepare", action="store_true",
                    help="synthesise grid-convergence input decks from the baselines")
    ap.add_argument("--run", action="store_true",
                    help="execute xbeach in every prepared level directory")
    ap.add_argument("--xbeach", metavar="PATH",
                    default=os.path.join(SCRIPT_DIR, "..", "..", "src", "xbeach", "xbeach"),
                    help="xbeach executable used by --run")
    args = ap.parse_args()

    if args.prepare:
        prepared = prepare_inputs()
        if args.run:
            exe = os.path.abspath(args.xbeach)
            if not os.path.isfile(exe):
                raise SystemExit(f"ERROR: xbeach executable not found at {exe}")
            for case_dir in prepared.values():
                _run_case(case_dir, exe)

    results = {}
    rows = []

    for study, levels in STUDIES.items():
        excluded = EXCLUDED.get(study, set())
        entries = []
        for tag, rel in levels:
            if tag in excluded:
                print(f"EXCLUDED  {study}/{tag}  (nonhydrostatic stability limit)")
                continue
            path = os.path.join(SCRIPT_DIR, rel, "xboutput.nc")
            if not os.path.isfile(path):
                print(f"MISSING  {study}/{tag}  ({rel}/xboutput.nc)")
                entries = []
                break
            m = _metrics(path)
            m["tag"] = tag
            entries.append(m)

        if not entries:
            continue

        entries.sort(key=lambda e: e["h"])      # fine -> coarse
        if len(entries) >= 3:
            gci = _gci(entries[0], entries[1], entries[2])
        else:
            gci = {"_two_level": _two_level(entries[0], entries[1])} if len(entries) >= 2 else {}
        results[study] = {"levels": entries, "gci": gci}

        print(f"=== {study} ===")
        for e in entries:
            print(f"  {e['tag']:6s} h={e['h']:.4f} m  S_max={e['s_max_mm']:9.6f} mm  "
                  f"V_phys={e['v_phys_m3']:.6e} m^3  n_active={e['n_active']}")
        if "_two_level" in gci:
            tl = gci["_two_level"]
            print(f"  2-level {tl['fine_tag']} vs {tl['coarse_tag']} (dx={tl['h_fine']:.3f} vs {tl['h_coarse']:.3f} m):")
            for key in ("s_max_mm", "v_phys_m3"):
                print(f"    {key:10s} rel.diff = {tl[key]['rel_diff_pct']:.3f}%  (values {tl[key]['values'][0]:.6g} / {tl[key]['values'][1]:.6g})")
        else:
            for key in ("s_max_mm", "v_phys_m3"):
                g = gci.get(key, {})
                if not g.get("converged"):
                    print(f"  GCI[{key:10s}] not established: {g.get('note', 'insufficient levels')}")
                    continue
                print(f"  GCI[{key:10s}] p_obs={g['p_obs']:.3f}  "
                      f"f_ext={g['f_extrapolated']:.6e}  "
                      f"GCI_fine={g['gci_fine'] * 100:.3f}%  "
                      f"GCI_medium={g['gci_medium'] * 100:.3f}%  "
                      f"asym={g['asymptotic_ratio']:.3f}")
        print()

        for e in entries:
            rows.append({
                "study": study,
                "level": e["tag"],
                "h_m": f"{e['h']:.6f}",
                "s_max_mm": f"{e['s_max_mm']:.9f}",
                "v_phys_m3": f"{e['v_phys_m3']:.9e}",
                "n_active": e["n_active"],
            })

    if args.json:
        with open(args.json, "w") as fh:
            json.dump(results, fh, indent=2)
        print(f"Wrote {args.json}")

    if args.csv and rows:
        with open(args.csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"Wrote {args.csv}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
