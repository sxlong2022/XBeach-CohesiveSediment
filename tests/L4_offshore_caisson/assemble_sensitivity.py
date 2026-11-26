#!/usr/bin/env python3
"""assemble_sensitivity.py -- R2 shear-stress sensitivity ledger (Level 4).

Collects the cohesive-erosion response to systematic threshold/roughness
perturbations, applied through two independent routes:

  Route A (tau-scaling)  the three stress thresholds are divided by k:
                         tau_ce/k, tau_cd/k, and tau_mw/k (params.txt carries
                         the divided values). Equivalently the applied excess
                         shear tau_b - tau_c scales by (k-1)/k at fixed
                         hydrodynamics; the bed roughness is unchanged.
                         tau_mw is the regime gate that selects the
                         mass-erosion branch, so scaling it also widens the
                         range of shear over which that branch is active.
                         Route A therefore perturbs the constitutive response
                         as a whole, which is the quantity the sweep is meant
                         to probe.
  Route B (cf-scaling)   the friction coefficient is multiplied by k, so the
                         computed bed shear stress rises while the strength
                         thresholds stay at their calibrated values.

Route A isolates the constitutive threshold response; Route B embeds the full
roughness-shear feedback. Agreement between the two routes shows that the
predicted erosion follows the applied shear forcing and is not an artefact of
either parameterisation. For each run the threshold-exceedance area
A(tau_b > tau_ce_eff) -- fraction of physical-region cells whose bed shear
exceeds the operative local critical threshold -- is reported alongside
S_max and the eroded volume (R2.4 roadmap item).

Inputs
------
``--prepare`` writes every sweep deck locally from three baselines:

  flume  L2 one-dimensional uniform-flow flume (deck from ../L2_1D_flume)
  L4a    tide-only caisson       (L4a_tide)
  L4b    wave-current caisson    (L4b_wave)

Each deck keeps single-line ``%`` comments, <= 10-character numeric tokens and
the exact constitutive parameters of its baseline. ``--run`` executes the decks
and writes the NetCDF outputs the ledger consumes. Route A and Route B share the
k = 1.00 solution because both reduce to the calibrated deck there.

Outputs
-------
    sensitivity_r2.csv   flat table, one row per (benchmark, route, k)
    sensitivity_r2.json  nested ledger with ratios against the k = 1.00 baseline

Usage
-----
    python3 assemble_sensitivity.py                       # analyse existing runs
    python3 assemble_sensitivity.py --prepare             # write the sweep decks
    python3 assemble_sensitivity.py --prepare --run       # write and run them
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

# np.trapezoid was introduced in NumPy 2.0; NumPy 1.x exposes np.trapz only.
# A plain getattr default would evaluate np.trapz eagerly and fail on NumPy 2.x,
# so resolve the name defensively.
_trapz = getattr(np, "trapezoid", None) or getattr(np, "trapz")

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

K_LEVELS = [("k100", 1.00), ("k115", 1.15), ("k120", 1.20), ("k125", 1.25)]

SENS_DIR = os.path.join(SCRIPT_DIR, "sensitivity_runs")

L2_MAKE = os.path.join(SCRIPT_DIR, "..", "L2_1D_flume", "make_L2.py")
L2_RUNS = os.path.join(SCRIPT_DIR, "..", "L2_1D_flume", "runs")

L4_BASELINES = {
    "L4a": os.path.join(SCRIPT_DIR, "L4a_tide"),
    "L4b": os.path.join(SCRIPT_DIR, "L4b_wave"),
}

# Physical-region cut for the 2D caisson cases, matching the grid-convergence
# and check_L4 ledgers: the x < 70 m wave-generation zone is a numerical
# boundary artefact and must not enter the ratios.
X_WAVEMAKER = 70.0

# Courant number used by the sensitivity decks. The Level-4 baselines run at
# CFL = 0.35 so the non-hydrostatic case stays stable; the flume keeps its own.
CFL_RUN = {"flume": None, "L4a": "0.35", "L4b": "0.35"}


# ---------------------------------------------------------------------------
# Deck preparation
# ---------------------------------------------------------------------------
def _set_param(text: str, key: str, value: str, anchor: str | None = None) -> str:
    """Set one ``key = value`` line, preserving every other line."""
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


def _get_param(text: str, key: str) -> float | None:
    for line in text.splitlines():
        stripped = line.strip()
        if stripped.startswith("%") or "=" not in stripped:
            continue
        lhs, rhs = stripped.split("=", 1)
        if lhs.strip() == key:
            return float(rhs.strip())
    return None


def _ensure_flume_baseline(verbose: bool = True) -> str | None:
    """Return the L2 flume case directory, generating its deck when absent."""
    case_dir = os.path.join(L2_RUNS, "L2")
    if os.path.isfile(os.path.join(case_dir, "params.txt")):
        return case_dir
    if not os.path.isfile(L2_MAKE):
        return None
    if verbose:
        print(f"PREPARING L2 flume deck via {os.path.basename(L2_MAKE)}")
    proc = subprocess.run(
        [
            sys.executable,
            os.path.abspath(L2_MAKE),
            "--workdir",
            os.path.abspath(L2_RUNS),
        ],
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        print(f"  WARNING: make_L2.py failed ({proc.returncode}): {proc.stderr[-300:]}")
        return None
    return case_dir if os.path.isfile(os.path.join(case_dir, "params.txt")) else None


def _baseline_dir(benchmark: str) -> str | None:
    if benchmark == "flume":
        return _ensure_flume_baseline()
    return L4_BASELINES.get(benchmark)


def _prepare_one(benchmark: str, route: str, tag: str, k: float) -> str | None:
    """Write one sweep deck; return its directory, or None when unavailable."""
    src_dir = _baseline_dir(benchmark)
    if src_dir is None:
        return None
    params_path = os.path.join(src_dir, "params.txt")
    if not os.path.isfile(params_path):
        return None

    dst_dir = os.path.join(SENS_DIR, f"{benchmark}_{route}_{tag}")
    os.makedirs(dst_dir, exist_ok=True)

    # Grid and forcing decks are route-independent: copy the baseline inputs.
    for name in ("x.grd", "y.grd", "bed.dep", "ne.dep", "tide.txt"):
        src = os.path.join(src_dir, name)
        if os.path.isfile(src):
            with open(src, "rb") as fh:
                payload = fh.read()
            with open(os.path.join(dst_dir, name), "wb") as fh:
                fh.write(payload)

    with open(params_path) as fh:
        params = fh.read()

    if route == "tau":
        for key in ("tau_ce", "tau_cd"):
            value = _get_param(params, key)
            if value is not None and value > 0.0:
                params = _set_param(params, key, f"{value / k:.6f}")
        # tau_mw = 0 marks the deactivated mass-erosion branch: dividing it keeps
        # the branch off and avoids an all-zero threshold.
        value = _get_param(params, "tau_mw")
        if value is not None and value > 0.0:
            params = _set_param(params, "tau_mw", f"{value / k:.6f}")
    elif route == "cf":
        value = _get_param(params, "bedfriccoef")
        if value is not None:
            params = _set_param(params, "bedfriccoef", f"{value * k:.6f}")
    else:
        raise ValueError(f"unknown route {route!r}")

    cfl = CFL_RUN.get(benchmark)
    if cfl is not None:
        params = _set_param(params, "CFL", cfl)

    first = params.splitlines()[0]
    if first.startswith("%"):
        label = f"% sensitivity sweep: {benchmark} route {route} scaling factor {k:.2f}"
        params = label + "\n" + "\n".join(params.splitlines()[1:]) + "\n"

    with open(os.path.join(dst_dir, "params.txt"), "w") as fh:
        fh.write(params)

    return dst_dir


def prepare_inputs(verbose: bool = True) -> dict[str, str]:
    """Write every sweep deck and return a map from case label to directory."""
    written: dict[str, str] = {}
    if _baseline_dir("flume") is None and verbose:
        print("SKIP     flume: baseline deck unavailable")

    for benchmark in ("flume", "L4a", "L4b"):
        for route in ("tau", "cf"):
            for tag, k in K_LEVELS:
                dst = _prepare_one(benchmark, route, tag, k)
                if dst is None:
                    if verbose:
                        print(f"SKIP     {benchmark}/{route}/{tag}: baseline missing")
                    continue
                written[f"{benchmark}_{route}_{tag}"] = dst
                if verbose:
                    print(f"PREPARED {benchmark}/{route}/{tag} -> {dst}")
    return written


def _run_prepared(dirs: dict[str, str], exe: str) -> None:
    for label, case_dir in dirs.items():
        # Route B at k = 1.00 is physically identical to Route A at k = 1.00;
        # run it once and duplicate the output rather than solving twice.
        if label.endswith("_cf_k100"):
            twin = os.path.join(SENS_DIR, label.replace("_cf_k100", "_tau_k100"))
            if os.path.isfile(os.path.join(twin, "xboutput.nc")):
                continue
        print(f"RUN      {label}")
        proc = subprocess.run([exe], cwd=case_dir)
        if proc.returncode != 0:
            raise SystemExit(
                f"ERROR: xbeach failed in {case_dir} (exit {proc.returncode})"
            )

        if label.endswith("_tau_k100"):
            # Route B at k = 1.00 is the same physical case, so the twin must
            # receive the shared solution. A resident xboutput.nc is therefore
            # mandatory: silently skipping it would leave the cf route without a
            # k = 1.00 output while the ledger reports one.
            twin = os.path.join(SENS_DIR, label.replace("_tau_k100", "_cf_k100"))
            os.makedirs(twin, exist_ok=True)
            required = (
                "x.grd",
                "y.grd",
                "bed.dep",
                "ne.dep",
                "tide.txt",
                "params.txt",
                "xboutput.nc",
            )
            for name in required:
                src = os.path.join(case_dir, name)
                if not os.path.isfile(src):
                    raise SystemExit(
                        f"ERROR: {label} finished but {name} is missing in {case_dir}"
                    )
                with open(src, "rb") as fh:
                    payload = fh.read()
                with open(os.path.join(twin, name), "wb") as fh:
                    fh.write(payload)


# ---------------------------------------------------------------------------
# Ledger assembly
# ---------------------------------------------------------------------------
def _load_1d(path):
    """Metrics for a ny = 1 flume output."""
    ds = nc.Dataset(path)
    try:
        nt = len(ds.dimensions["globaltime"])
        x = np.squeeze(np.asarray(ds["globalx"][:]))
        dx = float(round(x[1] - x[0], 9))

        zb = np.asarray(ds["zb"][:]).reshape(nt, -1)
        ero = np.maximum(-(zb[-1] - zb[0]), 0.0)

        ero_t = np.asarray(ds["ero_coh"][:]).reshape(nt, -1)
        taub_t = np.asarray(ds["taubx"][:]).reshape(nt, -1)
        t = np.asarray(ds["globaltime"][:], dtype=float)

        mask = x > 0.5
        # Exceedance area: fraction of physical cells whose shear exceeds the
        # EVOLVING local threshold field tau_c_bed (Sanford-Maa hardening:
        # tau_c_bed rises with scour depth), averaged over saved outputs.
        # taubx sits on cell faces; with a uniform bedfriccoef the leading
        # face of each cell is used as the cell-representative stress.
        tauc_t = np.asarray(ds["tau_c_bed"][:]).reshape(nt, -1)
        a_exceed = float(np.mean(taub_t[:, mask] > tauc_t[:, mask]) * 100.0)
        return {
            "s_max_mm": float(ero[mask].max() * 1000.0),
            "v_m2": float(ero[mask].sum() * dx),
            "ero_int_m2": float(_trapz(ero_t[:, mask].sum(axis=1) * dx, t)),
            "a_exceed_pct": a_exceed,
        }
    finally:
        ds.close()


def _load_2d(path):
    """Metrics for a two-dimensional Level-4 output."""
    ds = nc.Dataset(path)
    try:
        nt = len(ds.dimensions["globaltime"])
        gx = np.asarray(ds["globalx"][:])
        gy = np.asarray(ds["globaly"][:])
        x = np.squeeze(gx[0, :]) if gx.ndim == 2 else gx
        y = np.squeeze(gy[:, 0]) if gy.ndim == 2 else gy
        xc, yc = x[:-1], y[:-1]
        dx = float(round(x[1] - x[0], 9))
        dy = float(round(y[1] - y[0], 9))
        nx, ny = len(xc), len(yc)

        def field(name):
            """(nt, ny+1, nx+1) staggered field sliced to interior cells."""
            a = np.asarray(ds[name][:])
            if a.ndim == 4:
                a = a[:, 0]
            return a.reshape(nt, a.shape[-2], a.shape[-1])[:, :ny, :nx]

        ero = np.maximum(-(field("zb")[-1] - field("zb")[0]), 0.0)
        taub = np.hypot(field("taubx"), field("tauby"))

        # Restrict to the physical region (x >= 70 m), consistent with the
        # grid-convergence and check_L4 ledgers: the x < 70 m wave-generation
        # zone is a numerical boundary artifact and must not enter the ratios.
        mask_phys = ~(xc < X_WAVEMAKER)
        ero_phys = ero[:, mask_phys]
        taub_phys = taub[:, :, mask_phys]

        # Exceedance area: fraction of physical cells whose shear exceeds the
        # EVOLVING local threshold field tau_c_bed (Sanford-Maa hardening).
        tauc_phys = field("tau_c_bed")[:, :, mask_phys]
        a_exceed = float(np.mean(taub_phys > tauc_phys) * 100.0)

        return {
            "s_max_mm": float(ero_phys.max() * 1000.0),
            "v_m3": float(ero_phys.sum() * dx * dy),
            "tau_max_pa": float(taub_phys.max()),
            "a_exceed_pct": a_exceed,
        }
    finally:
        ds.close()


def _baseline_path(case: str) -> str:
    """The k = 1.00 solution shared by both routes."""
    return os.path.join(SENS_DIR, f"{case}_tau_k100", "xboutput.nc")


def _candidate(route: str, case: str, tag: str) -> str:
    return os.path.join(SENS_DIR, f"{case}_{route}_{tag}", "xboutput.nc")


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument(
        "--prepare",
        action="store_true",
        help="write every sweep deck from the three baselines",
    )
    ap.add_argument(
        "--run",
        action="store_true",
        help="execute xbeach in every prepared sweep directory",
    )
    ap.add_argument(
        "--xbeach",
        default=os.path.join(SCRIPT_DIR, "..", "..", "src", "xbeach", "xbeach"),
        help="xbeach executable used by --run",
    )
    args = ap.parse_args()

    if args.prepare:
        prepared = prepare_inputs()
        if args.run:
            exe = os.path.abspath(args.xbeach)
            if not os.path.isfile(exe):
                raise SystemExit(f"ERROR: xbeach executable not found at {exe}")
            _run_prepared(prepared, exe)

    rows = []
    ledger = {}

    benchmarks = [
        ("flume", "1D flume", _load_1d, "v_m2"),
        ("L4a", "L4a tide-only caisson", _load_2d, "v_m3"),
        ("L4b", "L4b wave-current caisson", _load_2d, "v_m3"),
    ]

    for case, title, loader, volkey in benchmarks:
        ledger[case] = {"title": title, "routes": {}}
        print(f"=== {title} ===")

        base_path = _baseline_path(case)
        if not os.path.isfile(base_path):
            print(f"  baseline missing ({base_path})")
            print("  run '--prepare --run' first")
            continue
        base = loader(base_path)

        for route in ("tau", "cf"):
            entries = [
                {"k": 1.00, "tag": "k100", **base, "s_ratio": 1.0, "v_ratio": 1.0}
            ]

            for tag, k in K_LEVELS[1:]:
                path = _candidate(route, case, tag)
                if not os.path.isfile(path):
                    print(f"  route {route} {tag}: missing")
                    continue
                met = loader(path)
                entries.append(
                    {
                        "k": k,
                        "tag": tag,
                        **met,
                        "s_ratio": met["s_max_mm"] / base["s_max_mm"],
                        "v_ratio": met[volkey] / base[volkey],
                    }
                )

            ledger[case]["routes"][route] = entries

            for e in entries:
                print(
                    f"  route {route}  k={e['k']:.2f}  "
                    f"S_max={e['s_max_mm']:9.6f} mm ({e['s_ratio']:.4f}x)  "
                    f"V={e[volkey]:.6e} ({e['v_ratio']:.4f}x)  "
                    f"A_exc={e['a_exceed_pct']:.2f}%"
                )
                rows.append(
                    {
                        "benchmark": case,
                        "route": route,
                        "k": f"{e['k']:.2f}",
                        "s_max_mm": f"{e['s_max_mm']:.9f}",
                        "s_ratio": f"{e['s_ratio']:.6f}",
                        "volume": f"{e[volkey]:.9e}",
                        "volume_ratio": f"{e['v_ratio']:.6f}",
                        "a_exceed_pct": f"{e['a_exceed_pct']:.4f}",
                    }
                )
        print()

    if not rows:
        print("No sweep outputs found; nothing written.")
        return 1

    with open(os.path.join(SCRIPT_DIR, "sensitivity_r2.json"), "w") as fh:
        json.dump(ledger, fh, indent=2)
    with open(os.path.join(SCRIPT_DIR, "sensitivity_r2.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print("Wrote sensitivity_r2.json and sensitivity_r2.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
