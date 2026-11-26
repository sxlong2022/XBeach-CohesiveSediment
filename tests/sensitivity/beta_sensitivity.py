"""beta_tc sensitivity analysis of the bed-hardening rate.

Geometry: L2 one-dimensional flume (nx = 100, dx = 1 m, h0 = 0.3 m) with a
water-level head forcing dzs = 0.06 m. Four runs cover beta_tc = 0, 2, 5, 10
[m^-1] at fixed tau_ce = 0.30 Pa, M_ero = 3e-4 kg/m2/s, tau_cd = 0.10 Pa.

Outputs
-------
    runs/beta_sens/beta_tc_summary.csv       sweep summary ledger
    runs/beta_sens/beta_tc_sensitivity.png   scour-depth time series

Usage
-----
    python3 beta_sensitivity.py [--workdir DIR] [--xbeach PATH]
"""

from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

HERE = Path(__file__).resolve().parent
DEFAULT_XBEACH = HERE.parent.parent / "src" / "xbeach" / "xbeach"

# ── Domain and forcing (L2 flume) ──────────────────────────────────────────────
NX = 100  # cells -> NX+1 = 101 points
DX = 1.0  # [m]
H0 = 0.3  # [m] water depth
DZS = 0.06  # [m] tidal head forcing
T_SIM = 600  # [s]
TAU_CE = 0.30  # [Pa]
M_ERO = 3e-4  # [kg/m2/s]
WS_MUD = 1e-3  # [m/s]
TAU_CD = 0.10  # [Pa]
DT_OUT = 30  # [s] between snapshots
CF = 0.005

BETAS = [0, 2, 5, 10]


def _all_keys() -> list[int]:
    """Every case the sweep is expected to produce."""
    return list(BETAS)


def make_case(base: Path, beta: int) -> Path:
    cdir = base / f"beta{beta:02d}"
    cdir.mkdir(parents=True, exist_ok=True)

    x = np.arange(NX + 1, dtype=float) * DX
    np.savetxt(cdir / "x.grd", x.reshape(1, -1), fmt="%.2f")

    zb = -H0 * np.ones((1, NX + 1))
    np.savetxt(cdir / "bed.dep", zb, fmt="%.4f")

    # tide.txt: two nodes, instantaneous head ramp at t = 10 s
    with open(cdir / "tide.txt", "w") as f:
        for t in (0.0, 10.0, float(T_SIM)):
            zs_front = DZS if t >= 10.0 else 0.0
            f.write(f"{t:.1f}  {zs_front:.4f}  0.0000\n")

    params = f"""\
xfile       = x.grd
depfile     = bed.dep
nx          = {NX}
ny          = 0
posdwn      = 0
vardx       = 0
dx          = {DX}
dy          = 1.0

wavemodel   = 1
thetamin    = 0.0
thetamax    = 0.0
dtheta      = 10.0

left        = abs_1d
right       = abs_1d
back        = abs_1d
wbctype     = 0
zs0         = 0.0

tideloc     = 2
zs0file     = tide.txt
paulrevere  = 0

morphology  = 1
morfac      = 1

sedcal      = 1
ngd         = 1
D50         = 0.0002
D90         = 0.0003
rhos        = 1300.0
por         = 0.4

sedtype     = 1
tau_ce      = {TAU_CE}
M_ero       = {M_ERO}
tau_cd      = {TAU_CD}
ws_mud      = {WS_MUD}
beta_tc     = {beta}

bedfriccoef = {CF}
bedfriction = cf

CFL         = 0.7
tstop       = {T_SIM:.0f}

% Output
tstart      = 0.0
tintg       = {DT_OUT:.0f}
nglobalvar  = 3
zb
ero_coh
tau_c_bed
"""
    (cdir / "params.txt").write_text(params)
    return cdir


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--workdir",
        type=Path,
        default=HERE / "runs",
        help="Root directory for sweep runs (default: <script>/runs)",
    )
    parser.add_argument(
        "--xbeach",
        type=Path,
        default=DEFAULT_XBEACH,
        help="Path to the xbeach executable (default: ../../src/xbeach/xbeach)",
    )
    args = parser.parse_args()

    base = (args.workdir / "beta_sens").resolve()
    base.mkdir(parents=True, exist_ok=True)
    exe = args.xbeach.resolve()
    if not exe.exists():
        raise SystemExit(
            f"ERROR: xbeach executable not found at {exe}. Build the model first."
        )

    results: dict[int, dict[str, float | np.ndarray]] = {}
    for beta in BETAS:
        cdir = make_case(base, beta)
        print(f"Running beta_tc={beta} ...", flush=True)
        t0 = time.time()
        try:
            proc = subprocess.run(
                [str(exe)], cwd=cdir, capture_output=True, text=True,
                timeout=300,
            )
        except subprocess.TimeoutExpired:
            # Treat a timeout as a failed case so the partial-sweep guard below
            # reports it cleanly instead of aborting with a traceback.
            print("  ERROR: case exceeded the 300 s wall-clock limit")
            continue
        elapsed = time.time() - t0
        if proc.returncode != 0:
            print(f"  ERROR (exit {proc.returncode}): {proc.stderr[-400:]}")
            continue
        print(f"  Done in {elapsed:.1f}s")

        ds = Dataset(str(cdir / "xboutput.nc"))
        try:
            zb = np.asarray(ds.variables["zb"][:])  # (nt, 1, nx+1)
            t = np.asarray(ds.variables["globaltime"][:], dtype=float)
            tau_c = np.asarray(ds.variables["tau_c_bed"][:])
        finally:
            ds.close()

        scour = -(zb[:, 0, 50] - zb[0, 0, 50])  # positive = scour
        results[beta] = {
            "t": t,
            "scour": scour,
            "tau_c_final": float(tau_c[-1, 0, 50]),
        }
        print(f"  Max scour at x = 50 m: {float(scour.max()) * 1000:.3f} mm")

    if not results:
        raise SystemExit("ERROR: no successful runs; nothing to summarise.")

    # A partial sweep would leave non-numeric cells in the summary CSV and
    # break the figure scripts, which reduce those columns numerically.
    failed = [str(key) for key in _all_keys() if key not in results]
    if failed:
        raise SystemExit(
            "ERROR: sweep case(s) " + ", ".join(failed) +
            " did not complete; rerun before drawing the figures."
        )

    # ── Plot ──────────────────────────────────────────────────────────────────
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(8, 5))
    colors = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"]
    for beta, col in zip(BETAS, colors):
        if beta not in results:
            continue
        r = results[beta]
        ax.plot(
            r["t"], r["scour"] * 1000, color=col, lw=2, label=f"beta = {beta} m^-1"
        )

    ax.set_xlabel("Time [s]", fontsize=13)
    ax.set_ylabel("Scour depth [mm]", fontsize=13)
    ax.set_title(
        "beta_tc sensitivity: scour depth vs time (x = 50 m, 1D flume)", fontsize=12
    )
    ax.legend(fontsize=11)
    ax.grid(True, alpha=0.4)
    fig.tight_layout()
    outfig = base / "beta_tc_sensitivity.png"
    fig.savefig(outfig, dpi=150)
    plt.close(fig)
    print(f"\nPlot saved: {outfig}")

    # ── CSV summary ───────────────────────────────────────────────────────────
    csvpath = base / "beta_tc_summary.csv"
    canonical = HERE / "beta_tc_summary.csv"
    with open(csvpath, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["beta_tc", "max_scour_mm", "scour_final_mm", "tau_c_final_Pa"])
        for beta in BETAS:
            r = results[beta]
            w.writerow(
                [
                    beta,
                    f"{float(r['scour'].max()) * 1000:.4f}",
                    f"{float(r['scour'][-1]) * 1000:.4f}",
                    f"{r['tau_c_final']:.4f}",
                ]
            )
    print(f"CSV saved:  {csvpath}")
    shutil.copyfile(csvpath, canonical)
    print(f"Figure input refreshed: {canonical}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
