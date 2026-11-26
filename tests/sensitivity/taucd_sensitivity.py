"""tau_cd (Krone deposition threshold) sensitivity analysis.

Geometry: L2 one-dimensional flume (nx = 100, dx = 1 m, h0 = 0.5 m) with a
water-level head forcing dzs = 0.5 m. Four runs cover
tau_cd = 0.02, 0.05, 0.10, 0.20 Pa (all below tau_ce) at fixed
tau_ce = 0.30 Pa, beta_tc = 5 m^-1, M_ero = 1e-4 kg/m2/s, ws_mud = 1e-3 m/s.

Outputs
-------
    runs/taucd_sens/taucd_summary.csv       sweep summary ledger
    runs/taucd_sens/taucd_sensitivity.png   scour-depth time series

Usage
-----
    python3 taucd_sensitivity.py [--workdir DIR] [--xbeach PATH]
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

HERE = Path(__file__).resolve().parent
DEFAULT_XBEACH = HERE.parent.parent / "src" / "xbeach" / "xbeach"

# ── Domain and forcing ────────────────────────────────────────────────────────
NX = 100
DX = 1.0  # [m]
H0 = 0.5  # [m]
DZS = 0.5  # [m]
T_SIM = 1800  # [s]
TAU_CE = 0.30  # [Pa]
BETA = 5  # [m^-1]
M_ERO = 1e-4  # [kg/m2/s]
WS_MUD = 1e-3  # [m/s]
DT_OUT = 60  # [s]
CF = 0.005

TAUCDS = [0.02, 0.05, 0.10, 0.20]
LABELS = ["0.02", "0.05", "0.10", "0.20"]


def _all_keys() -> list[str]:
    """Every case the sweep is expected to produce."""
    return list(LABELS)


def make_case(base: Path, tau_cd: float) -> Path:
    tag = f"{tau_cd:.2f}"
    cdir = base / f"taucd_{tag}"
    cdir.mkdir(parents=True, exist_ok=True)

    x = np.arange(NX + 1, dtype=float) * DX
    np.savetxt(cdir / "x.grd", x.reshape(1, -1), fmt="%.2f")

    zb = -H0 * np.ones((1, NX + 1))
    np.savetxt(cdir / "bed.dep", zb, fmt="%.4f")

    with open(cdir / "tide.txt", "w") as f:
        f.write(
            f"0.0    0.0000  0.0000\n"
            f"10.0   {DZS:.4f}  0.0000\n"
            f"{T_SIM:.1f}  {DZS:.4f}  0.0000\n"
        )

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
M_ero       = {M_ERO:.2e}
tau_cd      = {tau_cd:.2f}
ws_mud      = {WS_MUD}
beta_tc     = {BETA}

bedfriccoef = {CF}
bedfriction = cf

CFL         = 0.7
tstop       = {T_SIM:.0f}

tstart      = 0.0
tintg       = {DT_OUT:.0f}
nglobalvar  = 5
zb
taubx
ero_coh
tau_c_bed
zs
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

    base = (args.workdir / "taucd_sens").resolve()
    base.mkdir(parents=True, exist_ok=True)
    exe = args.xbeach.resolve()
    if not exe.exists():
        raise SystemExit(
            f"ERROR: xbeach executable not found at {exe}. Build the model first."
        )

    results: dict[str, dict[str, np.ndarray]] = {}
    for tau_cd, label in zip(TAUCDS, LABELS):
        cdir = make_case(base, tau_cd)
        print(f"Running tau_cd={label} ...", flush=True)
        t0 = time.time()
        try:
            proc = subprocess.run(
                [str(exe)], cwd=cdir, capture_output=True, text=True,
                timeout=600,
            )
        except subprocess.TimeoutExpired:
            # Treat a timeout as a failed case so the partial-sweep guard below
            # reports it cleanly instead of aborting with a traceback.
            print("  ERROR: case exceeded the 600 s wall-clock limit")
            continue
        elapsed = time.time() - t0
        if proc.returncode != 0:
            print(f"  ERROR (exit {proc.returncode}): {proc.stderr[-400:]}")
            continue
        print(f"  OK in {elapsed:.1f}s")

        ds = Dataset(str(cdir / "xboutput.nc"))
        try:
            t = np.asarray(ds.variables["globaltime"][:], dtype=float)
            zb = np.asarray(ds.variables["zb"][:])
            taub = np.asarray(ds.variables["taubx"][:])
        finally:
            ds.close()

        ix = 50
        results[label] = {
            "t": t,
            "scour": -(zb[:, 0, ix] - zb[0, 0, ix]),
            "taub": taub[:, 0, ix],
        }
        print(
            f"  taub_max={float(np.max(taub[:, 0, ix])):.4f} Pa  "
            f"scour_max={float(np.max(results[label]['scour'])) * 1000:.3f} mm"
        )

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
    for label, col in zip(LABELS, colors):
        if label not in results:
            continue
        r = results[label]
        ax.plot(
            r["t"] / 60,
            r["scour"] * 1000,
            color=col,
            lw=2,
            label=f"tau_cd = {label} Pa",
        )

    ax.set_xlabel("Time [min]", fontsize=13)
    ax.set_ylabel("Scour depth [mm]", fontsize=13)
    ax.set_title("tau_cd sensitivity: scour depth at x = 50 m", fontsize=12)
    ax.legend(fontsize=11)
    ax.grid(alpha=0.4)
    fig.tight_layout()
    outfig = base / "taucd_sensitivity.png"
    fig.savefig(outfig, dpi=150)
    plt.close(fig)
    print(f"\nPlot saved: {outfig}")

    # ── CSV ───────────────────────────────────────────────────────────────────
    csvpath = base / "taucd_summary.csv"
    canonical = HERE / "taucd_summary.csv"
    with open(csvpath, "w", newline="") as f:
        f.write("tau_cd_Pa,max_scour_mm,final_scour_mm,taub_max_Pa\n")
        for label in LABELS:
            r = results[label]
            f.write(
                f"{label},"
                f"{float(np.max(r['scour'])) * 1000:.5f},"
                f"{float(r['scour'][-1]) * 1000:.5f},"
                f"{float(np.max(r['taub'])):.5f}\n"
            )
    print(f"CSV:  {csvpath}")
    shutil.copyfile(csvpath, canonical)
    print(f"Figure input refreshed: {canonical}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
