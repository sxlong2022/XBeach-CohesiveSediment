"""
plot_Fig8_sensitivity.py -- Fig. 8: constitutive-parameter sensitivity of the
one-dimensional cohesive flume (current solver build)
================================================================================
Three panels, every value read from the sweep-summary CSVs produced by the
current binary (beta_sensitivity.py, mero_sensitivity.py + postprocess,
taucd_sensitivity.py + postprocess):

  (a) bed-hardening rate beta_tc: final pit-centre scour [mm] and the
      pit-base critical shear stress tau_ce,final [mPa]
  (b) surface erodibility M_ero: final scour [mm] on a logarithmic axis
  (c) Krone deposition threshold tau_cd: final scour [mm]

Axis limits are derived from the data (no hardcoded magnitudes).  Regime
interpretation and annotations belong to the manuscript prose, not to the
figure.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.ticker import MultipleLocator

from oe_style import apply_style, W2, C, label_panel, savefig_pub

apply_style()

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.join(BASE_DIR, "..", "figures")
os.makedirs(FIG_DIR, exist_ok=True)

CSV_BETA = os.path.join(BASE_DIR, "beta_tc_summary.csv")
CSV_MERO = os.path.join(BASE_DIR, "mero_summary.csv")
CSV_TAUCD = os.path.join(BASE_DIR, "taucd_summary.csv")


def _pad(lo, hi, frac=0.12):
    """Symmetric-friendly padding for data-driven axis limits.

    When the series is degenerate, the fallback half-width comes from the data
    magnitude itself. `abs(lo or 1.0)` would substitute 1.0 for a genuine 0.0 and
    centre the axis on the wrong value, so the check tests for None instead.
    """
    if lo == hi:
        half = 0.5 * abs(lo) if lo != 0.0 else 0.5
        lo, hi = lo - half, hi + half
    span = hi - lo
    return lo - frac * span, hi + frac * span


def plot_fig8():
    df_beta = pd.read_csv(CSV_BETA, comment="#")
    df_mero = pd.read_csv(CSV_MERO, comment="#")
    df_taucd = pd.read_csv(CSV_TAUCD, comment="#")

    fig, axes = plt.subplots(1, 3, figsize=(W2, 2.6))
    plt.subplots_adjust(left=0.075, right=0.965, bottom=0.24, top=0.86, wspace=0.46)

    # Shift subplot (b) slightly to the right (~3.8 mm) to provide comfortable clearance
    # between Fig 8a right ylabel (tau_ce,final) and Fig 8b left ylabel (S).
    pos_b = axes[1].get_position()
    axes[1].set_position([pos_b.x0 + 0.020, pos_b.y0, pos_b.width, pos_b.height])

    # (a) bed-hardening rate beta_tc -----------------------------------------
    ax = axes[0]
    label_panel(ax, "a")
    beta_vals = df_beta["beta_tc"].values
    scour_beta = df_beta["scour_final_mm"].values
    tauc_beta = df_beta["tau_c_final_Pa"].values * 1e3          # [mPa]

    ax.plot(beta_vals, scour_beta, color=C[0], marker="o", ms=5.0, lw=1.5, label="Scour depth $S$")
    ax.set_xlabel(r"$\beta$ [m$^{-1}$]", fontsize=8.5)
    ax.set_ylabel(r"$S$ [mm]", color=C[0], fontsize=8.5)
    ax.tick_params(axis="y", labelcolor=C[0], labelsize=7.5)
    ax.tick_params(axis="x", labelsize=7.5)
    ax.xaxis.set_major_locator(MultipleLocator(2))
    lo, hi = _pad(scour_beta.min(), scour_beta.max())
    ax.set_ylim(lo, hi)

    ax2 = ax.twinx()
    ax2.plot(beta_vals, tauc_beta, color=C[1], marker="s", ms=4.5, lw=1.3, ls="--", label=r"$\tau_{\mathrm{ce,final}}$")
    ax2.set_ylabel(r"$\tau_{\mathrm{ce,final}}$ [mPa]", color=C[1], fontsize=8.5, labelpad=3)
    ax2.tick_params(axis="y", labelcolor=C[1], labelsize=7.5)
    lo2, hi2 = _pad(tauc_beta.min(), tauc_beta.max())
    ax2.set_ylim(lo2, hi2)

    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    # Placed at bottom-centre: the two curves cross inside the panel, so every
    # corner is occupied by a curve endpoint.  Of the nine standard anchors this
    # is the only bottom-middle position with zero vertex occlusion.
    ax.legend(h1 + h2, l1 + l2, loc="lower center", fontsize=6.3, framealpha=0.9)
    # (b) surface erodibility M_ero ------------------------------------------
    ax = axes[1]
    label_panel(ax, "b")
    mero_vals = df_mero["M_ero_kg_m2_s"].values
    scour_mero = df_mero["final_scour_mm"].values

    ax.plot(mero_vals, scour_mero, color=C[0], marker="o", ms=5.0, lw=1.5)
    ax.set_xscale("log")
    ax.set_xlabel(r"$M_{\mathrm{ero}}$ [kg/m$^2$/s]", fontsize=8.5)
    ax.set_ylabel(r"$S$ [mm]", fontsize=8.5)
    ax.tick_params(labelsize=7.5)
    ax.set_xlim(mero_vals.min() * 0.6, mero_vals.max() * 1.6)
    lo, hi = _pad(scour_mero.min(), scour_mero.max())
    ax.set_ylim(max(0.0, lo), hi)

    # (c) Krone deposition threshold tau_cd ----------------------------------
    ax = axes[2]
    label_panel(ax, "c")
    taucd_vals = df_taucd["tau_cd_Pa"].values
    scour_taucd = df_taucd["final_scour_mm"].values

    ax.plot(taucd_vals, scour_taucd, color=C[0], marker="o", ms=5.0, lw=1.5)
    ax.set_xlabel(r"$\tau_{\mathrm{cd}}$ [Pa]", fontsize=8.5)
    ax.set_ylabel(r"$S$ [mm]", fontsize=8.5)
    ax.tick_params(labelsize=7.5)
    ax.xaxis.set_major_locator(MultipleLocator(0.05))
    lo, hi = _pad(scour_taucd.min(), scour_taucd.max())
    ax.set_ylim(lo, hi)

    savefig_pub(fig, os.path.join(FIG_DIR, "Fig8_sensitivity_curves.png"))
    plt.close(fig)


if __name__ == "__main__":
    print("Generating Fig. 8...")
    plot_fig8()
    print("Fig. 8 successfully generated.")
