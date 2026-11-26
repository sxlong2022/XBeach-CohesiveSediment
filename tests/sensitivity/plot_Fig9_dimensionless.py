"""
plot_Fig9_dimensionless.py -- Fig. 9: dimensionless synthesis of the
constitutive-parameter sweeps (current solver build)
================================================================================
Buckingham-Pi groups formed from the same sweep CSVs as Fig. 8:

  (a) depth-hardening group  Pi_beta = beta * S      vs  S / S(beta=5)
  (b) erodibility group      Pi_M   = M_ero / M_ref  vs  S / S(M_ref),  M_ref = 1e-4
  (c) threshold group        Pi_d    = tau_cd / tau_ce vs S / S(tau_cd=0.05)

All axes are derived from the data.  Regime interpretation belongs to the
manuscript prose, not to this figure.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

import matplotlib.pyplot as plt
import pandas as pd

from oe_style import apply_style, W2, C, label_panel, savefig_pub

apply_style()

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.join(BASE_DIR, "..", "figures")
os.makedirs(FIG_DIR, exist_ok=True)

CSV_BETA = os.path.join(BASE_DIR, "beta_tc_summary.csv")
CSV_MERO = os.path.join(BASE_DIR, "mero_summary.csv")
CSV_TAUCD = os.path.join(BASE_DIR, "taucd_summary.csv")

M_REF = 1.0e-4          # [kg/m2/s] reference erodibility
TAU_CE_REF = 0.30       # [Pa] reference critical erosion shear stress
BETA_REF = 5.0          # [m^-1] reference hardening rate
TAU_CD_REF = 0.05       # [Pa] reference deposition threshold


def _pad(lo, hi, frac=0.15):
    """Symmetric-friendly padding for data-driven axis limits.

    A degenerate series takes its fallback half-width from the data magnitude.
    `abs(lo or 1.0)` would replace a genuine 0.0 with 1.0, so test for None.
    """
    if lo == hi:
        half = 0.5 * abs(lo) if lo != 0.0 else 0.5
        lo, hi = lo - half, hi + half
    span = hi - lo
    return lo - frac * span, hi + frac * span


def plot_fig9():
    df_beta = pd.read_csv(CSV_BETA, comment="#")
    df_mero = pd.read_csv(CSV_MERO, comment="#")
    df_taucd = pd.read_csv(CSV_TAUCD, comment="#")

    fig, axes = plt.subplots(1, 3, figsize=(W2, 2.6))
    plt.subplots_adjust(left=0.08, right=0.965, bottom=0.24, top=0.86, wspace=0.44)

    # (a) depth-hardening group ------------------------------------------------
    ax = axes[0]
    label_panel(ax, "a")
    # Include the beta = 0 unstratified baseline so the full sweep is visible:
    # Pi_beta = 0 with S/S(beta=5) at its unstratified value.
    df_beta_all = df_beta.copy()
    pi_beta = df_beta_all["beta_tc"].values * (df_beta_all["scour_final_mm"].values / 1000.0)
    s_base = df_beta.loc[df_beta["beta_tc"] == BETA_REF, "scour_final_mm"].iloc[0]
    s_norm_beta = df_beta_all["scour_final_mm"].values / s_base

    ax.plot(pi_beta, s_norm_beta, color=C[0], marker="o", ms=5.0, lw=1.5)
    ax.axhline(1.0, color="gray", ls="--", lw=0.8, zorder=1)
    ax.set_xlabel(r"$\beta S$ [$-$]", fontsize=8.5)
    ax.set_ylabel(r"$S / S_{\beta=5}$ [$-$]", fontsize=8.5, labelpad=3)
    ax.tick_params(labelsize=7.5)
    lo_x, hi_x = _pad(pi_beta.min(), pi_beta.max())
    ax.set_xlim(max(0.0, lo_x), hi_x)
    lo_y, hi_y = _pad(s_norm_beta.min(), s_norm_beta.max())
    ax.set_ylim(lo_y, hi_y)

    # (b) erodibility group ----------------------------------------------------
    ax = axes[1]
    label_panel(ax, "b")
    pi_m = df_mero["M_ero_kg_m2_s"].values / M_REF
    s_base = df_mero.loc[df_mero["M_ero_kg_m2_s"] == M_REF, "final_scour_mm"].iloc[0]
    s_norm_m = df_mero["final_scour_mm"].values / s_base

    ax.plot(pi_m, s_norm_m, color=C[0], marker="o", ms=5.0, lw=1.5)
    ax.axhline(1.0, color="gray", ls="--", lw=0.8, zorder=1)
    ax.set_xscale("log")
    ax.set_xlabel(r"$\Pi_{\mathrm{M}} = M_{\mathrm{ero}}/M_{\mathrm{ref}}$ [$-$]", fontsize=8.5)
    ax.set_ylabel(r"$S / S_{\mathrm{ref}}$ [$-$]", fontsize=8.5, labelpad=3)
    ax.tick_params(labelsize=7.5)
    ax.set_xlim(pi_m.min() * 0.6, pi_m.max() * 1.6)
    lo_y, hi_y = _pad(s_norm_m.min(), s_norm_m.max())
    ax.set_ylim(lo_y, hi_y)

    # (c) threshold group ------------------------------------------------------
    ax = axes[2]
    label_panel(ax, "c")
    pi_d = df_taucd["tau_cd_Pa"].values / TAU_CE_REF
    s_base = df_taucd.loc[df_taucd["tau_cd_Pa"] == TAU_CD_REF, "final_scour_mm"].iloc[0]
    s_norm_d = df_taucd["final_scour_mm"].values / s_base

    ax.plot(pi_d, s_norm_d, color=C[0], marker="o", ms=5.0, lw=1.5)
    ax.axhline(1.0, color="gray", ls="--", lw=0.8, zorder=1)
    ax.set_xlabel(r"$\Pi_{\mathrm{d}} = \tau_{\mathrm{cd}}/\tau_{\mathrm{ce},0}$ [$-$]", fontsize=8.5)
    ax.set_ylabel(r"$S / S_{\mathrm{ref}}$ [$-$]", fontsize=8.5, labelpad=3)
    ax.tick_params(labelsize=7.5)
    lo_x, hi_x = _pad(pi_d.min(), pi_d.max())
    # Pi_d = tau_cd/tau_ce is strictly positive, so clamp the padded lower bound
    # to zero exactly as panels (a) and (b) do.
    ax.set_xlim(max(0.0, lo_x), hi_x)
    lo_y, hi_y = _pad(s_norm_d.min(), s_norm_d.max())
    ax.set_ylim(lo_y, hi_y)

    savefig_pub(fig, os.path.join(FIG_DIR, "Fig9_sensitivity_dimensionless.png"))
    plt.close(fig)


if __name__ == "__main__":
    print("Generating Fig. 9...")
    plot_fig9()
    print("Fig. 9 successfully generated.")
