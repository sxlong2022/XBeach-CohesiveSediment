"""
plot_Fig9_dimensionless.py — Publication figure for Section 5.2
===============================================================
Generates:
  Fig9_sensitivity_dimensionless.png: 3-panel dimensionless scaling synthesis
  (a) Depth-hardening scaling: beta*S [-] and normalized scour S / S_ref across stratified beds
  (b) Erodibility scaling: M_ero / M_ref [-] vs. S / S_ref [-] with morphodynamic feedback regime
  (c) Threshold ratio scaling: tau_cd / tau_ce [-] vs. S / S_ref [-] confirming deposition invariance

Style: Ocean Engineering (Elsevier) via oe_style.py (600 dpi)
Visual harmonization:
  - Typography elevated for 84% Word document scaling (axis labels 8.5 pt, ticks 7.5 pt, callouts 7.0 pt)
  - Subtle precision grid lines (lw=0.5, ls=':', color='#e2e8f0') matching Figs 2, 3, 4, 8
  - Symmetrical inter-panel spacing (all single-axis panels)
"""

import os
import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

# Import oe_style
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from oe_style import apply_style, W2, C, label_panel, savefig_pub

apply_style()

BASE_DIR = os.path.dirname(__file__)
CSV_BETA = os.path.join(BASE_DIR, 'beta_tc_summary.csv')
CSV_MERO = os.path.join(BASE_DIR, 'mero_summary.csv')
CSV_TAUCD = os.path.join(BASE_DIR, 'taucd_summary.csv')

OUT_DIR = os.path.join(BASE_DIR, '..', 'figures')
os.makedirs(OUT_DIR, exist_ok=True)
OUT_FIG = os.path.join(OUT_DIR, 'Fig9_sensitivity_dimensionless.png')

# Load CSV data
df_beta = pd.read_csv(CSV_BETA, comment='#')
df_mero = pd.read_csv(CSV_MERO, comment='#')
df_taucd = pd.read_csv(CSV_TAUCD, comment='#')


def plot_fig9():
    W_tot = W2     # 7.48 in
    H_tot = 2.60   # 2.60 in
    
    fig, axes = plt.subplots(1, 3, figsize=(W_tot, H_tot))
    plt.subplots_adjust(left=0.08, right=0.95, bottom=0.19, top=0.88, wspace=0.38)

    # Reference values for normalization
    # For beta: normalize by baseline beta = 5 m^-1 case
    s_ref_beta = df_beta.loc[df_beta['beta_tc'] == 5, 'scour_final_mm'].iloc[0]  # 43.618 mm
    # For M_ero: normalize by baseline M_ero = 1e-4 kg/m^2/s case
    m_ref = 1.0e-4
    s_ref_mero = df_mero.loc[df_mero['M_ero_kg_m2_s'] == m_ref, 'final_scour_mm'].iloc[0]  # 22.5626 mm
    # For tau_cd: normalize by baseline tau_ce = 0.30 Pa and baseline scour
    tau_ce_ref = 0.30
    s_ref_taucd = df_taucd.loc[df_taucd['tau_cd_Pa'] == 0.05, 'final_scour_mm'].iloc[0]  # 22.5626 mm

    # ── Panel (a): Depth-hardening scaling (beta * S) ───────────────────────────
    ax_a = axes[0]
    label_panel(ax_a, 'a', x=-0.16, y=1.05, fontsize=8.5, fontweight='bold')
    ax_a.grid(True, ls=':', lw=0.5, color='#e2e8f0', alpha=0.8, zorder=0)

    # Filter stratified beds (beta > 0)
    df_strat = df_beta[df_beta['beta_tc'] > 0].copy()
    beta_s = df_strat['beta_tc'].values * (df_strat['scour_final_mm'].values / 1000.0)  # dimensionless
    s_norm_beta = df_strat['scour_final_mm'].values / s_ref_beta

    ax_a.plot(beta_s, s_norm_beta, color=C[0], marker='o', ms=5.0, lw=1.5, ls='-', zorder=3)
    ax_a.axhline(1.0, color='gray', ls='--', lw=0.8, zorder=1)
    
    # Label individual points with beta values
    for b_val, bs_val, sn_val in zip(df_strat['beta_tc'].values, beta_s, s_norm_beta):
        offset_y = 0.08 if b_val == 2 else (0.18 if b_val == 5 else 0.10)
        ax_a.annotate(r'$\beta = ' + f'{int(b_val)}' + r'\ \mathrm{m}^{-1}$',
                      xy=(bs_val, sn_val), xytext=(bs_val + 0.012, sn_val + offset_y),
                      fontsize=7.0, color='#333333', zorder=4,
                      arrowprops=dict(arrowstyle='->', lw=0.6, color='#666666'))

    ax_a.set_xlabel(r'Hardening parameter $\Pi_\beta = \beta S$ [$-$]', fontsize=8.5)
    ax_a.set_ylabel(r'Normalized scour $S / S_{\beta=5}$ [$-$]', fontsize=8.5, labelpad=3)
    ax_a.tick_params(axis='both', labelsize=7.5)
    ax_a.set_xlim(0.14, 0.32)
    ax_a.set_ylim(0.4, 2.3)
    ax_a.xaxis.set_major_locator(MultipleLocator(0.05))
    ax_a.yaxis.set_major_locator(MultipleLocator(0.4))

    # Text box for self-limiting saturation band
    ax_a.text(0.50, 0.12, r'Self-limiting band' + '\n' + r'$\Pi_\beta \in [0.17, 0.28]$',
              transform=ax_a.transAxes, fontsize=7.0, ha='center', va='center', zorder=5,
              bbox=dict(boxstyle='round,pad=0.22', fc='white', ec='#cbd5e1', lw=0.5))

    # ── Panel (b): Erodibility scaling (M_ero / M_ref) ───────────────────────────
    ax_b = axes[1]
    label_panel(ax_b, 'b', x=-0.16, y=1.05, fontsize=8.5, fontweight='bold')
    ax_b.grid(True, ls=':', lw=0.5, color='#e2e8f0', alpha=0.8, zorder=0)

    m_norm = df_mero['M_ero_kg_m2_s'].values / m_ref
    s_norm_mero = df_mero['final_scour_mm'].values / s_ref_mero

    ax_b.plot(m_norm, s_norm_mero, color=C[0], marker='o', ms=5.0, lw=1.5, ls='-', zorder=3)
    ax_b.axhline(1.0, color='gray', ls='--', lw=0.8, zorder=1)
    ax_b.set_xscale('log')
    ax_b.set_xlabel(r'Erodibility ratio $\Pi_M = M_{\mathrm{ero}} / M_{\mathrm{ref}}$ [$-$]', fontsize=8.5)
    ax_b.set_ylabel(r'Normalized scour $S / S_{\mathrm{ref}}$ [$-$]', fontsize=8.5, labelpad=3)
    ax_b.tick_params(axis='both', labelsize=7.5)
    ax_b.set_xlim(0.2, 15.0)
    ax_b.set_ylim(0.2, 1.4)
    ax_b.yaxis.set_major_locator(MultipleLocator(0.2))

    # Regime annotations
    ax_b.annotate('Quasi-equilibrium\nplateau', xy=(1.0, 1.0), xytext=(0.35, 1.18),
                  arrowprops=dict(arrowstyle='->', lw=0.6, color='#666666'),
                  fontsize=7.0, color='#333333', zorder=4,
                  bbox=dict(boxstyle='round,pad=0.20', fc='white', ec='#cbd5e1', lw=0.5))
    ax_b.annotate('Backwater relaxation\nregime', xy=(10.0, 0.342), xytext=(1.8, 0.42),
                  arrowprops=dict(arrowstyle='->', lw=0.6, color='#666666'),
                  fontsize=7.0, color='#333333', zorder=4,
                  bbox=dict(boxstyle='round,pad=0.20', fc='white', ec='#cbd5e1', lw=0.5))

    # ── Panel (c): Threshold ratio scaling (tau_cd / tau_ce) ────────────────────
    ax_c = axes[2]
    label_panel(ax_c, 'c', x=-0.16, y=1.05, fontsize=8.5, fontweight='bold')
    ax_c.grid(True, ls=':', lw=0.5, color='#e2e8f0', alpha=0.8, zorder=0)

    tau_ratio = df_taucd['tau_cd_Pa'].values / tau_ce_ref
    s_norm_taucd = df_taucd['final_scour_mm'].values / s_ref_taucd

    ax_c.plot(tau_ratio, s_norm_taucd, color=C[0], marker='o', ms=5.0, lw=1.5, ls='-', zorder=3)
    ax_c.axhline(1.0, color='gray', ls='--', lw=0.8, zorder=1)
    ax_c.set_xlabel(r'Threshold ratio $\Pi_\tau = \tau_{\mathrm{cd}} / \tau_{\mathrm{ce}}$ [$-$]', fontsize=8.5)
    ax_c.set_ylabel(r'Normalized scour $S / S_{\mathrm{ref}}$ [$-$]', fontsize=8.5, labelpad=3)
    ax_c.tick_params(axis='both', labelsize=7.5)
    ax_c.set_xlim(0.0, 0.75)
    ax_c.set_ylim(0.7, 1.3)
    ax_c.xaxis.set_major_locator(MultipleLocator(0.15))
    ax_c.yaxis.set_major_locator(MultipleLocator(0.1))

    # Inset / Text box confirming invariant plateau
    ax_c.text(0.50, 0.30, r'Near-field deposition invariant' + '\n' +
              r'$S / S_{\mathrm{ref}} \equiv 1.000$' + '\n' + r'($\tau_{\mathrm{b}} / \tau_{\mathrm{ce}} \approx 73 \gg 1$)',
              transform=ax_c.transAxes, fontsize=7.0, ha='center', va='center', zorder=5,
              bbox=dict(boxstyle='round,pad=0.22', fc='white', ec='#cbd5e1', lw=0.6))

    savefig_pub(fig, OUT_FIG)
    plt.close(fig)


if __name__ == '__main__':
    print(f"Generating Fig. 9 dimensionless summary...")
    plot_fig9()
    print("Fig. 9 successfully generated.")
