"""
plot_Fig8_sensitivity.py — Publication figure for Section 5.1
=============================================================
Generates:
  Fig8_sensitivity_curves.png: 3-panel parametric sensitivity curves
  (a) Bed strength coefficient beta effect on scour depth and final bed resistance
  (b) Surface erodibility coefficient M_ero effect on scour depth
  (c) Critical deposition shear stress tau_cd invariance under active scour forcing

Style: Ocean Engineering (Elsevier) via oe_style.py (600 dpi)
Non-uniform inter-panel spacing:
  gap(a-b) > gap(b-c) to perfectly accommodate twinx right-axis without visual imbalance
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
OUT_FIG = os.path.join(OUT_DIR, 'Fig8_sensitivity_curves.png')

# Load CSV data
df_beta = pd.read_csv(CSV_BETA, comment='#')
df_mero = pd.read_csv(CSV_MERO, comment='#')
df_taucd = pd.read_csv(CSV_TAUCD, comment='#')


def plot_fig8():
    W_tot = W2     # 7.48 in
    H_tot = 2.60   # 2.60 in for generous vertical clearance
    
    fig = plt.figure(figsize=(W_tot, H_tot))

    # Explicit geometric layout
    # x0: 0.54 in, w_ax: 1.76 in, h_ax: 1.78 in, b: 0.46 in
    # g_ab: 0.92 in (twinx clearance), g_bc: 0.58 in (standard clearance)
    w_ax_norm = 1.76 / W_tot
    h_ax_norm = 1.78 / H_tot
    b_norm = 0.46 / H_tot
    
    x_a = 0.54 / W_tot
    x_b = (0.54 + 1.76 + 0.92) / W_tot
    x_c = (0.54 + 1.76 + 0.92 + 1.76 + 0.58) / W_tot
    
    ax_a = fig.add_axes([x_a, b_norm, w_ax_norm, h_ax_norm])
    ax_b = fig.add_axes([x_b, b_norm, w_ax_norm, h_ax_norm])
    ax_c = fig.add_axes([x_c, b_norm, w_ax_norm, h_ax_norm])

    # ── Panel (a): beta_tc sensitivity ──────────────────────────────────────────
    label_panel(ax_a, 'a', x=-0.16, y=1.05, fontsize=8.5, fontweight='bold')
    
    beta_vals = df_beta['beta_tc'].values
    scour_beta = df_beta['scour_final_mm'].values
    tauc_beta = df_beta['tau_c_final_Pa'].values * 1e3  # mPa
    
    # Subtle precision grid matching Figs 2 & 3
    ax_a.grid(True, ls=':', lw=0.5, color='#e2e8f0', alpha=0.8, zorder=0)
    
    # Primary axis: Scour depth S
    line_s = ax_a.plot(beta_vals, scour_beta, color=C[0], marker='o', ms=5.0,
                       lw=1.5, ls='-', zorder=3, label=r'Scour depth $S$')
    ax_a.set_xlabel(r'$\beta$ [m$^{-1}$]', fontsize=8.5)
    ax_a.set_ylabel(r'Scour depth $S$ [mm]', color=C[0], fontsize=8.5, labelpad=3)
    ax_a.tick_params(axis='x', labelsize=7.5)
    ax_a.tick_params(axis='y', labelcolor=C[0], labelsize=7.5)
    ax_a.set_xlim(-0.5, 10.5)
    ax_a.set_ylim(0, 100)
    ax_a.xaxis.set_major_locator(MultipleLocator(2))
    ax_a.yaxis.set_major_locator(MultipleLocator(20))
    
    # Secondary axis: Final critical shear stress
    ax_a2 = ax_a.twinx()
    line_tc = ax_a2.plot(beta_vals, tauc_beta, color=C[1], marker='s', ms=4.5,
                         lw=1.3, ls='--', zorder=4, label=r'$\tau_{\mathrm{ce,final}}$')
    ax_a2.set_ylabel(r'$\tau_{\mathrm{ce,final}}$ [mPa]', color=C[1], fontsize=8.5, labelpad=3)
    ax_a2.tick_params(axis='y', labelcolor=C[1], labelsize=7.5)
    ax_a2.set_ylim(45, 75)
    ax_a2.yaxis.set_major_locator(MultipleLocator(10))
    
    # Combined legend
    lines = line_s + line_tc
    labels = [l.get_label() for l in lines]
    ax_a.legend(lines, labels, loc='upper right', fontsize=7.0, framealpha=0.92,
                facecolor='white', edgecolor='#cbd5e1', handlelength=1.6)
    
    # Energy-slope collapse annotation box
    ax_a.annotate(r'$\beta = 0$: Energy-slope collapse', xy=(0.0, 2.02), xytext=(1.8, 8.0),
                  arrowprops=dict(arrowstyle='->', lw=0.7, color='#555555'),
                  fontsize=7.0, color='#333333', zorder=5,
                  bbox=dict(boxstyle='round,pad=0.20', fc='white', ec='#cbd5e1', lw=0.5))

    # ── Panel (b): M_ero sensitivity ───────────────────────────────────────────
    label_panel(ax_b, 'b', x=-0.16, y=1.05, fontsize=8.5, fontweight='bold')
    ax_b.grid(True, ls=':', lw=0.5, color='#e2e8f0', alpha=0.8, zorder=0)
    
    mero_vals = df_mero['M_ero_kg_m2_s'].values
    scour_mero = df_mero['final_scour_mm'].values
    
    ax_b.plot(mero_vals, scour_mero, color=C[0], marker='o', ms=5.0, lw=1.5, ls='-', zorder=3)
    ax_b.set_xscale('log')
    ax_b.set_xlabel(r'$M_{\mathrm{ero}}$ [kg/m$^2$/s]', fontsize=8.5)
    ax_b.set_ylabel(r'Scour depth $S$ [mm]', fontsize=8.5, labelpad=3)
    ax_b.tick_params(axis='both', labelsize=7.5)
    ax_b.set_xlim(2e-5, 2e-3)
    ax_b.set_ylim(0, 30)
    ax_b.yaxis.set_major_locator(MultipleLocator(5))
    
    # Backwater relaxation annotation
    ax_b.annotate('Backwater relaxation\nregime', xy=(1e-3, 7.71), xytext=(1.1e-4, 11.0),
                  arrowprops=dict(arrowstyle='->', lw=0.7, color='#555555'),
                  fontsize=7.0, color='#333333', zorder=5,
                  bbox=dict(boxstyle='round,pad=0.20', fc='white', ec='#cbd5e1', lw=0.5))

    # ── Panel (c): tau_cd sensitivity ──────────────────────────────────────────
    label_panel(ax_c, 'c', x=-0.16, y=1.05, fontsize=8.5, fontweight='bold')
    ax_c.grid(True, ls=':', lw=0.5, color='#e2e8f0', alpha=0.8, zorder=0)
    
    taucd_vals = df_taucd['tau_cd_Pa'].values
    scour_taucd = df_taucd['final_scour_mm'].values
    
    ax_c.plot(taucd_vals, scour_taucd, color=C[0], marker='o', ms=5.0, lw=1.5, ls='-', zorder=3)
    ax_c.set_xlabel(r'$\tau_{\mathrm{cd}}$ [Pa]', fontsize=8.5)
    ax_c.set_ylabel(r'Scour depth $S$ [mm]', fontsize=8.5, labelpad=3)
    ax_c.tick_params(axis='both', labelsize=7.5)
    ax_c.set_xlim(0.0, 0.22)
    ax_c.set_ylim(15, 30)
    ax_c.xaxis.set_major_locator(MultipleLocator(0.05))
    ax_c.yaxis.set_major_locator(MultipleLocator(5))
    
    # Text box for tau_b >> tau_cd
    ax_c.text(0.50, 0.35, r'$\tau_{\mathrm{b}} \approx 22\ \mathrm{Pa} \gg \tau_{\mathrm{cd}}$' + '\n' +
              r'Krone deposition inactive' + '\n' + r'in energetic scour pit ($D=0$)',
              transform=ax_c.transAxes, fontsize=7.0, ha='center', va='center', zorder=5,
              bbox=dict(boxstyle='round,pad=0.25', fc='white', ec='#cbd5e1', lw=0.6))

    savefig_pub(fig, OUT_FIG)
    plt.close(fig)


if __name__ == '__main__':
    print(f"Generating Fig. 8 with custom-balanced inter-panel gaps...")
    plot_fig8()
    print("Fig. 8 successfully generated.")
