"""
plot_L4_figures.py — Publication figures for Section 4.4 (L4 Offshore Foundation Scour)
=======================================================================================
Generates:
  - Fig5_L4_foundation_scour.png: L4a baseline 4-panel caisson scour characterization
  - Fig6_L4ab_wave_current_comparison.png: L4a vs L4b wave-current comparison (3-panel)
  - Fig7_P1_old_vs_new_comparison.png: Non-cohesive vs cohesive vs wave comparison (4-panel)

Author: XBeach Research Team
Style: Ocean Engineering (Elsevier) via oe_style.py (600 dpi)
"""

import os
import sys
import numpy as np
import netCDF4 as nc
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.ticker import MultipleLocator, AutoMinorLocator

# Import oe_style from parent directory
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from oe_style import apply_style, W1, W2, C, label_panel, savefig_pub

apply_style()

BASE_DIR = os.path.dirname(__file__)
FIG_DIR = os.path.join(BASE_DIR, '..', 'figures')
os.makedirs(FIG_DIR, exist_ok=True)

L4A_NC = os.path.join(BASE_DIR, 'L4a_tide', 'xboutput.nc')
L4B_NC = os.path.join(BASE_DIR, 'L4b_wave', 'xboutput.nc')
L4NC_NC = os.path.join(BASE_DIR, 'L4_noncohesive', 'xboutput.nc')


def load_dataset(path):
    ds = nc.Dataset(path)
    data = {
        'x': ds.variables['globalx'][0, :],
        'y': ds.variables['globaly'][:, 0],
        't': ds.variables['globaltime'][:],
        'zb': ds.variables['zb'][:],
        'taubx': ds.variables['taubx'][:],
    }
    if 'tauby' in ds.variables:
        data['tauby'] = ds.variables['tauby'][:]
        data['taub'] = np.sqrt(data['taubx']**2 + data['tauby']**2)
    else:
        data['taub'] = np.abs(data['taubx'])
    ds.close()
    return data


d_l4a = load_dataset(L4A_NC)
d_l4b = load_dataset(L4B_NC)
d_l4nc = load_dataset(L4NC_NC)

print("Loaded all 3 datasets successfully.")


# ==============================================================================
# Fig. 5: L4a Baseline Gravity-Base Foundation Scour (4-Panel)
# ==============================================================================
def plot_fig5():
    out_path = os.path.join(FIG_DIR, 'Fig5_L4_foundation_scour.png')
    fig, axes = plt.subplots(2, 2, figsize=(W2, 5.2))
    plt.subplots_adjust(wspace=0.28, hspace=0.35)

    x = d_l4a['x']
    y = d_l4a['y']
    t = d_l4a['t']
    zb = d_l4a['zb']
    taub = d_l4a['taub']

    dz_final = (zb[-1] - zb[0]) * 1000.0  # mm, negative = erosion
    # For display: plot bed level change with erosion as negative or scour depth as positive
    # Standard: Delta z_b [mm], negative is erosion
    tau_peak = taub.max(axis=0)

    # Caisson dimensions: x in [90, 110], y in [15, 25]
    # (a) Final bed elevation change map Delta z_b [mm]
    ax = axes[0, 0]
    label_panel(ax, 'a')
    # Focus on x in [60, 140], y in [5, 35]
    im_a = ax.pcolormesh(x, y, dz_final, cmap='RdBu_r', vmin=-1.0, vmax=1.0, shading='auto')
    rect_a = mpatches.Rectangle((90, 15), 20, 10, lw=1.0, edgecolor='#222222',
                                facecolor='#888888', alpha=0.85, hatch='///', zorder=5)
    ax.add_patch(rect_a)
    # Mark maximum scour points along leading edge
    ax.plot([90, 90], [15, 25], color=C[1], lw=1.5, ls='-', zorder=6)
    ax.scatter([90], [20], color=C[1], marker='o', s=18, edgecolors='k', lw=0.5, zorder=7)
    
    cb_a = plt.colorbar(im_a, ax=ax, pad=0.03, aspect=20)
    cb_a.set_label(r'$\Delta z_{\mathrm{b}}$ [mm]')
    ax.set_xlim(60, 140)
    ax.set_ylim(5, 35)
    ax.set_xlabel('$x$ [m]')
    ax.set_ylabel('$y$ [m]')
    ax.xaxis.set_major_locator(MultipleLocator(20))
    ax.yaxis.set_major_locator(MultipleLocator(10))

    # (b) Peak bed shear stress map tau_b [Pa]
    ax = axes[0, 1]
    label_panel(ax, 'b')
    im_b = ax.pcolormesh(x, y, tau_peak, cmap='YlOrRd', vmin=0.0, vmax=0.70, shading='auto')
    rect_b = mpatches.Rectangle((90, 15), 20, 10, lw=1.0, edgecolor='#222222',
                                facecolor='#888888', alpha=0.85, hatch='///', zorder=5)
    ax.add_patch(rect_b)
    # Contour line for tau_ce = 0.30 Pa
    cs = ax.contour(x, y, tau_peak, levels=[0.30], colors=['#000080'], linewidths=[1.0], linestyles=['--'], zorder=6)
    cb_b = plt.colorbar(im_b, ax=ax, pad=0.03, aspect=20)
    cb_b.set_label(r'$\tau_{\mathrm{b},\max}$ [Pa]')
    ax.set_xlim(60, 140)
    ax.set_ylim(5, 35)
    ax.set_xlabel('$x$ [m]')
    ax.set_ylabel('$y$ [m]')
    ax.xaxis.set_major_locator(MultipleLocator(20))
    ax.yaxis.set_major_locator(MultipleLocator(10))
    # Legend for contour line
    h_tauce, _ = cs.legend_elements()
    ax.legend([h_tauce[0]], [r'$\tau_{\mathrm{ce}} = 0.30$ Pa'], loc='upper right', framealpha=0.9, fontsize=6.5)

    # (c) Scour time series at diagnostic probe points
    ax = axes[1, 0]
    label_panel(ax, 'c')
    # Probes: leading center (90, 20), leading corner (90, 15), lateral flank (100, 12), wake (115, 20)
    probes = [
        ('Leading edge (90, 20) m', 20, 90, C[1], '-'),
        ('Leading corner (90, 15) m', 15, 90, C[3], '--'),
        ('Lateral flank (100, 12) m', 12, 100, C[0], '-.'),
        ('Leeward wake (115, 20) m', 20, 115, C[2], ':'),
    ]
    t_hr = t * 50.0 / 3600.0  # morphological time in hours (morfac=50)
    for plabel, iy_p, ix_p, pcol, pls in probes:
        scour_p = (zb[:, iy_p, ix_p] - zb[0, iy_p, ix_p]) * 1000.0
        ax.plot(t_hr, scour_p, label=plabel, color=pcol, ls=pls, lw=1.2)
    ax.axhline(0, color='gray', lw=0.6, ls=':')
    ax.set_xlabel('Morphological time [hr]')
    ax.set_ylabel(r'$\Delta z_{\mathrm{b}}$ [mm]')
    ax.set_xlim(0, 50)
    ax.set_ylim(-1.0, 0.1)
    ax.legend(loc='lower left', framealpha=0.9, fontsize=6.5)
    ax.xaxis.set_major_locator(MultipleLocator(10))
    ax.yaxis.set_major_locator(MultipleLocator(0.2))

    # (d) Bed shear stress evolution
    ax = axes[1, 1]
    label_panel(ax, 'd')
    tau_lead_center = taub[:, 20, 90]
    tau_lead_corner = taub[:, 15, 90]
    tau_domain_mean = taub.mean(axis=(1, 2))
    ax.plot(t_hr, tau_lead_center, color=C[1], lw=1.2, ls='-', label='Leading edge (90, 20) m')
    ax.plot(t_hr, tau_lead_corner, color=C[3], lw=1.2, ls='--', label='Leading corner (90, 15) m')
    ax.plot(t_hr, tau_domain_mean, color=C[0], lw=1.2, ls='-.', label='Domain mean')
    ax.axhline(0.30, color='#000080', ls=':', lw=1.0, label=r'$\tau_{\mathrm{ce}} = 0.30$ Pa')
    ax.set_xlabel('Morphological time [hr]')
    ax.set_ylabel(r'$\tau_{\mathrm{b}}$ [Pa]')
    ax.set_xlim(0, 50)
    ax.set_ylim(0, 0.75)
    ax.legend(loc='upper right', framealpha=0.9, fontsize=6.5)
    ax.xaxis.set_major_locator(MultipleLocator(10))
    ax.yaxis.set_major_locator(MultipleLocator(0.2))

    savefig_pub(fig, out_path)
    plt.close(fig)


# ==============================================================================
# Fig. 6: L4a vs L4b Wave-Current Comparison (3-Panel)
# ==============================================================================
def plot_fig6():
    out_path = os.path.join(FIG_DIR, 'Fig6_L4ab_wave_current_comparison.png')
    fig, axes = plt.subplots(1, 3, figsize=(W2, 2.5))
    plt.subplots_adjust(wspace=0.32, bottom=0.20, top=0.88)

    t_hr = d_l4a['t'] * 50.0 / 3600.0  # hr
    # Caisson center at y=20, leading edge at x=90
    iy_mid = 20
    ix_lead = 90

    # (a) Bed shear stress time series at leading edge (90, 20) m
    ax = axes[0]
    label_panel(ax, 'a')
    ax.plot(t_hr, d_l4a['taub'][:, iy_mid, ix_lead], color=C[0], ls='-', lw=1.2, label='L4a (Tide only)')
    ax.plot(t_hr, d_l4b['taub'][:, iy_mid, ix_lead], color=C[1], ls='--', lw=1.2, label='L4b (Wave+current)')
    ax.axhline(0.30, color='gray', ls=':', lw=0.8, label=r'$\tau_{\mathrm{ce}} = 0.30$ Pa')
    ax.set_xlabel('Morphological time [hr]')
    ax.set_ylabel(r'$\tau_{\mathrm{b}}$ [Pa]')
    ax.set_xlim(0, 50)
    ax.set_ylim(0, 2.0)
    ax.legend(loc='upper left', framealpha=0.9, fontsize=6.5)
    ax.xaxis.set_major_locator(MultipleLocator(10))
    ax.yaxis.set_major_locator(MultipleLocator(0.5))

    # (b) Final bed change Delta z_b profile along y = 20 m across x in [70, 130] m
    ax = axes[1]
    label_panel(ax, 'b')
    x = d_l4a['x']
    dz_l4a_xs = (d_l4a['zb'][-1, iy_mid, :] - d_l4a['zb'][0, iy_mid, :]) * 1000.0
    dz_l4b_xs = (d_l4b['zb'][-1, iy_mid, :] - d_l4b['zb'][0, iy_mid, :]) * 1000.0
    ax.plot(x, dz_l4a_xs, color=C[0], ls='-', lw=1.2, label='L4a (Tide only)')
    ax.plot(x, dz_l4b_xs, color=C[1], ls='--', lw=1.2, label='L4b (Wave+current)')
    ax.axhline(0, color='gray', ls=':', lw=0.6)
    ax.axvspan(90, 110, color='#888888', alpha=0.35, hatch='///', label='Caisson')
    ax.set_xlabel('$x$ [m]')
    ax.set_ylabel(r'$\Delta z_{\mathrm{b}}$ [mm]')
    ax.set_xlim(70, 130)
    ax.set_ylim(-1.5, 0.2)
    ax.legend(loc='lower left', framealpha=0.9, fontsize=6.5)
    ax.xaxis.set_major_locator(MultipleLocator(15))
    ax.yaxis.set_major_locator(MultipleLocator(0.5))

    # (c) Longitudinal bed shear stress profile along y = 20 m at t = 3600 s
    ax = axes[2]
    label_panel(ax, 'c')
    tau_l4a_xs = d_l4a['taub'][-1, iy_mid, :]
    tau_l4b_xs = d_l4b['taub'][-1, iy_mid, :]
    ax.plot(x, tau_l4a_xs, color=C[0], ls='-', lw=1.2, label='L4a (Tide only)')
    ax.plot(x, tau_l4b_xs, color=C[1], ls='--', lw=1.2, label='L4b (Wave+current)')
    ax.axhline(0.30, color='gray', ls=':', lw=0.8, label=r'$\tau_{\mathrm{ce}} = 0.30$ Pa')
    ax.axvspan(90, 110, color='#888888', alpha=0.35, hatch='///', label='Caisson')
    ax.set_xlabel('$x$ [m]')
    ax.set_ylabel(r'$\tau_{\mathrm{b}}$ [Pa]')
    ax.set_xlim(70, 130)
    ax.set_ylim(0, 2.0)
    ax.legend(loc='upper left', framealpha=0.9, fontsize=6.5)
    ax.xaxis.set_major_locator(MultipleLocator(15))
    ax.yaxis.set_major_locator(MultipleLocator(0.5))

    savefig_pub(fig, out_path)
    plt.close(fig)


# ==============================================================================
# Fig. 7: Old vs New Model Comparison (4-Panel)
# ==============================================================================
def plot_fig7():
    out_path = os.path.join(FIG_DIR, 'Fig7_P1_old_vs_new_comparison.png')
    fig, axes = plt.subplots(2, 2, figsize=(W2, 4.8))
    plt.subplots_adjust(wspace=0.28, hspace=0.35)

    x = d_l4a['x']
    t_hr = d_l4a['t'] * 50.0 / 3600.0  # hr
    iy_mid = 20
    ix_lead = 90

    # Data series for 3 models
    cases = [
        ('Non-cohesive (original)', d_l4nc, C[2], '-'),
        ('Cohesive L4a (tide only)', d_l4a, C[0], '-'),
        ('Cohesive L4b (wave+current)', d_l4b, C[1], '--'),
    ]

    # (a) Scour depth time series at leading edge (90, 20) m
    ax = axes[0, 0]
    label_panel(ax, 'a')
    for clabel, cdata, ccol, cls in cases:
        scour_ts = (cdata['zb'][:, iy_mid, ix_lead] - cdata['zb'][0, iy_mid, ix_lead]) * 1000.0
        ax.plot(t_hr, scour_ts, label=clabel, color=ccol, ls=cls, lw=1.2)
    ax.axhline(0, color='gray', ls=':', lw=0.6)
    ax.set_xlabel('Morphological time [hr]')
    ax.set_ylabel(r'$\Delta z_{\mathrm{b}}$ [mm]')
    ax.set_xlim(0, 50)
    ax.set_ylim(-1.4, 0.1)
    ax.legend(loc='lower left', framealpha=0.9, fontsize=6.5)
    ax.xaxis.set_major_locator(MultipleLocator(10))
    ax.yaxis.set_major_locator(MultipleLocator(0.4))

    # (b) Final bed change profile along centerline y = 20 m
    ax = axes[0, 1]
    label_panel(ax, 'b')
    for clabel, cdata, ccol, cls in cases:
        dz_xs = (cdata['zb'][-1, iy_mid, :] - cdata['zb'][0, iy_mid, :]) * 1000.0
        ax.plot(x, dz_xs, label=clabel, color=ccol, ls=cls, lw=1.2)
    ax.axhline(0, color='gray', ls=':', lw=0.6)
    ax.axvspan(90, 110, color='#888888', alpha=0.35, hatch='///', label='Caisson')
    ax.set_xlabel('$x$ [m]')
    ax.set_ylabel(r'$\Delta z_{\mathrm{b}}$ [mm]')
    ax.set_xlim(70, 130)
    ax.set_ylim(-1.5, 0.2)
    ax.legend(loc='lower left', framealpha=0.9, fontsize=6.5)
    ax.xaxis.set_major_locator(MultipleLocator(15))
    ax.yaxis.set_major_locator(MultipleLocator(0.5))

    # (c) Bed shear stress time series at leading edge
    ax = axes[1, 0]
    label_panel(ax, 'c')
# Under pure tide, non-cohesive and cohesive L4a experience identical hydrodynamic forcing.
# To ensure visual distinction where they overlap, Non-cohesive is plotted as a wider solid line
# and Cohesive L4a is plotted as a dotted line on top, showing both colors and exact coincidence.
    tau_nc = d_l4nc['taub'][:, iy_mid, ix_lead]
    tau_l4a = d_l4a['taub'][:, iy_mid, ix_lead]
    tau_l4b = d_l4b['taub'][:, iy_mid, ix_lead]
    ax.plot(t_hr, tau_nc, label='Non-cohesive (original)', color=C[2], ls='-', lw=2.4, alpha=0.85)
    ax.plot(t_hr, tau_l4a, label='Cohesive L4a (tide only)', color=C[0], ls=':', lw=1.8)
    ax.plot(t_hr, tau_l4b, label='Cohesive L4b (wave+current)', color=C[1], ls='--', lw=1.2)
    ax.axhline(0.30, color='gray', ls=':', lw=0.8, label=r'$\tau_{\mathrm{ce}} = 0.30$ Pa')
    ax.set_xlabel('Morphological time [hr]')
    ax.set_ylabel(r'$\tau_{\mathrm{b}}$ [Pa]')
    ax.set_xlim(0, 50)
    ax.set_ylim(0, 2.0)
    ax.legend(loc='upper left', framealpha=0.9, fontsize=6.5)
    ax.xaxis.set_major_locator(MultipleLocator(10))
    ax.yaxis.set_major_locator(MultipleLocator(0.5))

    # (d) Grouped summary bar chart: max scour & peak tau_b
    ax = axes[1, 1]
    label_panel(ax, 'd')
    bar_labels = ['Non-cohesive\n(Tide)', 'Cohesive L4a\n(Tide)', 'Cohesive L4b\n(Wave+Tide)']
    max_scour = [0.941, 0.828, 1.272]
    peak_taub = [0.639, 0.639, 1.849]

    x_idx = np.arange(len(bar_labels))
    bar_width = 0.35

    rects1 = ax.bar(x_idx - bar_width/2, max_scour, bar_width, label=r'Max scour depth [mm]',
                    color='#337ab7', edgecolor='k', lw=0.6)
    
    ax2 = ax.twinx()
    rects2 = ax2.bar(x_idx + bar_width/2, peak_taub, bar_width, label=r'Peak $\tau_{\mathrm{b}}$ [Pa]',
                     color='#f0ad4e', edgecolor='k', lw=0.6)

    ax.set_ylabel('Scour depth [mm]', color='#337ab7')
    ax2.set_ylabel(r'Peak $\tau_{\mathrm{b}}$ [Pa]', color='#b37400')
    ax.tick_params(axis='y', labelcolor='#337ab7')
    ax2.tick_params(axis='y', labelcolor='#b37400')
    ax.set_xticks(x_idx)
    ax.set_xticklabels(bar_labels)
    ax.set_ylim(0, 1.6)
    ax2.set_ylim(0, 2.2)

    # Add text labels on top of bars
    for rect in rects1:
        h = rect.get_height()
        ax.text(rect.get_x() + rect.get_width()/2., h + 0.03, f'{h:.2f}',
                ha='center', va='bottom', fontsize=6.5, color='#1e5799', fontweight='bold')
    for rect in rects2:
        h = rect.get_height()
        ax2.text(rect.get_x() + rect.get_width()/2., h + 0.04, f'{h:.2f}',
                 ha='center', va='bottom', fontsize=6.5, color='#b37400', fontweight='bold')

    savefig_pub(fig, out_path)
    plt.close(fig)


if __name__ == '__main__':
    print("Generating Fig. 5...")
    plot_fig5()
    print("Generating Fig. 6...")
    plot_fig6()
    print("Generating Fig. 7...")
    plot_fig7()
    print("All 3 figures successfully generated.")
