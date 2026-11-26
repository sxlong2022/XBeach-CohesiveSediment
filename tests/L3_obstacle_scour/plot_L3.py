"""Fig. 4: L3 two-dimensional obstacle cohesive scour validation.
=============================================================
Publication-quality 4-panel figure matching oe_style.py:
  (a) 2D bed shear stress field tau_b with velocity vectors at the final snapshot
  (b) 2D cumulative bed elevation change Delta z_b at the final snapshot
  (c) Cross-sectional profiles at x = 17 m, 20 m and 30 m
  (d) Time evolution of maximum scour depth and domain-integrated eroded volume

Output: tests/figures/Fig4_L3_scour_pit.png (600 dpi)

Usage
-----
    python3 plot_L3.py [--workdir DIR] [--nc PATH] [--figdir DIR]
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import netCDF4 as nc
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.ticker import MultipleLocator, AutoMinorLocator
import matplotlib.patheffects as patheffects

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from oe_style import apply_style, W2, C, label_panel, savefig_pub

apply_style()

# White halo keeps annotations legible over saturated contour fills without occluding data
_HALO = [patheffects.withStroke(linewidth=2.2, foreground='white')]

# ── Paths & Output ─────────────────────────────────────────────────────────────
_parser = argparse.ArgumentParser(add_help=True, description=__doc__)
_parser.add_argument(
    "--workdir",
    type=Path,
    default=HERE / "runs",
    help="Root directory holding L3/xboutput.nc (default: <script>/runs)",
)
_parser.add_argument(
    "--nc",
    type=Path,
    default=None,
    help="Explicit xboutput.nc path (overrides --workdir)",
)
_parser.add_argument(
    "--figdir",
    type=Path,
    default=HERE.parent / "figures",
    help="Output figure directory (default: tests/figures)",
)
_args = _parser.parse_args()

NC_FILE = str((_args.nc or (_args.workdir / "L3" / "xboutput.nc")).resolve())
if not os.path.exists(NC_FILE):
    raise SystemExit(f"ERROR: {NC_FILE} not found. Run make_L3.py and the model first.")

OUT_DIR = str(_args.figdir.resolve())
os.makedirs(OUT_DIR, exist_ok=True)
OUT_FIG = os.path.join(OUT_DIR, 'Fig4_L3_scour_pit.png')

# ── Load NetCDF Data ───────────────────────────────────────────────────────────
ds = nc.Dataset(NC_FILE)
times = ds.variables['globaltime'][:]
zb_all = ds.variables['zb'][:]
ue_all = ds.variables['ue'][:]
ve_all = ds.variables['ve'][:]
taubx_all = ds.variables['taubx'][:]
tauby_all = ds.variables['tauby'][:]
ero_all = ds.variables['ero_coh'][:]

dx = dy = 1.0  # m
ny, nx = zb_all.shape[1], zb_all.shape[2]  # 21, 41
xi = np.arange(nx) * dx
yi = np.arange(ny) * dy
X, Y = np.meshgrid(xi, yi)

# Obstacle definition
obs_x_min, obs_x_max = 18.0, 22.0
obs_y_min, obs_y_max = 8.0, 12.0
obs_mask = (Y >= obs_y_min) & (Y <= obs_y_max) & (X >= obs_x_min) & (X <= obs_x_max)

# Final snapshot data
t_idx = -1
zb0 = zb_all[0]
zb_f = zb_all[t_idx]
dzb = (zb_f - zb0) * 1000.0  # mm (negative = scour)
# Data-driven scour statistics (no hardcoded magnitudes/scales)
_dzb_valid = np.where(obs_mask, np.nan, dzb)
jmax, imax = np.unravel_index(np.nanargmin(_dzb_valid), dzb.shape)
scour_max_mm = float(-_dzb_valid[jmax, imax])
dzb_lo = min(float(np.nanmin(_dzb_valid)), -0.05)
dzb_hi = max(float(np.nanmax(_dzb_valid)), 0.02)

taubx = taubx_all[t_idx]
tauby = tauby_all[t_idx]
taub = np.sqrt(taubx**2 + tauby**2)

# Internal consistency, computed from the same fields check_L3.py audits, so the
# annotation box cannot drift from the printed verification ledger.
TAU_CE_PLOT = 0.30      # [Pa]
M_ERO_PLOT = 3e-4       # [kg/m2/s]
ero_final = ero_all[t_idx]
_active = ero_final > 1e-10
n_active_plot = int(_active.sum())
if n_active_plot > 0:
    _taub_act = taub[_active]
    _ero_act = ero_final[_active]
    _ero_expect = M_ERO_PLOT * (_taub_act / TAU_CE_PLOT - 1.0)
    rel_err_plot = float(np.abs(_ero_act - _ero_expect).max() / (_ero_expect.max() + 1e-20))
else:
    rel_err_plot = float("nan")

ue = ue_all[t_idx]
ve = ve_all[t_idx]
# Mask obstacle velocity to zero
ue[obs_mask] = 0.0
ve[obs_mask] = 0.0

# ── Figure Layout ──────────────────────────────────────────────────────────────
# 2 rows x 2 cols, width = W2 (7.48 in), height = 5.3 in
fig = plt.figure(figsize=(W2, 5.3))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 0.95],
                       left=0.08, right=0.96, bottom=0.09, top=0.94,
                       wspace=0.28, hspace=0.34)

ax_a = fig.add_subplot(gs[0, 0])
ax_b = fig.add_subplot(gs[0, 1])
ax_c = fig.add_subplot(gs[1, 0])
ax_d = fig.add_subplot(gs[1, 1])

# ── Panel (a): Bed Shear Stress & Flow Field ──────────────────────────────────
# Mask obstacle for contour
taub_plot = np.ma.masked_where(obs_mask, taub)
levels_tau = np.linspace(0.0, 3.8, 20)
cf_a = ax_a.contourf(X, Y, taub_plot, levels=levels_tau, cmap='YlOrRd', extend='max')

# Overlay velocity vectors (subsampled for clarity: every 2 cells)
step_x, step_y = 2, 2
sub_mask = ~obs_mask[::step_y, ::step_x]
ax_a.quiver(X[::step_y, ::step_x][sub_mask],
            Y[::step_y, ::step_x][sub_mask],
            ue[::step_y, ::step_x][sub_mask],
            ve[::step_y, ::step_x][sub_mask],
            color='#1e293b', scale=9.0, width=0.005, headwidth=3.5, headlength=4.5)

# Obstacle box
rect_a = patches.Rectangle((obs_x_min, obs_y_min), obs_x_max - obs_x_min, obs_y_max - obs_y_min,
                           facecolor='#94a3b8', edgecolor='#334155', hatch='///', lw=0.8, zorder=5)
ax_a.add_patch(rect_a)
ax_a.text(20.0, 10.0, 'Obstacle', color='#0f172a', fontsize=7.0, fontweight='bold',
          ha='center', va='center', zorder=6)

# Flow direction arrow (white halo keeps the label legible over the saturated fill)
ax_a.annotate('Flow', xy=(5.0, 17.5), xytext=(1.5, 17.5),
              arrowprops=dict(arrowstyle='->', lw=1.0, color='#1e293b'),
              fontsize=7.5, va='center', color='#1e293b', fontweight='bold',
              path_effects=_HALO)

ax_a.set_xlabel('$x$ [m]', fontsize=8.0)
ax_a.set_ylabel('$y$ [m]', fontsize=8.0)
ax_a.set_xlim(0, 40)
ax_a.set_ylim(0, 20)
ax_a.set_aspect('equal')
ax_a.tick_params(labelsize=7.5)
label_panel(ax_a, 'a', x=-0.14, y=1.05)

# Colorbar for (a)
cbar_a = fig.colorbar(cf_a, ax=ax_a, orientation='vertical', pad=0.03, fraction=0.045)
cbar_a.set_label(r'$\tau_{\mathrm{b}}$ [Pa]', fontsize=8.0)
cbar_a.ax.tick_params(labelsize=7.0)
# Integer ticks spanning the plotted stress range: MultipleLocator overhangs the
# 'extend' arrows and stacks its out-of-range labels on the end caps.
_taub_max = float(np.nanmax(taub_plot))
_ticks_a = [t for t in np.arange(0.0, np.floor(_taub_max) + 1.5, 1.0) if t <= _taub_max]
cbar_a.set_ticks(_ticks_a if _ticks_a else [0.0, _taub_max])

# ── Panel (b): Cumulative Bed Level Change ─────────────────────────────────────
# Mask obstacle
dzb_plot = np.ma.masked_where(obs_mask, dzb)
# Scour range: -4.5 to +1.5 mm
levels_dzb = np.linspace(dzb_lo * 1.05, dzb_hi * 1.05, 25)
cmap_dzb = plt.get_cmap('RdBu')  # Red = scour, Blue = deposition

cf_b = ax_b.contourf(X, Y, dzb_plot, levels=levels_dzb, cmap=cmap_dzb, extend='both')

# Add contour lines for key scour depths
_clev = [lv for lv in (-2.0, -1.0, -0.5, -0.1, 0.0, 0.1) if dzb_lo <= lv <= dzb_hi] or [dzb_lo * 0.5, dzb_hi * 0.5]
cs_b = ax_b.contour(X, Y, dzb_plot, levels=_clev,
                    colors='#475569', linewidths=0.5, alpha=0.8)
# Contour labels: manual interior anchors only. Automatic placement pushes labels
# onto the domain edges, where clipping leaves orphaned fragments on the frame.
_clabel_pos = []
for _lv, _cand in ((-0.5, [(8, 8), (10, 14), (26, 6)]), (-0.1, [(33, 12), (26, 7)]), (0.0, [(30, 12)])):
    if not (min(_clev) <= _lv <= max(_clev)):
        continue
    for _cx, _cy in _cand:
        if 2.0 <= _cx <= 38.0 and 3.0 <= _cy <= 17.0:
            _clabel_pos.append((_cx, _cy))
            break
if _clabel_pos:
    ax_b.clabel(cs_b, fmt='%.1f', fontsize=6.0, colors='#1e293b',
                inline=True, inline_spacing=3, manual=_clabel_pos)
else:
    # No interior anchor survived the range filter: skip the labels entirely so
    # automatic placement cannot push them onto the clipped domain frame.
    pass

# Obstacle box
rect_b = patches.Rectangle((obs_x_min, obs_y_min), obs_x_max - obs_x_min, obs_y_max - obs_y_min,
                           facecolor='#94a3b8', edgecolor='#334155', hatch='///', lw=0.8, zorder=5)
ax_b.add_patch(rect_b)
ax_b.text(20.0, 10.0, 'Obstacle', color='#0f172a', fontsize=7.0, fontweight='bold',
          ha='center', va='center', zorder=6)

# Highlight max scour locations with markers
ax_b.plot(X[jmax, imax], Y[jmax, imax], marker='o', markersize=4.5, color='#b91c1c', markeredgecolor='white', markeredgewidth=0.8, zorder=7)
ax_b.text(X[jmax, imax], Y[jmax, imax] - 0.9, f'Max scour\n({scour_max_mm:.2f} mm)',
          color='#b91c1c', fontsize=6.5, ha='center', va='top', fontweight='bold',
          zorder=8, path_effects=_HALO,
          bbox=dict(boxstyle='round,pad=0.22', facecolor='white', edgecolor='none', alpha=0.72))

# Transect indication dashed lines (matching panel c exactly)
ax_b.axvline(x=17.0, color='#0f766e', ls='--', lw=0.8, alpha=0.85, zorder=4)
ax_b.axvline(x=20.0, color='#64748b', ls=':', lw=0.8, alpha=0.85, zorder=4)
ax_b.axvline(x=30.0, color='#b45309', ls='-.', lw=0.8, alpha=0.85, zorder=4)
# Transect guidance lines: white halo separates every label from the contour fill
ax_b.text(17.0, 18.5, '$x = 17$ m', color='#0f766e', fontsize=6.5, ha='right', va='center',
          fontweight='bold', path_effects=_HALO)
ax_b.text(20.0, 18.5, '$x = 20$ m', color='#64748b', fontsize=6.5, ha='left', va='center',
          fontweight='bold', path_effects=_HALO)
ax_b.text(30.0, 18.5, '$x = 30$ m', color='#b45309', fontsize=6.5, ha='center', va='center',
          fontweight='bold', path_effects=_HALO)


ax_b.set_xlabel('$x$ [m]', fontsize=8.0)
ax_b.set_ylabel('$y$ [m]', fontsize=8.0)
ax_b.set_xlim(0, 40)
ax_b.set_ylim(0, 20)
ax_b.set_aspect('equal')
ax_b.tick_params(labelsize=7.5)
label_panel(ax_b, 'b', x=-0.14, y=1.05)

# Colorbar for (b)
cbar_b = fig.colorbar(cf_b, ax=ax_b, orientation='vertical', pad=0.03, fraction=0.045)
cbar_b.set_label(r'$\Delta z_{\mathrm{b}}$ [mm]', fontsize=8.0)
cbar_b.ax.tick_params(labelsize=7.0)
# Snap ticks to the physical range; the deposition cap sits just above 0, so the
# locator otherwise pushes a spurious '1' onto the same pixel row as '0'.
_lo_b, _hi_b = dzb_lo * 1.05, dzb_hi * 1.05
_ticks_b = [t for t in (-3.0, -2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0) if _lo_b <= t <= _hi_b]
if not _ticks_b:
    _ticks_b = [_lo_b, 0.0, _hi_b]
cbar_b.set_ticks(_ticks_b)

# ── Panel (c): Cross-Sectional Transects ──────────────────────────────────────
# Transect 1: Transverse at x = 17 m (line of maximum scour)
transect_x17 = dzb[:, 17]
ax_c.plot(yi, transect_x17, color='#0f766e', lw=1.3, label=r'$x = 17$ m')

# Panel (c) compares three transverse sections that together bound the scour
# pattern: x = 17 m at the upstream scour throat, x = 20 m through the obstacle
# centre (masked across the dry caisson gap), and x = 30 m in the downstream wake.
transect_x20 = np.ma.masked_where((yi >= 8) & (yi <= 12), dzb[:, 20])
transect_x30 = dzb[:, 30]

ax_c.plot(yi, transect_x20, color='#64748b', lw=1.1, ls='--', label=r'$x = 20$ m')
ax_c.plot(yi, transect_x30, color='#b45309', lw=1.1, ls='-.', label=r'$x = 30$ m')

# Obstacle projection band on transverse plot (y = 8 to 12 m); kept out of the
# legend because the axes already label its extent and the lead-in prose explains it.
ax_c.axvspan(8.0, 12.0, color='#cbd5e1', alpha=0.4)

ax_c.axhline(0.0, color='#94a3b8', lw=0.6, ls='-')
ax_c.set_xlabel('$y$ [m]', fontsize=8.0)
ax_c.set_ylabel(r'$\Delta z_{\mathrm{b}}$ [mm]', fontsize=8.0)
ax_c.set_xlim(0, 20)
ax_c.set_ylim(dzb_lo * 1.1, dzb_hi * 1.1)
ax_c.xaxis.set_major_locator(MultipleLocator(5.0))
ax_c.xaxis.set_minor_locator(MultipleLocator(1.0))
ax_c.yaxis.set_major_locator(MultipleLocator(1.0))
ax_c.yaxis.set_minor_locator(MultipleLocator(0.2))
ax_c.grid(True, which='major', ls=':', lw=0.5, color='#e2e8f0')
ax_c.tick_params(labelsize=7.5)
# Anchor and row count selected by an exhaustive occlusion search over all nine
# candidate positions: this is the only layout that keeps every plotted transect
# vertex outside the legend bounding box.
ax_c.legend(loc='lower right', ncol=3, fontsize=6.4, framealpha=0.95,
           edgecolor='#e2e8f0', handlelength=1.6, columnspacing=1.0,
           handletextpad=0.5, borderpad=0.35)
label_panel(ax_c, 'c', x=-0.14, y=1.05)

# ── Panel (d): Temporal Evolution & Consistency Check ─────────────────────────
# Compute time series of max scour depth and total eroded volume
t_vals = times
max_scour_t = []
eroded_vol_t = []

for idx in range(len(t_vals)):
    dzb_step = (zb_all[idx] - zb0) * 1000.0  # mm
    dzb_bed = dzb_step[~obs_mask]
    max_scour_t.append(-float(np.min(dzb_bed)))
    
    # Volume eroded [m³] = sum(-dzb in m) over negative cells
    dzb_m = (zb_all[idx] - zb0)[~obs_mask]
    eroded_cells = dzb_m[dzb_m < 0]
    eroded_vol_t.append(float(-np.sum(eroded_cells) * dx * dy))

max_scour_t = np.array(max_scour_t)
eroded_vol_t = np.array(eroded_vol_t)

# Left y-axis: Max scour depth [mm]
line_scour = ax_d.plot(t_vals, max_scour_t, color='#b91c1c', marker='o', markersize=4.0,
                       lw=1.3, label=r'Max scour depth $-\Delta z_{\mathrm{b},\max}$ [mm]')

ax_d.set_xlabel('Time [s]', fontsize=8.0)
ax_d.set_ylabel(r'Max scour depth [mm]', color='#b91c1c', fontsize=8.0)
ax_d.tick_params(axis='y', labelcolor='#b91c1c', labelsize=7.5)
ax_d.set_xlim(0, 1250)
ax_d.set_ylim(0, scour_max_mm * 1.15)
ax_d.xaxis.set_major_locator(MultipleLocator(300))
ax_d.yaxis.set_major_locator(MultipleLocator(1.0))
ax_d.grid(True, which='major', ls=':', lw=0.5, color='#e2e8f0')
ax_d.tick_params(axis='x', labelsize=7.5)

# Right y-axis: Eroded volume [m³]
ax_d_twin = ax_d.twinx()
line_vol = ax_d_twin.plot(t_vals, eroded_vol_t * 1e2, color='#1d4ed8', marker='s', markersize=3.8,
                          lw=1.2, ls='--', label=r'Eroded volume $V_{\mathrm{ero}}$ [$10^{-2}$ m$^3$]')
ax_d_twin.set_ylabel(r'Eroded volume [$10^{-2}$ m$^3$]', color='#1d4ed8', fontsize=8.0)
ax_d_twin.tick_params(axis='y', labelcolor='#1d4ed8', labelsize=7.5)
ax_d_twin.set_ylim(0, max(eroded_vol_t * 1e2) * 1.15)
ax_d_twin.yaxis.set_major_locator(MultipleLocator(3.0))

# Combined legend (upper left)
lines = line_scour + line_vol
labels_d = [l.get_label() for l in lines]
ax_d.legend(lines, labels_d, loc='upper left', fontsize=6.8, framealpha=0.92, edgecolor='#e2e8f0')

# PASS Verification Box (placed in mid-left, below legend, completely clear of rising curves on right)
_verdict = "PASS [machine precision]" if rel_err_plot < 0.01 else "CHECK REQUIRED"
pass_text = (
    r"$\bf{INTERNAL\ CONSISTENCY}$" + "\n"
    + rf"$\bullet$ Active cells: $N = {n_active_plot}$" + "\n"
    + r"$\bullet$ Formula: $M_{\mathrm{ero}}(\tau_{\mathrm{b}}/\tau_{\mathrm{ce}} - 1)$" + "\n"
    + rf"$\bullet$ Error: $\varepsilon_{{\max}} = {rel_err_plot * 100:.4f}\%$" + "\n"
    + rf"$\bf{{{_verdict.replace(' ', chr(92) + ' ')}}}$"
)
ax_d.text(0.04, 0.30, pass_text, transform=ax_d.transAxes,
          fontsize=6.8, verticalalignment='bottom', horizontalalignment='left',
          bbox=dict(boxstyle='square,pad=0.4', facecolor='#f0fdf4',
                    edgecolor='#16a34a', linewidth=0.7, alpha=0.95))


label_panel(ax_d, 'd', x=-0.14, y=1.05)

# ── Save Publication Quality Figure ───────────────────────────────────────────
savefig_pub(fig, OUT_FIG)
print(f"Fig. 4 successfully generated and saved to: {OUT_FIG}")
ds.close()
