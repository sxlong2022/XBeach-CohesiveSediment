"""
plot_Fig1_flowchart.py — Publication-grade Fig. 1 for Paper 1 (Ocean Engineering)
================================================================================
Physical-numerical coupling and constitutive framework of cohesive sediment
in XBeach (Partheniades-Krone extension for deep soft clay).

Panel layout (W2 = 7.48 in, height ~4.7 in):
  (a) LEFT  — Physical coastal boundary-layer cross-section: free-surface
      wave z_s(x,t), velocity profile u(z), bed shear-stress vector
      tau_b = sqrt(taubx^2+tauby^2), initial bed z_b,0 vs scoured bed
      z_b(x,t), scour depth z = z_b,0 - z_b, consolidated clay strata,
      and an inset exponential strength profile tau_ce(z)=tau_ce,0 exp(beta z).
  (b) UPPER RIGHT — Continuous horizontal bed-shear-stress spectrum (tau_b)
      with four regimes delimited by vertical dashed thresholds:
        (1) Krone deposition        tau_b <  tau_cd
        (2) Non-transport window    tau_cd <= tau_b <= tau_ce
        (3) Partheniades erosion    tau_ce <  tau_b <  tau_mw
        (4) Mass erosion            tau_b >= tau_mw
  (c) LOWER RIGHT — Exner morphodynamic closure (Eq. 7) with D/E flux arrows
      and the dynamic negative-feedback loop back to the strength profile.
"""

import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.path import Path
from oe_style import apply_style, W2, label_panel, savefig_pub

apply_style()

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_FIG = os.path.join(HERE, 'figures', 'Fig1_code_flowchart.png')
os.makedirs(os.path.dirname(OUT_FIG), exist_ok=True)

# ── Palette ───────────────────────────────────────────────────────────────────
WATER_FILL   = '#eaf4fb'
WATER_EDGE   = '#2c7fb8'
WAVE_COL     = '#1f6fb2'
VEL_COL      = '#1d4ed8'
BED0_COL     = '#6b7280'
BEDCOL       = '#7c2d12'
STRESS_COL   = '#111827'
DEPO_FILL    = '#e8f1fd'; DEPO_EDGE = '#2563eb'; DEPO_TXT = '#1e40af'
WIND_FILL    = '#f4f6f8'; WIND_EDGE = '#94a3b8'; WIND_TXT = '#475569'
SURF_FILL    = '#fdf4e3'; SURF_EDGE = '#d97706'; SURF_TXT = '#b45309'
MASS_FILL    = '#fdecec'; MASS_EDGE = '#dc2626'; MASS_TXT = '#991b1b'
FEED_COL     = '#b45309'
CLAY_TOP     = '#ddc9ad'
CLAY_BOT     = '#a07d59'

fig = plt.figure(figsize=(W2, 4.70))

# axes: [left, bottom, width, height] in figure fraction
ax_a = fig.add_axes([0.035, 0.075, 0.435, 0.855])
ax_b = fig.add_axes([0.545, 0.420, 0.440, 0.510])
ax_c = fig.add_axes([0.545, 0.075, 0.440, 0.280])

for ax in (ax_a, ax_b, ax_c):
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xlim(0, 100); ax.set_ylim(0, 100)

# ══════════════════════════════════════════════════════════════════════════════
# PANEL (a) — PHYSICAL BOUNDARY-LAYER CROSS-SECTION
# ══════════════════════════════════════════════════════════════════════════════
# Coordinate convention inside panel (a), data units 0..100 both axes:
#   water surface  ~ y = 82
#   still-water    ~ y = 78
#   initial bed    ~ y = 46
#   clay column down to y = 4
label_panel(ax_a, 'a', x=-0.030, y=1.020)

Y_SWL   = 78.0     # still water level
Y_BED0  = 46.0     # initial bed level (z_b,0)
Y_DEEP  = 4.0      # bottom of drawn clay column
X_L, X_R = 2.0, 98.0

# ---- clay strata (drawn first, water/pit over-painted) -----------------------
def scour_profile(x):
    """Scour depression centred at x=60 (Gaussian) depth 15 units."""
    return -15.0 * np.exp(-((x - 60.0) / 17.0) ** 2)

xs = np.linspace(X_L, X_R, 400)
bed = Y_BED0 + scour_profile(xs)

strata_bounds = [Y_BED0, 35.0, 24.0, 13.0, Y_DEEP]
strata_cols   = ['#e3d2ba', '#d5bfa2', '#c5a988', '#b2916d']
for k in range(4):
    top = np.maximum(bed, strata_bounds[k]) if k == 0 else np.full_like(bed, strata_bounds[k])
    top = np.minimum(top, strata_bounds[k])
    bot = strata_bounds[k + 1]
    ax_a.fill_between(xs, bot, top, where=(top > bot), color=strata_cols[k],
                      lw=0, zorder=2)
    if k > 0:
        ax_a.plot([X_L, X_R], [strata_bounds[k]] * 2, color='#9a7f60',
                  lw=0.4, ls=(0, (4, 2)), zorder=2.5)

# thin consolidation-line marks to convey layered soft clay
for yy in np.linspace(Y_DEEP + 3, Y_BED0 - 2, 9):
    ax_a.plot([X_L + 1, X_R - 1], [yy, yy], color='#a8896c', lw=0.28,
              alpha=0.55, zorder=2.6)

# ---- water body --------------------------------------------------------------
wave_len = 62.0
def surface(x):
    return Y_SWL + 3.2 * np.sin(2 * np.pi * x / wave_len) \
                 + 1.1 * np.sin(2 * np.pi * x / (wave_len / 2.3) + 0.8)

xs_w = np.linspace(X_L, X_R, 400)
surf = surface(xs_w)
ax_a.fill_between(xs_w, bed, surf, color=WATER_FILL, zorder=1.0)
ax_a.plot(xs_w, surf, color=WAVE_COL, lw=1.15, zorder=6)

# wave propagation arrow along the crest
ax_a.annotate('', xy=(44, 86.4), xytext=(24, 86.4),
              arrowprops=dict(arrowstyle='-|>', color=WAVE_COL, lw=1.0,
                              mutation_scale=7), zorder=7)
ax_a.text(34, 88.0, r'Incident waves', fontsize=6.6, color=WAVE_COL,
          ha='center', va='bottom', fontstyle='italic')

# free-surface label placed inside upper-left water, bold-math
ax_a.text(30.0, 80.6, r'Free surface  $z_{\mathrm{s}}(x,t)$',
          fontsize=6.8, color=WAVE_COL, ha='left', va='bottom',
          fontweight='bold')
# ---- velocity profile u(z) --------------------------------------------------
X_VEL = 24.0                       # anchor line (vertical, no-slip)
z_top, z_bot = 66.0, 46.6
zet = np.linspace(z_bot, z_top, 60)
uN = ((zet - z_bot) / (z_top - z_bot)) ** (1.0 / 7.0)
UX = 17.0                          # horizontal length of the profile
xp = X_VEL + uN * UX
ax_a.plot([X_VEL, X_VEL], [z_bot - 1.0, z_top + 1.2], color='#94a3b8',
          lw=0.6, ls=(0, (2, 2)), zorder=5)
ax_a.plot(xp, zet, color=VEL_COL, lw=1.15, zorder=6)
for zz, nn in zip(zet[::6], uN[::6]):
    ax_a.annotate('', xy=(X_VEL + nn * UX, zz), xytext=(X_VEL, zz),
                  arrowprops=dict(arrowstyle='-|>', color=VEL_COL,
                                  lw=0.55, mutation_scale=4.2), zorder=5)
ax_a.text(X_VEL + UX + 1.0, z_top - 1.0, r'$\mathbf{u}(z)$', fontsize=7.0,
          color=VEL_COL, ha='left', va='center', fontweight='bold',
          bbox=dict(boxstyle='square,pad=0.06', fc='white', ec='none',
                    alpha=0.85), zorder=7)

# wave-orbital skeleton decaying toward the bed (placed clear of u(z))
for zc in (50.0, 54.5, 59.0, 63.5):
    rr = 1.7 * np.exp(-(zc - 48.0) / 13.0) + 0.5
    ax_a.add_patch(patches.Circle((66.0, zc), rr, fill=False,
                                  ec=WAVE_COL, lw=0.4, ls=(0, (1.5, 1.5)),
                                  alpha=0.7, zorder=4))
ax_a.text(66.0, 66.8, r'Wave orbital motion', fontsize=5.6,
          color=WAVE_COL, ha='center', va='bottom', fontstyle='italic',
          bbox=dict(boxstyle='square,pad=0.06', fc='white', ec='none',
                    alpha=0.85), zorder=7)

# ---- initial bed z_b,0 ------------------------------------------------------
ax_a.plot([X_L, X_R], [Y_BED0, Y_BED0], color=BED0_COL, lw=0.9,
          ls=(0, (5, 2.5)), zorder=7)
ax_a.text(X_L + 1.0, Y_BED0 + 0.9, r'Initial bed  $z_{\mathrm{b},0}$',
          fontsize=6.7, color=BED0_COL, ha='left', va='bottom',
          fontweight='bold', zorder=8)

# ---- scoured bed z_b(x,t) ---------------------------------------------------
ax_a.plot(xs, bed, color=BEDCOL, lw=1.5, zorder=8)
ax_a.text(70.0, 33.0, r'Scoured bed  $z_{\mathrm{b}}(x,t)$', fontsize=6.7,
          color=BEDCOL, ha='left', va='top', fontweight='bold', zorder=8)

# ---- scour-depth dimension line --------------------------------------------
X_MEAS = 60.0
Y_DEEPEST = Y_BED0 + scour_profile(X_MEAS)
ax_a.annotate('', xy=(X_MEAS, Y_DEEPEST + 0.6), xytext=(X_MEAS, Y_BED0),
              arrowprops=dict(arrowstyle='<|-|>', color='#b91c1c', lw=0.95,
                              mutation_scale=5.5, shrinkA=0, shrinkB=0), zorder=9)
ax_a.plot([X_MEAS - 2.8, X_MEAS + 2.8], [Y_BED0, Y_BED0], color='#b91c1c',
          lw=0.7, zorder=9)
ax_a.plot([X_MEAS - 2.8, X_MEAS + 2.8], [Y_DEEPEST, Y_DEEPEST], color='#b91c1c',
          lw=0.7, zorder=9)
ax_a.text(X_MEAS + 2.0, (Y_BED0 + Y_DEEPEST) / 2.0,
          r'$z=z_{\mathrm{b},0}-z_{\mathrm{b}}$', fontsize=6.4,
          color='#b91c1c', ha='left', va='center', fontweight='bold', zorder=9)

# ---- bed shear stress vector tau_b -----------------------------------------
# Arrow originates on the bed immediately upstream of the scour pit and
# points downstream along the bed; the equation label is placed BELOW the
# bed line, clear of the arrow and of the scour-depth dimension line.
ax_a.annotate('', xy=(50.5, 41.2), xytext=(36.5, 44.2),
              arrowprops=dict(arrowstyle='-|>', color=STRESS_COL, lw=1.5,
                              mutation_scale=8, shrinkA=0, shrinkB=0), zorder=10)
ax_a.text(43.0, 38.4,
          r'$\tau_{\mathrm{b}}=\sqrt{\tau_{\mathrm{bx}}^2+\tau_{\mathrm{by}}^2}$',
          fontsize=6.9, color=STRESS_COL, ha='center', va='center',
          fontweight='bold', zorder=11,
          bbox=dict(boxstyle='round,pad=0.16', fc='white',
                    ec=STRESS_COL, lw=0.45, alpha=0.95))

# ---- consolidated clay annotation ------------------------------------------
ax_a.text(X_L + 1.2, 6.4,
          'Consolidated soft clay\n$\\tau_{\\mathrm{ce}}$ increases with depth',
          fontsize=5.9, color='#3f2a14', ha='left', va='bottom',
          fontstyle='italic', zorder=9)
# ---- boundary-layer physics markers ------------------------------------------
# Near-bed wave boundary layer thickness delta_w
ax_a.plot([X_L + 0.5, X_R - 0.5], [Y_BED0 + 4.6, Y_BED0 + 4.6],
          color='#c2410c', lw=0.6, ls=(0, (1.4, 1.8)), zorder=6)
ax_a.annotate('', xy=(88.0, Y_BED0 + 4.6), xytext=(88.0, Y_BED0 + 0.2),
              arrowprops=dict(arrowstyle='<|-|>', color='#c2410c', lw=0.6,
                              mutation_scale=4.2, shrinkA=0, shrinkB=0), zorder=7)
ax_a.text(89.3, Y_BED0 + 2.4, r'$\delta_{\mathrm{w}}$', fontsize=5.8,
          color='#c2410c', ha='left', va='center', fontweight='bold', zorder=7)

# oscillatory near-bed velocity reversal (bidirectional arrows), placed
# in the open-water region between the velocity profile and the inset
ax_a.annotate('', xy=(74.0, 49.2), xytext=(69.5, 49.2),
              arrowprops=dict(arrowstyle='-|>', color='#0e7490', lw=0.8,
                              mutation_scale=5), zorder=7)
ax_a.annotate('', xy=(79.0, 49.2), xytext=(83.5, 49.2),
              arrowprops=dict(arrowstyle='-|>', color='#0e7490', lw=0.8,
                              mutation_scale=5), zorder=7)
ax_a.text(76.5, 50.6, r'oscillatory $\tau_{\mathrm{b}}$', fontsize=5.3,
          color='#0e7490', ha='center', va='bottom',
          fontstyle='italic', zorder=7)

# roughness element at the bed (left of the tau_b arrow origin)
ax_a.add_patch(patches.Polygon([[27.5, Y_BED0], [28.9, Y_BED0 + 1.1],
                                [30.3, Y_BED0]], closed=True,
                               facecolor='#8a7660', edgecolor='#5b3a12',
                               lw=0.35, zorder=7))
ax_a.text(28.9, Y_BED0 - 1.2, r'$k_{\mathrm{s}}$', fontsize=5.3,
          color='#5b3a12', ha='center', va='top', zorder=7)

# ---- inset: exponential strength profile tau_ce(z) --------------------------
ins_x, ins_y, ins_w, ins_h = 60.0, 4.6, 36.5, 23.5
ax_a.add_patch(patches.Rectangle((ins_x, ins_y), ins_w, ins_h,
                                 facecolor='white', edgecolor='#8a7660',
                                 lw=0.6, zorder=11))
ix0 = ins_x + 5.6                 # y-axis position
iy0 = ins_y + 4.2                 # x-axis position
iw  = ins_w - 8.2
ih  = ins_h - 8.6
ax_a.plot([ix0, ix0], [iy0, iy0 + ih], color='#57534e', lw=0.6, zorder=12)
ax_a.plot([ix0, ix0 + iw], [iy0, iy0], color='#57534e', lw=0.6, zorder=12)
ax_a.annotate('', xy=(ix0, iy0 + ih + 1.2), xytext=(ix0, iy0 + ih),
              arrowprops=dict(arrowstyle='-|>', color='#57534e', lw=0.6,
                              mutation_scale=4.5), zorder=12)
ax_a.annotate('', xy=(ix0 + iw + 1.2, iy0), xytext=(ix0 + iw, iy0),
              arrowprops=dict(arrowstyle='-|>', color='#57534e', lw=0.6,
                              mutation_scale=4.5), zorder=12)
zz = np.linspace(0.0, 12.0, 60)
tt = np.exp(0.30 * zz)
tt = (tt - 1.0) / (tt[-1] - 1.0)
px = ix0 + 1.4 + tt * (iw - 2.4)
py = iy0 + ih - (zz / 12.0) * (ih - 1.4)
ax_a.plot(px, py, color='#b45309', lw=1.3, zorder=13)
ax_a.fill_betweenx(py, ix0 + 1.4, px, color='#f6e2c8', alpha=0.55, zorder=12)
ax_a.text(ins_x + ins_w / 2.0, ins_y + ins_h - 2.0,
          r'$\tau_{\mathrm{ce}}(z)=\tau_{\mathrm{ce},0}\,e^{\beta z}$  Eq. (5)',
          fontsize=5.9, color='#78350f', ha='center', va='top',
          fontweight='bold', zorder=13)
ax_a.text(ix0 - 1.3, iy0 + ih / 2.0, r'$z\ \downarrow$', fontsize=5.6,
          color='#57534e', ha='right', va='center', rotation=90, zorder=13)
ax_a.text(ix0 + iw / 2.0, iy0 - 1.6, r'$\tau_{\mathrm{ce}}\ \rightarrow$',
          fontsize=5.6, color='#57534e', ha='center', va='top', zorder=13)

# ── connector from panel (a) bed-scour region toward panel (b) ────────────────
fig.text(0.506, 0.706, r'$\tau_{\mathrm{b}}$', fontsize=8.0,
         color=STRESS_COL, ha='center', va='bottom', fontweight='bold')
fig.add_artist(mpl.patches.FancyArrowPatch(
    (0.470, 0.694), (0.542, 0.694), transform=fig.transFigure,
    arrowstyle='-|>', mutation_scale=8, lw=1.2, color=STRESS_COL,
    shrinkA=0, shrinkB=0, zorder=30))

# ══════════════════════════════════════════════════════════════════════════════
# PANEL (b) — CONTINUOUS BED-SHEAR-STRESS SPECTRUM, FOUR REGIMES
# ══════════════════════════════════════════════════════════════════════════════
label_panel(ax_b, 'b', x=-0.030, y=1.035)

# ---- stress axis ----------------------------------------------------------
Y_AXIS = 90.0
ax_b.annotate('', xy=(99.0, Y_AXIS), xytext=(1.0, Y_AXIS),
              arrowprops=dict(arrowstyle='-|>', color=STRESS_COL, lw=1.15,
                              mutation_scale=8), zorder=8)
ax_b.text(50.0, 96.4,
          r'Bed shear stress  $\tau_{\mathrm{b}}$ [Pa]  $\longrightarrow$',
          fontsize=7.2, color=STRESS_COL, ha='center', va='center',
          fontweight='bold')

# regime boundaries along axis (data units on 0..100 spatial axis)
X1, X2, X3, X4 = 2.0, 25.5, 49.5, 73.5
X5 = 98.0
Y_TOP = 80.0
Y_BOT = 8.0

def regime_box(xa, xb, fill, edge):
    ax_b.add_patch(patches.FancyBboxPatch(
        (xa, Y_BOT), xb - xa, Y_TOP - Y_BOT,
        boxstyle='round,pad=0.0,rounding_size=1.0',
        facecolor=fill, edgecolor=edge, lw=0.9, zorder=2))

regime_box(X1, X2, DEPO_FILL, DEPO_EDGE)
regime_box(X2, X3, WIND_FILL, WIND_EDGE)
regime_box(X3, X4, SURF_FILL, SURF_EDGE)
regime_box(X4, X5, MASS_FILL, MASS_EDGE)

# ---- vertical dashed thresholds ----------------------------------------------
ticks = [(X2, r'$\tau_{\mathrm{cd}}$'), (X3, r'$\tau_{\mathrm{ce}}$'),
         (X4, r'$\tau_{\mathrm{mw}}$')]
for xv, lab in ticks:
    ax_b.plot([xv, xv], [Y_BOT - 1.0, Y_TOP + 1.0], color=STRESS_COL,
              lw=0.9, ls=(0, (3, 2)), zorder=7)
    ax_b.plot([xv, xv], [Y_AXIS - 1.6, Y_AXIS + 1.6], color=STRESS_COL,
              lw=0.9, zorder=8)
    ax_b.text(xv, Y_AXIS + 2.2, lab, fontsize=6.6, color=STRESS_COL,
              ha='center', va='bottom', fontweight='bold', zorder=9)

# ---- regime titles and inequalities ---------------------------------------
cx1, cx2, cx3, cx4 = (X1+X2)/2, (X2+X3)/2, (X3+X4)/2, (X4+X5)/2
ax_b.text(cx1, Y_TOP - 2.2, 'Krone deposition', fontsize=6.5, color=DEPO_TXT,
          ha='center', va='top', fontweight='bold')
ax_b.text(cx1, Y_TOP - 7.0, r'$\tau_{\mathrm{b}}<\tau_{\mathrm{cd}}$',
          fontsize=6.0, color=DEPO_TXT, ha='center', va='top')

ax_b.text(cx2, Y_TOP - 2.2, 'Non-transport', fontsize=6.5, color=WIND_TXT,
          ha='center', va='top', fontweight='bold')
ax_b.text(cx2, Y_TOP - 7.0,
          r'$\tau_{\mathrm{cd}}\leq\tau_{\mathrm{b}}\leq\tau_{\mathrm{ce}}$',
          fontsize=5.6, color=WIND_TXT, ha='center', va='top')

ax_b.text(cx3, Y_TOP - 2.2, 'Surface erosion', fontsize=6.5, color=SURF_TXT,
          ha='center', va='top', fontweight='bold')
ax_b.text(cx3, Y_TOP - 7.0,
          r'$\tau_{\mathrm{ce}}<\tau_{\mathrm{b}}<\tau_{\mathrm{mw}}$',
          fontsize=5.6, color=SURF_TXT, ha='center', va='top')

ax_b.text(cx4, Y_TOP - 2.2, 'Mass erosion', fontsize=6.5, color=MASS_TXT,
          ha='center', va='top', fontweight='bold')
ax_b.text(cx4, Y_TOP - 7.0, r'$\tau_{\mathrm{b}}\geq\tau_{\mathrm{mw}}$',
          fontsize=6.0, color=MASS_TXT, ha='center', va='top')
# ---- regime mechanics icons -------------------------------------------------
Y_MID = (Y_TOP + Y_BOT) / 2.0

# (1) Krone deposition: settling flocs + near-bed concentration
for fx, fy, fs in [(7.5, 60.0, 8), (11.5, 64.5, 10), (16.0, 58.5, 7),
                   (10.0, 53.5, 9), (15.0, 49.5, 8), (8.0, 46.5, 7)]:
    ax_b.scatter([fx], [fy], s=fs, marker='o', facecolor='#8d5a1f',
                 edgecolor='#5b3a12', linewidths=0.35, zorder=5)
    ax_b.annotate('', xy=(fx, fy - 3.2), xytext=(fx, fy - 0.4),
                  arrowprops=dict(arrowstyle='-|>', color=DEPO_EDGE, lw=0.5,
                                  mutation_scale=3.6), zorder=5)
ax_b.text(cx1, 41.0, r'Floc settling $w_{\mathrm{s}}$' + '\n' +
          r'near-bed $c_{\mathrm{b}}$', fontsize=5.4, color=DEPO_TXT,
          ha='center', va='top')
ax_b.text(cx1, 26.0,
          r'$D=w_{\mathrm{s}}\,c_{\mathrm{b}}\left(1-\dfrac{\tau_{\mathrm{b}}}{\tau_{\mathrm{cd}}}\right)$',
          fontsize=6.4, color=DEPO_TXT, ha='center', va='center',
          fontweight='bold')
ax_b.text(cx1, 14.0, 'Eq. (3)', fontsize=5.8, color=DEPO_TXT,
          ha='center', va='center')

# (2) non-transport window: stable resting flocs on intact bed
ax_b.plot([X2 + 3.5, X3 - 3.5], [53.0, 53.0],
          color=WIND_EDGE, lw=0.7, zorder=5)
for fx in np.linspace(X2 + 5.0, X3 - 5.0, 5):
    ax_b.scatter([fx], [54.0], s=10, marker='o', facecolor='#8d5a1f',
                 edgecolor='#5b3a12', linewidths=0.35, zorder=6)
ax_b.text(cx2, 50.0, 'Stable flocs' + '\n' + '(no detachment)',
          fontsize=5.3, color=WIND_TXT, ha='center', va='top')
ax_b.text(cx2, 30.0, r'$E=0,\quad D=0$', fontsize=6.8, color='#243447',
          ha='center', va='center', fontweight='bold')
ax_b.text(cx2, 14.0, 'Hysteretic deadband', fontsize=5.8,
          color=WIND_TXT, ha='center', va='center')

# (3) Partheniades surface erosion: floc-by-floc detachment
for fx, fy in [(X3 + 4.0, 54.0), (X3 + 9.5, 54.0),
               (X3 + 15.0, 54.0), (X3 + 6.5, 59.5),
               (X3 + 12.5, 60.5), (X3 + 17.0, 58.0)]:
    ax_b.annotate('', xy=(fx + 2.0, fy + 4.0), xytext=(fx, fy),
                  arrowprops=dict(arrowstyle='-|>', color=SURF_EDGE, lw=0.55,
                                  mutation_scale=3.6), zorder=6)
    ax_b.scatter([fx], [fy], s=8, marker='o', facecolor='#8d5a1f',
                 edgecolor='#5b3a12', linewidths=0.3, zorder=5)
ax_b.plot([X3 + 3.0, X4 - 3.0], [53.0, 53.0],
          color=SURF_EDGE, lw=0.7, zorder=5)
ax_b.text(cx3, 50.0, 'Floc-by-floc' + '\n' + 'detachment', fontsize=5.3,
          color=SURF_TXT, ha='center', va='top')
ax_b.text(cx3, 26.0,
          r'$E=M_{\mathrm{ero}}\!\!\left(\dfrac{\tau_{\mathrm{b}}}{\tau_{\mathrm{ce}}}-1\right)$',
          fontsize=6.4, color=SURF_TXT, ha='center', va='center',
          fontweight='bold')
ax_b.text(cx3, 14.0, 'Eq. (1)', fontsize=5.8, color=SURF_TXT,
          ha='center', va='center')

# (4) mass erosion: bulk chunk detachment with shear crack
ax_b.add_patch(patches.Polygon([[X4 + 4.5, 54.0], [X4 + 13.0, 55.8],
                                [X4 + 15.5, 64.0], [X4 + 6.5, 62.0]],
                               closed=True, facecolor='#c0603a',
                               edgecolor='#7f1d1d', lw=0.7, zorder=6))
ax_b.plot([X4 + 8.0, X4 + 12.0], [52.6, 55.0],
          color='#7f1d1d', lw=1.0, ls=(0, (2, 1.6)), zorder=6)
ax_b.annotate('', xy=(X4 + 17.0, 66.5), xytext=(X4 + 13.0, 62.0),
              arrowprops=dict(arrowstyle='-|>', color='#7f1d1d', lw=1.0,
                              mutation_scale=6), zorder=7)
ax_b.text(cx4, 46.0, 'Bulk block' + '\n' + 'shear failure', fontsize=5.3,
          color=MASS_TXT, ha='center', va='top')
ax_b.text(cx4, 26.0,
          r'$E=M_{\mathrm{mw}}\!\!\left(\dfrac{\tau_{\mathrm{b}}-\tau_{\mathrm{mw}}}{\tau_{\mathrm{mw}}}\right)$',
          fontsize=6.4, color=MASS_TXT, ha='center', va='center',
          fontweight='bold')
ax_b.text(cx4, 14.0, 'Eq. (6)', fontsize=5.8, color=MASS_TXT,
          ha='center', va='center')

# ══════════════════════════════════════════════════════════════════════════════
# ══════════════════════════════════════════════════════════════════════════════
# PANEL (c) — EXNER MORPHODYNAMIC CLOSURE AND NEGATIVE FEEDBACK
# ══════════════════════════════════════════════════════════════════════════════
label_panel(ax_c, 'c', x=-0.030, y=1.045)

# central Exner coupler box (spans x=18..82, width=64)
ax_c.add_patch(patches.FancyBboxPatch(
    (18.0, 33.0), 64.0, 53.0, boxstyle='round,pad=0.0,rounding_size=2.0',
    facecolor='#f8fafc', edgecolor='#475569', lw=1.1, zorder=2))

# Header: two clear lines with generous padding
ax_c.text(50.0, 80.0, 'Exner Morphodynamic Coupler',
          fontsize=8.5, color='#1e293b', ha='center', va='center',
          fontweight='bold', zorder=3)
ax_c.plot([22.0, 78.0], [75.5, 75.5], color='#94a3b8', lw=0.6, zorder=3)

# Main Exner equation (Eq. 7)
ax_c.text(50.0, 61.5,
          r'$\dfrac{\partial z_{\mathrm{b}}}{\partial t}=f_{\mathrm{mor}}\,\dfrac{D-E}{\rho_{\mathrm{bulk}}}$',
          fontsize=10.2, color='#0f172a', ha='center', va='center',
          fontweight='bold', zorder=3)
ax_c.text(50.0, 46.5, 'Eq. (7)', fontsize=7.4, color='#475569',
          ha='center', va='center', zorder=3)
ax_c.text(50.0, 39.5,
          r'$z_{\mathrm{b}}^{n+1}=z_{\mathrm{b}}^{n}+\Delta t\,\dfrac{\partial z_{\mathrm{b}}}{\partial t}$',
          fontsize=7.4, color='#475569', ha='center', va='center', zorder=3)

# ---- flux arrows entering the coupler -----------------------------------------
# +D deposition (blue, from left)
ax_c.annotate('', xy=(17.5, 61.5), xytext=(2.0, 61.5),
              arrowprops=dict(arrowstyle='-|>', color=DEPO_EDGE, lw=1.4,
                              mutation_scale=8, shrinkA=0, shrinkB=0), zorder=4)
ax_c.text(9.5, 65.5, r'$+D$', fontsize=7.8, color=DEPO_EDGE,
          ha='center', va='bottom', fontweight='bold')
ax_c.text(9.5, 57.5, 'Eq. (3)', fontsize=6.2, color=DEPO_EDGE,
          ha='center', va='top')

# -E erosion (red, from right)
ax_c.annotate('', xy=(82.5, 61.5), xytext=(98.0, 61.5),
              arrowprops=dict(arrowstyle='-|>', color=MASS_EDGE, lw=1.4,
                              mutation_scale=8, shrinkA=0, shrinkB=0), zorder=4)
ax_c.text(90.5, 65.5, r'$-E$', fontsize=7.8, color=MASS_EDGE,
          ha='center', va='bottom', fontweight='bold')
ax_c.text(90.5, 57.5, 'Eqs. (1), (6)', fontsize=6.2, color=MASS_EDGE,
          ha='center', va='top')

# ---- negative feedback loop (orthogonal routing BELOW box) --------------------
# Box bottom is at y=33.0. Route feedback at y=18.0:
ax_c.plot([72.0, 72.0, 28.0], [33.0, 18.0, 18.0], color=FEED_COL, lw=1.2,
          ls=(0, (4, 2.0)), zorder=4)
ax_c.plot([28.0, 28.0], [18.0, 27.0], color=FEED_COL, lw=1.2,
          ls=(0, (4, 2.0)), zorder=4)
ax_c.annotate('', xy=(28.0, 32.5), xytext=(28.0, 27.0),
              arrowprops=dict(arrowstyle='-|>', color=FEED_COL, lw=1.2,
                              mutation_scale=7, shrinkA=0, shrinkB=0), zorder=4)

ax_c.text(50.0, 18.0,
          r'Negative feedback:  $z_{\mathrm{b}}\!\downarrow\;\Rightarrow\;z\!\uparrow\;\Rightarrow\;\tau_{\mathrm{ce}}(z)\!\uparrow\;\Rightarrow\;E\!\downarrow$',
          fontsize=6.8, color=FEED_COL, ha='center', va='center',
          fontweight='bold', zorder=5,
          bbox=dict(boxstyle='round,pad=0.25', fc='#fffaf2',
                    ec=FEED_COL, lw=0.6, alpha=0.98))
ax_c.text(50.0, 7.5, r'Updates bed strength $\tau_{\mathrm{ce}}(z)$ via Eq. (5) for next time step',
          fontsize=6.2, color='#78350f', ha='center', va='center',
          fontstyle='italic', zorder=5)

# SAVE BEFORE CLOSE!
savefig_pub(fig, OUT_FIG)
plt.close(fig)
print('Wrote:', OUT_FIG)
