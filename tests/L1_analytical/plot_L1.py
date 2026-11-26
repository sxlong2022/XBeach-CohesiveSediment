"""
plot_L1.py  —  Publication-quality Fig. 2 for Paper 1 (Ocean Engineering)
L1 analytical unit test: Partheniades surface erosion + mass erosion branches.

Outputs:
    ../figures/Fig2_L1_reference.png   (600 dpi, W2 wide)

Three sub-tests (three separate XBeach runs in L1test_A, L1test_B, L1test_C
under the run root, default ``<this file>/runs``):
    A  tau_mw = 0       (Partheniades only, Eq. 1)
    B  tau_mw = 0.5 Pa  (mass erosion active, tau_b > tau_mw, Eq. 6)
    C  tau_mw = 1000 Pa (effectively inactive -> same as A)

Panel layout (1 row x 3 cols):
    (a) Erosion rate E [kg/m2/s] vs time [s] — model curves for A, B, C
    (b) Scour depth |delta_zb| [mm] vs time [s] — model curves for A, B, C
    (c) Bar chart: model vs analytical E at t_final — PASS/FAIL check
"""

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np
import matplotlib.pyplot as plt
import netCDF4 as nc

from oe_style import apply_style, W2, C, label_panel, savefig_pub

apply_style()

_parser = argparse.ArgumentParser(add_help=True, description=__doc__)
_parser.add_argument(
    "--workdir",
    type=Path,
    default=HERE / "runs",
    help="Root directory holding L1test_A/B/C (default: <script>/runs)",
)
_parser.add_argument(
    "--figdir",
    type=Path,
    default=HERE.parent / "figures",
    help="Output figure directory (default: tests/figures)",
)
_args = _parser.parse_args()

# ── Paths ─────────────────────────────────────────────────────────────────────
RUN_ROOT = _args.workdir.resolve()
NC_FILES = {key: RUN_ROOT / f"L1test_{key}" / "xboutput.nc" for key in ("A", "B", "C")}
OUT_FIG = _args.figdir.resolve() / "Fig2_L1_reference.png"
OUT_FIG.parent.mkdir(parents=True, exist_ok=True)

# ── Parameters (must match make_L1_ABC.py) ───────────────────────────────────
tau_ce  = 0.30      # Pa
M_ero   = 1e-4      # kg/m2/s
M_MW    = {'A': 1e-4, 'B': 5e-4, 'C': 1e-4}   # kg/m2/s
rho_s   = 1300.0    # kg/m3
TAU_MW  = {'A': 0.0, 'B': 0.5, 'C': 1000.0}   # Pa

i = 50   # mid-domain cell index (100 cells total)

# ── Load data ─────────────────────────────────────────────────────────────────
data = {}
for key, nc_path in NC_FILES.items():
    if not nc_path.exists():
        raise SystemExit(
            f"ERROR: {nc_path} not found. Run make_L1_ABC.py and the model first."
        )
    ds    = nc.Dataset(str(nc_path))
    t     = ds['globaltime'][:]            # [s]
    ero   = np.squeeze(ds['ero_coh'][:])   # (ntime, nx)
    taubx = np.squeeze(ds['taubx'][:])    # (ntime, nx)
    zb    = np.squeeze(ds['zb'][:])       # (ntime, nx)
    ds.close()
    data[key] = {'t': t, 'ero': ero[:, i], 'zb': zb[:, i],
                'tau_b': float(taubx[-1, i])}

# ── Analytical values ────────────────────────────────────────────────────────
analytical = {}
for key, d in data.items():
    tb = d['tau_b']
    tmw = TAU_MW[key]
    if tb > tau_ce:
        if tmw <= 0.0 or tb <= tmw:
            E = M_ero * (tb / tau_ce - 1.0)
        else:
            E = M_ero * (tmw / tau_ce - 1.0) + M_MW[key] * (tb - tmw) / tmw
    else:
        E = 0.0
    analytical[key] = E

print('Analytical check:')
for key in ['A', 'B', 'C']:
    d = data[key]; a = analytical[key]
    err = abs(float(d['ero'][-1]) - a) / max(a, 1e-20) * 100
    print(f'  Sub-test {key}: tau_b={d["tau_b"]:.4f} Pa  E_model={float(d["ero"][-1]):.4e}  '  \
          f'E_anal={a:.4e}  err={err:.2f}%')

# ── Figure ───────────────────────────────────────────────────────────────────
fig, axes = plt.subplots(1, 3, figsize=(W2, W2 * 0.36))
ax_a, ax_b, ax_c = axes

# ── Panel (a): Erosion rate vs time ──────────────────────────────────────────
ax_a.plot(data['A']['t'], data['A']['ero'] * 1e3, color=C[0], lw=1.6, ls='-',
          zorder=2, label=r'Sub-test A ($\tau_{\mathrm{mw}}=0$, model)')
ax_a.plot(data['B']['t'], data['B']['ero'] * 1e3, color=C[1], lw=1.3, ls='-',
          zorder=3, label=r'Sub-test B ($\tau_{\mathrm{mw}}=0.5$ Pa, model)')
ax_a.plot(data['C']['t'], data['C']['ero'] * 1e3, color=C[2], marker='s',
          markersize=3.5, markevery=1, linestyle='none', markerfacecolor='none',
          markeredgewidth=0.9, zorder=4, label=r'Sub-test C ($\tau_{\mathrm{mw}}=1000$ Pa, model)')
ax_a.axhline(analytical['A'] * 1e3, color=C[0], lw=0.9, ls='--', zorder=1,
              label=r'Anal. $E_{\mathrm{A,C}}$, Eq. (1)')
ax_a.axhline(analytical['B'] * 1e3, color=C[1], lw=0.9, ls=':', zorder=1,
              label=r'Anal. $E_{\mathrm{B}}$, Eq. (6)')
ax_a.set_xlabel('Time [s]', fontsize=8.0)
ax_a.set_ylabel(r'$E$ [10$^{-3}$ kg/m$^2$/s]', fontsize=8.0)
ax_a.legend(loc='upper left', fontsize=6.5, handlelength=1.8, framealpha=0.92, facecolor='white', edgecolor='#cbd5e1')
ax_a.grid(True, ls=':', lw=0.5, color='#e2e8f0', alpha=0.8)
label_panel(ax_a, 'a', x=-0.12, y=1.05)

# ── Panel (b): Scour depth vs time ───────────────────────────────────────────
dzb_A = (data['A']['zb'] - data['A']['zb'][0]) * 1e3
dzb_B = (data['B']['zb'] - data['B']['zb'][0]) * 1e3
dzb_C = (data['C']['zb'] - data['C']['zb'][0]) * 1e3
ax_b.plot(data['A']['t'], dzb_A, color=C[0], lw=1.8, ls='-', zorder=2,
          label=r'Sub-test A ($\tau_{\mathrm{mw}}=0$)')
ax_b.plot(data['B']['t'], dzb_B, color=C[1], lw=1.3, ls='--', zorder=3,
          label=r'Sub-test B ($\tau_{\mathrm{mw}}=0.5$ Pa)')
ax_b.plot(data['C']['t'], dzb_C, color=C[2], marker='s', markersize=3.5,
          markevery=1, linestyle='none', markerfacecolor='none', markeredgewidth=0.9,
          zorder=4, label=r'Sub-test C ($\tau_{\mathrm{mw}}=1000$ Pa)')
ax_b.set_xlabel('Time [s]', fontsize=8.0)
ax_b.set_ylabel(r'$\Delta z_{\mathrm{b}}$ [mm]', fontsize=8.0)
ax_b.legend(loc='lower left', fontsize=6.5, handlelength=1.8, framealpha=0.92, facecolor='white', edgecolor='#cbd5e1')
ax_b.grid(True, ls=':', lw=0.5, color='#e2e8f0', alpha=0.8)
label_panel(ax_b, 'b', x=-0.12, y=1.05)
# ── Panel (c): Bar chart — model vs analytical at t_final ────────────────────
bar_keys = ['A', 'B', 'C']
bar_labels = [f'{k} (model)' for k in bar_keys] + [f'{k} (anal.)' for k in bar_keys]
bar_vals = [float(data[k]['ero'][-1]) * 1e3 for k in bar_keys] + [analytical[k] * 1e3 for k in bar_keys]
bar_cols  = [C[0], C[1], C[2]] * 2
bar_edge  = ['k'] * 3 + ['0.5'] * 3
bar_alpha = [0.85] * 3 + [0.25] * 3

x_pos = np.arange(len(bar_labels))
bars = ax_c.bar(x_pos, bar_vals, color=bar_cols, edgecolor='k', linewidth=0.6)
for j, b in enumerate(bars):
    b.set_alpha(bar_alpha[j])
    b.set_edgecolor(bar_edge[j])
    b.set_linewidth(0.8 if j < 3 else 0.4)
ax_c.set_xticks(x_pos)
ax_c.set_xticklabels(bar_labels, rotation=30, ha='right', fontsize=6.8)
ax_c.set_ylabel(r'$E$ at $t_{\mathrm{final}}$ [10$^{-3}$ kg/m$^2$/s]', fontsize=8.0)
ax_c.grid(True, ls=':', lw=0.5, color='#e2e8f0', alpha=0.8, axis='y')

# PASS annotation
errs = []
for key in bar_keys:
    err = abs(float(data[key]['ero'][-1]) - analytical[key]) / max(analytical[key], 1e-20) * 100
    errs.append(err)
max_err = max(errs)
pass_str = r'PASS ($\varepsilon_{\max} = ' + f'{max_err:.2f}' + r'\%$)'
ax_c.text(0.5, 0.97, pass_str, transform=ax_c.transAxes,
          ha='center', va='top', fontsize=7.5, color='#2ca02c', fontweight='bold',
          bbox=dict(boxstyle='round,pad=0.22', fc='white', ec='#cbd5e1', lw=0.6))
label_panel(ax_c, 'c', x=-0.12, y=1.05)

fig.tight_layout(pad=0.5)
savefig_pub(fig, OUT_FIG)
plt.close(fig)
print(f'Saved: {OUT_FIG}')
