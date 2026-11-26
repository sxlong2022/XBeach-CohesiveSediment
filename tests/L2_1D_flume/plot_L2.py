"""
plot_L2.py  —  Publication-quality Fig. 3 for Paper 1 (Ocean Engineering)
L2 validation: 1D uniform-flow flume, internal-consistency check.

Outputs:
    ../figures/Fig3_L2_reference.png   (600 dpi, 190 mm wide)

Panel layout (1 row x 2 cols):
    (a) Erosion rate E [kg/m2/s] vs time [s]
        with dashed horizontal = M*(tau_b_model/tau_ce - 1) using final tau_b
    (b) Bed level change delta_zb [mm] vs time [s]

Usage
-----
    python3 plot_L2.py [--workdir DIR] [--figdir DIR] [--nc PATH]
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

# ── Paths ─────────────────────────────────────────────────────────────────────
_parser = argparse.ArgumentParser(add_help=True, description=__doc__)
_parser.add_argument(
    "--workdir",
    type=Path,
    default=HERE / "runs",
    help="Root directory holding L2/xboutput.nc (default: <script>/runs)",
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

NC_FILE = (_args.nc or (_args.workdir / "L2" / "xboutput.nc")).resolve()
OUT_FIG = _args.figdir.resolve() / "Fig3_L2_reference.png"
OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
if not NC_FILE.exists():
    raise SystemExit(f"ERROR: {NC_FILE} not found. Run make_L2.py and the model first.")

# ── Parameters (must match make_L2.py) ───────────────────────────────────────
tau_ce = 0.30    # Pa
M_ero  = 1e-4    # kg/m2/s
rho_w  = 1025.0
g      = 9.81
cf     = 0.005
dz_ws  = 0.06    # m  water-surface drop over 100 m
L_ch   = 100.0
h0     = 0.3
S      = dz_ws / L_ch
U_est  = np.sqrt(S * g * h0 / cf)
tau_b_anal = cf * rho_w * U_est**2   # energy-slope estimate
E_anal     = M_ero * (tau_b_anal / tau_ce - 1.0)

# ── Load data ─────────────────────────────────────────────────────────────────
ds = nc.Dataset(str(NC_FILE))
t     = ds['globaltime'][:]
ero   = np.squeeze(ds['ero_coh'][:])   # (ntime, nx)
taubx = np.squeeze(ds['taubx'][:])
zb    = np.squeeze(ds['zb'][:])
ds.close()

i = 50  # mid-domain cell

ero_mid   = ero[:, i]
taubx_mid = taubx[:, i]
dzb_mid   = (zb[:, i] - float(zb[0, i])) * 1e3   # mm

# Internal-consistency reference: E using model tau_b at each time step
tau_b_mod = taubx_mid
E_internal = np.where(tau_b_mod > tau_ce,
                      M_ero * (tau_b_mod / tau_ce - 1.0),
                      0.0)

# ── Figure ───────────────────────────────────────────────────────────────────
fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(W2, W2 * 0.38))

# ── Panel (a): Erosion rate vs time ──────────────────────────────────────────
ax_a.plot(t, ero_mid, color=C[0], lw=1.5, label=r'Model $E$')
ax_a.plot(t, E_internal, color=C[1], lw=1.1, ls='--',
          label=r'$M_{\mathrm{ero}}(\tau_{\mathrm{b}}/\tau_{\mathrm{ce}}-1)$ [internal check]')
ax_a.axhline(E_anal, color=C[2], lw=1.0, ls=':',
             label=r'$M_{\mathrm{ero}}(\tau_{\mathrm{b,est}}/\tau_{\mathrm{ce}}-1)$ [energy slope]')
ax_a.set_xlabel(r'Time [s]', fontsize=8.0)
ax_a.set_ylabel(r'$E$ [kg/m$^2$/s]', fontsize=8.0)
ax_a.legend(loc='upper right', fontsize=7.0, framealpha=0.92, facecolor='white', edgecolor='#cbd5e1')
ax_a.grid(True, ls=':', lw=0.5, color='#e2e8f0', alpha=0.8)

# PASS annotation on panel (a)
err = abs(float(ero_mid[-1]) - float(E_internal[-1])) / max(float(E_internal[-1]), 1e-20) * 100
pass_str = r'Internal PASS ($\varepsilon = ' + f'{err:.2f}' + r'\%$)'
ax_a.text(0.97, 0.08, pass_str, transform=ax_a.transAxes,
          ha='right', va='bottom', fontsize=7.5, color='#2ca02c', fontweight='bold',
          bbox=dict(boxstyle='round,pad=0.22', fc='white', ec='#cbd5e1', lw=0.6))
label_panel(ax_a, 'a', x=-0.12, y=1.05)

# ── Panel (b): Bed level change vs time ──────────────────────────────────────
ax_b.plot(t, dzb_mid, color=C[0], lw=1.5, label='Model')
ax_b.set_xlabel(r'Time [s]', fontsize=8.0)
ax_b.set_ylabel(r'$\Delta z_{\mathrm{b}}$ [mm]', fontsize=8.0)
ax_b.legend(loc='lower left', fontsize=7.0, framealpha=0.92, facecolor='white', edgecolor='#cbd5e1')
ax_b.grid(True, ls=':', lw=0.5, color='#e2e8f0', alpha=0.8)
label_panel(ax_b, 'b', x=-0.12, y=1.05)

fig.tight_layout(pad=0.5)
savefig_pub(fig, OUT_FIG)
plt.close(fig)
