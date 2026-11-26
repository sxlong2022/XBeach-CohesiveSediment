"""
L3 validation: 2D flow-driven cohesive scour around a rectangular obstacle.

Domain  : 40 m (x, along-flow) x 20 m (y, cross-flow), dx = dy = 1 m
Obstacle: 4 x 4 m raised block at x = 18-22, y = 8-12 (above water -> dry cell)
          ne_layer = 0 at the obstacle -> non-erodible
Flow    : water-level slope dzs = 0.03 m over 40 m (upstream = +0.03, downstream = 0)
Bed     : cohesive, tau_ce = 0.30 Pa, M_ero = 3e-4 kg/m2/s
Expected: scour concentrated at the obstacle flanks (y ~ 8 and y ~ 12), minimal
          upstream and in the obstacle shadow; verifies 2D spatial cohesive physics.

Reference : Sumer & Fredsoe (2002) - qualitative pattern only.
            The XBeach depth-integrated model cannot resolve the horseshoe vortex.

Usage
-----
    python3 make_L3.py [--workdir DIR] [--xbeach PATH]

Defaults: inputs are written to ``<this file>/runs/L3``.
"""
from __future__ import annotations

import argparse
import os
import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

_parser = argparse.ArgumentParser(add_help=True, description=__doc__)
_parser.add_argument(
    "--workdir",
    type=Path,
    default=HERE / "runs",
    help="Root directory for generated inputs (default: <script>/runs)",
)
_parser.add_argument(
    "--xbeach",
    type=Path,
    default=None,
    help="Optional path to the xbeach executable; runs the model on completion",
)
_args = _parser.parse_args()

OUT = (_args.workdir / "L3").resolve()
OUT.mkdir(parents=True, exist_ok=True)

# ---- Grid dimensions ----
nx   = 40      # x-spacings -> nx+1 = 41 x-points  (0..40 m)
ny   = 20      # y-spacings -> ny+1 = 21 y-points  (0..20 m)
dx   = 1.0     # [m]
dy   = 1.0     # [m]

xi   = np.arange(nx + 1) * dx   # shape (41,)
yi   = np.arange(ny + 1) * dy   # shape (21,)
X, Y = np.meshgrid(xi, yi)       # shape (21, 41)

# ---- Obstacle mask (raised above water level) ----
obs_x = (xi >= 18) & (xi <= 22)  # x in [18, 22]
obs_y = (yi >=  8) & (yi <= 12)  # y in [8, 12]
obs   = np.outer(obs_y, obs_x)   # shape (21, 41), True at obstacle

# ---- Write grid files ----
np.savetxt(os.path.join(OUT, 'x.grd'), X, fmt='%.1f')
np.savetxt(os.path.join(OUT, 'y.grd'), Y, fmt='%.1f')

# ---- Bathymetry (posdwn=1: positive = depth below surface) ----
# Normal: depth = 1.0 m -> zb = -1.0 m (wet)
# Obstacle: depth = -1.0 -> zb = +1.0 m (dry, above water)
dep = np.where(obs, -1.0, 1.0).astype(float)
np.savetxt(os.path.join(OUT, 'bed.dep'), dep, fmt='%.3f')

# ---- Non-erodible layer (struct=1 activates) ----
# 0 = hard bottom at surface (no erosion); 10 = 10 m erodible above hard layer
ne = np.where(obs, 0.0, 10.0).astype(float)
np.savetxt(os.path.join(OUT, 'ne_layer.dep'), ne, fmt='%.3f')

# ---- Tide forcing: tideloc=2 -> (time, zs_front, zs_back) ----
# Front (x=0): zs = +0.030 m  (upstream, higher)
# Back  (x=40): zs =  0.000 m  (downstream)
T_sim    = 1200.0    # [s] - shorter than L2; enough to see the spatial scour pattern
dt_tide  = 300.0     # [s]
times    = np.arange(0, T_sim + dt_tide, dt_tide)
zs_up    = 0.030
zs_dn    = 0.000
with open(os.path.join(OUT, 'tide.txt'), 'w') as f:
    for t in times:
        f.write(f'{t:.1f}  {zs_up:.4f}  {zs_dn:.4f}\n')

# ---- params.txt ----
params = f"""\
% L3 test: 2D cohesive scour around raised obstacle
% Grid
nx = {nx}
ny = {ny}
xfile = x.grd
yfile = y.grd
depfile = bed.dep
posdwn = 1
zs0 = 0.0

% Hard structure
struct = 1
ne_layer = ne_layer.dep

% Wave (minimal - driving via tidal slope)
wavemodel = 1
wbctype = 0
Hm0 = 0.001
Tp = 5.0

% Tidal forcing
zs0file = tide.txt
tideloc = 2
paulrevere = 0

% Flow
CFL = 0.7
eps = 0.01
thetamin = 0
thetamax = 360
single_dir = 0
dtheta = 180

% Cohesive sediment (Partheniades-Krone)
sedcal = 1
sedtype = 1
tau_ce = 0.30
M_ero = 3e-4
tau_cd = 0.10
ws_mud = 1e-3
tau_mw = 0.0
M_mw = 0.0
beta_tc = 0.0

% Morphology
morfac = 1
morphology = 1

% Simulation
tstop = {T_sim:.0f}

% Output (global maps). Beyond the fields check_L3.py audits, this deck also
% exports ccg/Susg/Svsg: they carry the suspended storage and the face fluxes
% that check_mass_balance.py (in tests/L4_offshore_caisson/) reads for its L3 row.
nglobalvar = 12
zb
zs
ue
ve
taubx
tauby
ero_coh
depo_coh
tau_c_bed
ccg
Susg
Svsg
tintg = 300
"""
with open(os.path.join(OUT, 'params.txt'), 'w') as f:
    f.write(params)

# ---- Summary ----
print('=== L3 test case generated ===')
print(f'  Directory : {OUT}')
print(f'  Grid      : {nx}x{ny} cells, dx=dy={dx} m')
print(f'  Domain    : {nx*dx} m x {ny*dy} m')
print(f'  Obstacle  : x=[18,22] m, y=[8,12] m (dry, ne_layer=0)')
print(f'  dzs       : {zs_up-zs_dn:.3f} m over {nx*dx} m -> S={((zs_up-zs_dn)/(nx*dx)):.2e}')
print('  tau_ce    : 0.30 Pa,  M_ero: 3e-4 kg/m2/s')
print(f'  Duration  : {T_sim:.0f} s')
if _args.xbeach is not None:
    exe = _args.xbeach.resolve()
    print()
    print('Running:', exe)
    subprocess.run([str(exe)], cwd=OUT, check=True)
