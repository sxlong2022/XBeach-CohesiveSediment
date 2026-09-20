"""
L2 validation test case: 1D uniform-flow cohesive flume
Drives XBeach with a water-level slope to produce known tau_b,
then checks ero_coh matches Partheniades formula analytically.

Reference: Mehta & Partheniades (1982) order-of-magnitude validation.

Directory: /mnt/d/tmp/Xbeach/L2test/
"""
import os
import math

d = '/mnt/d/tmp/Xbeach/L2test'
os.makedirs(d, exist_ok=True)

# ---- Geometry ----
nx   = 99           # 100 cells => nx=99 intervals
dx   = 1.0          # [m]
L    = (nx+1)*dx    # 100 m
h0   = 0.3          # water depth [m]
zb0  = -h0          # bed at -0.3 m, water surface at 0.0

# ---- x grid ----
with open(os.path.join(d, 'x.grd'), 'w') as f:
    vals = [str(float(i*dx)) for i in range(nx+1)]
    f.write(' '.join(vals) + '\n')

# ---- bed depth (posdwn=1 => positive downward depth) ----
with open(os.path.join(d, 'bed.dep'), 'w') as f:
    vals = [str(h0)] * (nx+1)
    f.write(' '.join(vals) + '\n')

# ---- Estimate tau_b for chosen slope ----
rho_w  = 1025.0   # [kg/m3]
g      = 9.81     # [m/s2]
cf     = 0.005    # bed friction coefficient (same as params.txt)
# For quadratic friction: tau_b = cf * rho * U^2
# Depth-averaged U from S*g*h/cf ... use energy slope:
# S*g*h = cf*U^2  =>  U = sqrt(S*g*h/cf)
# zs_left > zs_right forces offshore-directed flow
dz_ws  = 0.06     # [m] water surface drop over L=100m => S = 6e-4
S      = dz_ws / L
U_est  = math.sqrt(S * g * h0 / cf)
tau_b_est = cf * rho_w * U_est**2
print(f'Estimated U = {U_est:.4f} m/s,  tau_b = {tau_b_est:.4f} Pa')

# ---- Analytical erosion rate ----
tau_ce = 0.3    # [Pa]
M_ero  = 1e-4   # [kg/m2/s]
if tau_b_est > tau_ce:
    E_anal = M_ero * (tau_b_est / tau_ce - 1.0)
else:
    E_anal = 0.0
print(f'Analytical E = {E_anal:.6e} kg/m2/s')

# ---- Tidal boundary: constant water-level slope via zs0 + tide files ----
# Use zs0=0 everywhere; drive flow with left/right water level BCs
# zs_left = +dz_ws/2,  zs_right = -dz_ws/2
zs_left  =  dz_ws / 2.0
zs_right = -dz_ws / 2.0

# tide time series: constant for 200s (tideloc=2: col1=sea side, col2=bay/back side)
# format: time  zs_sea  zs_bay
with open(os.path.join(d, 'tide.txt'), 'w') as f:
    f.write('0.0    %.6f  %.6f\n' % (zs_left, zs_right))
    f.write('200.0  %.6f  %.6f\n' % (zs_left, zs_right))
# ---- params.txt ----
params_lines = [
    '%%% XBeach L2 Validation: 1D uniform-flow cohesive flume',
    '',
    'xfile       = x.grd',
    'depfile     = bed.dep',
    'nx          = %d' % nx,
    'ny          = 0',
    'posdwn      = 1',
    'vardx       = 0',
    'dx          = %.1f' % dx,
    'dy          = 1.0',
    '',
    'wavemodel   = 1',
    'thetamin    = 0.0',
    'thetamax    = 0.0',
    'dtheta      = 10.0',
    '',
    'tstop       = 200.0',
    'CFL         = 0.7',
    '',
    '%%% Water level boundaries',
    'left        = abs_1d',
    'right       = abs_1d',
    'back        = abs_1d',
    'wbctype     = 0',
    'zs0         = 0.0',
    '',
    '%%% Tide forcing (constant water-level slope, tideloc=2)',
    'tideloc     = 2',
    'zs0file     = tide.txt',
    'paulrevere  = 0',
    '',
    '%%% Morphology',
    'morphology  = 1',
    'morfac      = 1',
    '',
    '%%% Sediment',
    'sedcal      = 1',
    'ngd         = 1',
    'D50         = 0.0002',
    'D90         = 0.0003',
    'rhos        = 1300.0',
    'por         = 0.4',
    '',
    '%%% Cohesive model',
    'sedtype     = 1',
    'tau_ce      = %.4f' % tau_ce,
    'M_ero       = %.2e' % M_ero,
    'tau_cd      = 0.15',
    'ws_mud      = 5.0e-4',
    'tau_mw      = 0.0',
    'beta_tc     = 0.0',
    '',
    '%%% Bed friction',
    'bedfriccoef = %.4f' % cf,
    'bedfriction = cf',
    '',
    '%%% Output',
    'tstart      = 0.0',
    'tintg       = 20.0',
    'nglobalvar  = 7',
    'zb',
    'zs',
    'ero_coh',
    'depo_coh',
    'tau_c_bed',
    'taubx',
    'ue',
]

with open(os.path.join(d, 'params.txt'), 'w') as f:
    f.write('\n'.join(params_lines) + '\n')

print('\nFiles created:')
for fn in sorted(os.listdir(d)):
    print(' ', fn, os.path.getsize(os.path.join(d, fn)), 'bytes')

print('\n--- Expected values for check_L2.py ---')
print(f'tau_b_est  = {tau_b_est:.6f} Pa')
print(f'E_anal     = {E_anal:.6e} kg/m2/s')
print(f'dz_ws      = {dz_ws} m (water surface drop over {L}m)')
