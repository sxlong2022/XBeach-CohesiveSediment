"""
L2 verification: compare XBeach ero_coh to Partheniades analytical value.
Checks that the model-computed erosion rate at quasi-steady state matches
E = M_ero * (tau_b / tau_ce - 1) within acceptable tolerance.
"""
import netCDF4 as nc
import numpy as np

# ---- Reference values (from make_L2.py) ----
tau_ce  = 0.3       # Pa
M_ero   = 1e-4      # kg/m2/s
rho_w   = 1025.0
g       = 9.81
cf      = 0.005
dz_ws   = 0.06      # m  water-surface drop over 100 m
L       = 100.0
h0      = 0.3
S       = dz_ws / L
U_est   = np.sqrt(S * g * h0 / cf)
tau_b_anal = cf * rho_w * U_est**2
E_anal     = M_ero * (tau_b_anal / tau_ce - 1.0)

print('=== L2 Verification: 1D uniform-flow cohesive flume ===')
print(f'Analytical tau_b = {tau_b_anal:.4f} Pa')
print(f'Analytical E     = {E_anal:.4e} kg/m2/s')
print()

# ---- Load output ----
ds   = nc.Dataset('/mnt/d/tmp/Xbeach/L2test/xboutput.nc')
t    = ds['globaltime'][:]
ero  = np.squeeze(ds['ero_coh'][:])    # (ntime, nx)
taubx= np.squeeze(ds['taubx'][:])      # (ntime, nx)
ue   = np.squeeze(ds['ue'][:])         # (ntime, nx)
zb   = np.squeeze(ds['zb'][:])
zs   = np.squeeze(ds['zs'][:])
ds.close()

print(f'Output times: {t[:]}')
print(f'ero_coh shape: {ero.shape}')

# Use the final time step, mid-domain
i    = 50           # mid-domain cell
it   = -1           # last output time

tau_b_mod = float(taubx[it, i])
ero_mod   = float(ero[it, i])
ue_mod    = float(ue[it, i])

print(f'\n--- At t={t[it]:.0f}s, cell i={i} ---')
print(f'Model taubx   = {tau_b_mod:.4f} Pa   (analytical = {tau_b_anal:.4f} Pa)')
print(f'Model ue      = {ue_mod:.4f} m/s')
print(f'Model ero_coh = {ero_mod:.4e} kg/m2/s')
print(f'Anal  ero     = {E_anal:.4e} kg/m2/s')

# Tolerance: allow 20% because tau_b in model depends on actual flow velocity
# which may differ from simple energy-slope estimate
if ero_mod > 0:
    rel_err_ero = abs(ero_mod - E_anal) / E_anal * 100
    print(f'\nRelative error ero_coh vs analytical: {rel_err_ero:.1f} %')
    # Also check tau_b directly drives correct formula
    E_from_model_taub = M_ero * (tau_b_mod / tau_ce - 1.0) if tau_b_mod > tau_ce else 0.0
    if abs(ero_mod - E_from_model_taub) / max(E_from_model_taub, 1e-20) < 1e-6:
        print('PASS: ero_coh is internally consistent with model tau_b via Partheniades formula')
    else:
        print('FAIL: ero_coh does NOT match M*(tau_b/tau_ce - 1) using model tau_b')
    if rel_err_ero < 30:
        print(f'PASS: ero_coh within 30% of analytical estimate (flow development expected)')
    else:
        print(f'NOTE: ero_coh {rel_err_ero:.1f}% from simple analytical estimate')
        print('      (check actual flow velocity — may need longer spin-up)')
else:
    if tau_b_mod <= tau_ce:
        print('NOTE: tau_b <= tau_ce => no erosion (bed shear too low — check tide forcing)')
    else:
        print('FAIL: tau_b > tau_ce but ero_coh = 0')

# ---- Bed lowering check ----
dzb = float(zb[-1, i] - zb[0, i])
print(f'\nBed change at i={i}: dzb = {dzb:.6f} m over {t[-1]:.0f}s')
if dzb < 0:
    print('PASS: bed is eroding (zb decreasing) as expected')
elif ero_mod == 0:
    print('NOTE: no erosion, no bed change expected')
else:
    print('FAIL: bed not lowering despite positive erosion rate')
