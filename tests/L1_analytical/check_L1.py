import netCDF4 as nc
import numpy as np

ds = nc.Dataset('/mnt/d/tmp/Xbeach/L1test/xboutput.nc')

ero   = ds['ero_coh'][:]   # (ntime, ny, nx)
taubx = ds['taubx'][:]
zb    = ds['zb'][:]
tauc  = ds['tau_c_bed'][:]
t_out = ds['globaltime'][:]

print('ero_coh shape:', ero.shape, '  (ntime, ny, nx)')
print('Times:', t_out[:])

# Squeeze ny=1 dimension -> (ntime, nx)
ero   = np.squeeze(ero,   axis=1)
taubx = np.squeeze(taubx, axis=1)
zb    = np.squeeze(zb,    axis=1)
tauc  = np.squeeze(tauc,  axis=1)

# Mid-domain cell
i = 5
print('')
print('=== L1 Verification: mid-domain cell i=%d ===' % i)
print('taubx  (final): %.6e Pa'        % taubx[-1, i])
print('tau_c  (final): %.6e Pa'        % tauc[-1, i])
print('ero_coh(final): %.6e kg/m2/s'   % ero[-1, i])
print('zb (t=0):       %.6f m'         % zb[0, i])
print('zb (final):     %.6f m'         % zb[-1, i])

# Analytical solution
tau_b   = float(taubx[-1, i])
tau_ce  = 0.3
M_ero   = 1e-4
rhos    = 1300.0
tstop   = float(t_out[-1])

if tau_b > tau_ce:
    E_anal = M_ero * (tau_b / tau_ce - 1.0)
    dzb_anal = -E_anal / rhos * tstop
else:
    E_anal = 0.0
    dzb_anal = 0.0

print('')
print('=== Analytical Solution ===')
print('tau_b used:      %.6e Pa'        % tau_b)
print('E_analytical:    %.6e kg/m2/s'   % E_anal)
print('dzb_analytical:  %.6e m (over %.1f s)' % (dzb_anal, tstop))
print('dzb_model:       %.6e m'          % (zb[-1,i] - zb[0,i]))
print('')
if E_anal > 0:
    err_ero = abs(float(ero[-1,i]) - E_anal) / E_anal * 100
    print('Relative error in ero_coh vs analytical: %.2f %%' % err_ero)
    if err_ero < 1.0:
        print('PASS: ero_coh matches analytical solution within 1%%')
    else:
        print('FAIL: discrepancy too large')
else:
    print('tau_b <= tau_ce: no erosion expected (E=0)')

ds.close()
