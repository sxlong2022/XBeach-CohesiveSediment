import os

d = '/mnt/d/tmp/Xbeach/L1test'
os.makedirs(d, exist_ok=True)

# x.grd
with open(os.path.join(d, 'x.grd'), 'w') as f:
    f.write(' '.join(str(float(i)) for i in range(10)) + '\n')

# bed.dep  (depth=2m, posdwn=1)
with open(os.path.join(d, 'bed.dep'), 'w') as f:
    f.write(' '.join(['2.0']*10) + '\n')

# params.txt — all on separate lines, no inline comments after values
params_lines = [
    '%%% XBeach L1 Validation: Partheniades-Krone unit test',
    '%%% Flat 1D channel, no waves, cohesive bed',
    '',
    'xfile       = x.grd',
    'depfile     = bed.dep',
    'nx          = 9',
    'ny          = 0',
    'posdwn      = 1',
    'vardx       = 0',
    'dx          = 1.0',
    'dy          = 1.0',
    '',
    'wavemodel   = 1',
    'thetamin    = 0.0',
    'thetamax    = 0.0',
    'dtheta      = 10.0',
    '',
    'tstop       = 100.0',
    'CFL         = 0.7',
    '',
    'zs0         = 0.0',
    'wbctype     = 0',
    'back        = abs_1d',
    'left        = wall',
    'right       = abs_1d',
    '',
    'morphology  = 1',
    'morfac      = 1',
    '',
    'sedcal      = 1',
    'ngd         = 1',
    'D50         = 0.0002',
    'D90         = 0.0003',
    'rhos        = 1300.0',
    'por         = 0.4',
    '',
    'sedtype     = 1',
    'tau_ce      = 0.3',
    'M_ero       = 1.0e-4',
    'tau_cd      = 0.15',
    'ws_mud      = 5.0e-4',
    'tau_mw      = 0.0',
    'beta_tc     = 0.0',
    '',
    'bedfriccoef = 0.005',
    'bedfriction = cf',
    '',
    'tstart      = 0.0',
    'tintg       = 10.0',
    'nglobalvar  = 6',
    'zb',
    'zs',
    'ero_coh',
    'depo_coh',
    'tau_c_bed',
    'taubx',
]

with open(os.path.join(d, 'params.txt'), 'w') as f:
    f.write('\n'.join(params_lines) + '\n')

print('Files created:')
for fn in sorted(os.listdir(d)):
    print(' ', fn, os.path.getsize(os.path.join(d, fn)), 'bytes')
