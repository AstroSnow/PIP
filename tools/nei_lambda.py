#!/usr/bin/env python3
"""Equilibrium loss curve of the NEI atomic model from a nei_tscan run (first output):
Lambda(T) = -Q_nei/(n_e n_H) [W m^3], written in the format of atomic/radloss_h_he.dat
(log10T  Lambda  Lambda_ff  Lambda_fb  Lambda_bb  n_e/n_H; only the total is known here,
the component columns are 0).  usage: nei_lambda.py run_dir n_H[m^-3] outfile"""
import sys, glob, h5py, numpy as np
run, nH, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]
h = h5py.File(sorted(glob.glob(run + '/out/t*.h5'))[0], 'r')
ro = h['ro_p'][()].ravel(); T = h['T_nei'][()].ravel(); ne = h['ne_nei'][()].ravel(); Q = h['Q_nei'][()].ravel()
m = (ro > 0) & (np.abs(np.log10(T) - 3.7 - 0.05 * np.round((np.log10(T) - 3.7) / 0.05)) < 1e-3)
lgT = np.round(np.log10(T[m]), 4); lam = -Q[m] / (ne[m] * nH * ro[m]); nen = ne[m] / (nH * ro[m])
o = np.argsort(lgT); lgT, lam, nen = lgT[o], lam[o], nen[o]
keep = np.concatenate([[True], np.diff(lgT) > 1e-6])
with open(out, 'w') as f:
    f.write('# Equilibrium radiative loss of the PIP NEI atomic model (H 5 levels + continuum, He stages),\n')
    f.write('# optically thin, no radiation field (flag_rad=2, rad_dil=0), n_H = %.3e m^-3, losses = n_e n_H Lambda;\n' % nH)
    f.write('# from a nei_tscan run (%s) with tools/nei_lambda.py. Only the total is given (component columns 0).\n' % run)
    f.write('# log10T  Lambda  Lambda_ff  Lambda_fb  Lambda_bb [W m^3]  n_e/n_H\n')
    for a, b, c in zip(lgT[keep], lam[keep], nen[keep]):
        f.write('%8.4f %13.5e %13.5e %13.5e %13.5e %13.5e\n' % (a, b, 0.0, 0.0, 0.0, c))
print('wrote', out, keep.sum(), 'temperatures')
