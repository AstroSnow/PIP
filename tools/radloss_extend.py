#!/usr/bin/env python3
"""Extend a CHIANTI loss table (atomic/make_radloss.sh) below its first temperature (log T = 4.0,
the start of chianti.ioneq) with the PIP NEI-model equilibrium curve (tools/nei_lambda.py from a
nei_tscan run), scaled to join continuously: below the join both Lambda and n_e/n_H are the
NEI-model values times the ratio CHIANTI/NEI at the join temperature (as radloss_h_he_ext.dat).

usage: radloss_extend.py chianti_table nei_table outfile
"""
import sys
import numpy as np

chf, nef, out = sys.argv[1], sys.argv[2], sys.argv[3]
hdr = [l.rstrip('\n') for l in open(chf) if l.startswith('#')]
c = np.loadtxt(chf); n = np.loadtxt(nef)
_, i = np.unique(n[:, 0], return_index=True); n = n[i]
lT0 = c[0, 0]
sL = c[0, 1] / 10 ** np.interp(lT0, n[:, 0], np.log10(n[:, 1]))
sQ = c[0, 5] / np.interp(lT0, n[:, 0], n[:, 5])
low = n[n[:, 0] < lT0 - 1e-6]
with open(out, 'w') as f:
    for l in hdr[:-1]:
        f.write(l + '\n')
    f.write('# Below log T = %.2f (the start of chianti.ioneq): the PIP NEI-model equilibrium curve (%s)\n' % (lT0, nef.split('/')[-1]))
    f.write('# scaled to join at log T = %.2f: Lambda x %.4f, n_e/n_H x %.4f (component columns: total only).\n' % (lT0, sL, sQ))
    f.write(hdr[-1] + '\n')
    for r in low:
        f.write('%8.4f%14.5e%14.5e%14.5e%14.5e%14.5e\n' % (r[0], r[1] * sL, 0.0, 0.0, 0.0, r[5] * sQ))
    for r in c:
        f.write('%8.4f%14.5e%14.5e%14.5e%14.5e%14.5e\n' % tuple(r))
print('wrote %s: %d rows below log T = %.2f (Lambda x %.4f, n_e/n_H x %.4f)' % (out, len(low), lT0, sL, sQ))
