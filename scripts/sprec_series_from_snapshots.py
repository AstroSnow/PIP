#!/usr/bin/env python3
"""Rebuild out/timeseries.dat (columns of TS_rot.f90) from the snapshots of a sprec run that has none
(runs from before the time-series output). Cumulative radiated energy and heating are integrated over
the snapshot interval (trapezoid), so they are coarser than the code's.

columns: t E_th E_kin E_mag E_ion net_source_cum heating_cum radiated_cum Psi_up Psi_lo Phi_open
usage:   python3 sprec_series_from_snapshots.py RUN [--out FILE] [--every N]
default output RUN/out/timeseries_snap.dat (never overwrites the code's timeseries.dat)"""
import argparse, glob, os
import numpy as np
import h5py

p = argparse.ArgumentParser()
p.add_argument('run'); p.add_argument('--out', default=None); p.add_argument('--every', type=int, default=1)
a = p.parse_args()
out = a.out or os.path.join(a.run, 'out', 'timeseries_snap.dat')
if os.path.basename(out) == 'timeseries.dat':
    raise SystemExit('refusing to overwrite the code time series')

kB, eV = 1.380649e-23, 1.602176634e-19
Eev = np.array([13.598433, 3.399608, 1.510937, 0.849902, 0.543937])   # NIST, as the code
chi_He = (24.587387, 54.417760)


def setting(key):
    for l in open(os.path.join(a.run, 'setting.txt')):
        q = l.split(':')
        if len(q) > 1 and q[1].split(';')[0].strip() == key:
            return q[0].strip()


gm = 5 / 3
Tn = float(setting('T_norm').replace('d', 'e'))
el = (setting('nei_elements') or 'none').strip()
A_He = 0.085 if 'he' in el else 0.0
mfac = 1 + 4 * A_He
fb = int(setting('flag_nei_fb') or 0)
eunit = mfac * gm * kB * Tn                       # code energy per H atom [J]
fl = sorted(glob.glob(os.path.join(a.run, 'out', 't*.h5')))[::a.every]


def flux(h, m=3):
    """A_z as in TS_rot.spines: bottom-row integral of B_y along x, then column integrals of B_x"""
    bx = h['bx'][()][0, m:-m, m:-m].T; by = h['by'][()][0, m:-m, m:-m].T     # [x, y]
    x = h['xgrid'][()].ravel()[m:-m]; y = h['ygrid'][()].ravel()[m:-m]
    dx = np.diff(x); dy = np.diff(y)
    inc = np.concatenate([[0.0], 0.5 * (by[:-1, 0] + by[1:, 0]) * dx])
    a0 = -np.cumsum(inc)
    col = np.concatenate([np.zeros((bx.shape[0], 1)), np.cumsum(0.5 * (bx[:, :-1] + bx[:, 1:]) * dy, axis=1)], axis=1)
    A = a0[:, None] + col
    up = (y > 2.5) & (y < 7.5); lo = (y > -7.5) & (y < -2.5)
    aup = A[:, up].min(axis=1); alo = A[:, lo].max(axis=1)
    return aup.max() - aup.min(), alo.max() - alo.min(), alo.min() - aup.max()


rows = []
for f in fl:
    h = h5py.File(f, 'r'); m = 3
    s = lambda k: h[k][()][0, m:-m, m:-m]
    dxy = np.median(np.diff(h['xgrid'][()].ravel())) * np.median(np.diff(h['ygrid'][()].ravel()))
    r = s('ro_p'); kin = 0.5 * (s('mx_p') ** 2 + s('my_p') ** 2 + s('mz_p') ** 2) / r
    mag = 0.5 * (s('bx') ** 2 + s('by') ** 2 + s('bz') ** 2)
    eth = s('en_p') - kin - mag
    # potential energy per volume (code units): sum of tracer densities x energies / energy unit
    ep = sum(s('nh%d' % (k + 1)) * (Eev[0] - Eev[k]) for k in range(5)) + s('nhii') * Eev[0]
    if A_He > 0 and 'he1' in h:
        ep = ep + s('he2') * chi_He[0] + s('he3') * (chi_He[0] + chi_He[1])
    ep = ep * eV / eunit
    if fb < 1:
        ep = ep * 0.0          # passive tracers: the ionisation energy is not part of the gas energy
    # radiative loss in code units: Q_nei [W m^-3] -> code power density n0 eunit / t0
    n0 = float(setting('n_norm').replace('d', 'e')); L0 = float(setting('L_norm').replace('d', 'e'))
    t0 = L0 / np.sqrt(gm * kB * Tn / 1.67262192e-27)
    loss = -(s('Q_nei') if 'Q_nei' in h else np.zeros_like(r)) / (n0 * eunit / t0)
    rows.append([float(h['time'][()].ravel()[0]), eth.sum() * dxy, kin.sum() * dxy, mag.sum() * dxy, ep.sum() * dxy,
                 loss.sum() * dxy, *flux(h)])
    print('%s t=%.2f' % (os.path.basename(f), rows[-1][0]), flush=True)

R = np.array(rows)
t = R[:, 0]; L = R[:, 5]
heat = L[0]                                                   # uniform heating = initial losses
rad = np.concatenate([[0.0], np.cumsum(0.5 * (L[1:] + L[:-1]) * np.diff(t))])
hc = heat * (t - t[0])
with open(out, 'w') as fo:
    fo.write('# PIP time series rebuilt from the snapshots (sprec_series_from_snapshots.py); cumulative columns\n')
    fo.write('# trapezoid over the snapshot interval; heating = initial losses (uniform). radiated = heating - net.\n')
    fo.write('# t  E_th  E_kin  E_mag  E_ion  net_source_cum  heating_cum  radiated_cum  Psi_up  Psi_lo  Phi_open\n')
    for i in range(len(t)):
        fo.write('%14.6f' % t[i] + ''.join(' %17.9E' % v for v in (R[i, 1], R[i, 2], R[i, 3], R[i, 4], hc[i] - rad[i], hc[i], rad[i],
                                                               R[i, 6], R[i, 7], R[i, 8])) + '\n')
print('wrote', out)
