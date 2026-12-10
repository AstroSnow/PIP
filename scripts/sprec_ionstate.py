#!/usr/bin/env python3
"""Ionisation state of the NEI reconnection run (sprec_nei) against equilibrium: which gas is
over-ionised (n_e above the equilibrium value at its temperature: recombination lagging, e.g.
heated gas that has cooled) or under-ionised (ionisation lagging, e.g. freshly heated gas).

usage:  python3 sprec_ionstate.py --run sprec_runs/sprec_nei_N1024 [--out DIR] [--times 20,40]
                                  [--every 1] [--table atomic/radloss_nei_h_he.dat]

For every output (or every --every-th): r = n_e / n_e,eq(T, from the equilibrium table
n_e/n_H(T); density independent here) in each cell, and
  ionstate_series.png   mass fractions with r > 2, r > 10 (over-ionised) and r < 1/2, r < 1/10
                        (under-ionised), and the largest r, against time
  ionstate_t<t>.png     (T, n_e/n_H) histogram of all cells (mass weighted) with the equilibrium
                        curve, and maps of log10 r and T, at the chosen times
  ionstate.txt          the numbers
"""
import argparse, glob, os, re
import numpy as np, h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

p = argparse.ArgumentParser()
p.add_argument('--run', required=True)
p.add_argument('--out', default=None)
p.add_argument('--times', default=None, help='comma list of times [t0] for the histograms and maps')
p.add_argument('--every', type=int, default=1)
p.add_argument('--table', default=None)
a = p.parse_args()
out = a.out or os.path.join(a.run, 'ionstate')
os.makedirs(out, exist_ok=True)
tabf = a.table or os.path.join(a.run, 'atomic', 'radloss_nei_h_he.dat')
if not os.path.exists(tabf):
    tabf = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'atomic', 'radloss_nei_h_he.dat')
tab = np.loadtxt(tabf); _, iu = np.unique(tab[:, 0], return_index=True); tab = tab[iu]
lT, qeq = tab[:, 0], tab[:, 5]
def q_eq(T): return np.interp(np.log10(np.maximum(T, 10 ** lT[0])), lT, qeq)

log = open(os.path.join(a.run, 'log.txt')).read()
m = re.search(r't0\[s\]=\s*(\S+)', log); t0 = float(m.group(1)) if m else 1.0
m = re.search(r'n0\[m\^-3\]=\s*(\S+)', log); n0 = float(m.group(1)) if m else 1e17
files = sorted(glob.glob(os.path.join(a.run, 'out', 't*.h5')))[::a.every]
if not files:
    raise SystemExit('no outputs in %s/out' % a.run)

def load(f):
    h = h5py.File(f, 'r')
    x = h['xgrid'][()].ravel(); y = h['ygrid'][()].ravel()
    ix = np.where((x > -10) & (x < 10))[0]; iy = np.where((y > -10) & (y < 10))[0]
    g = lambda k: np.squeeze(h[k][()])[np.ix_(iy, ix)]
    d = dict(t=h['time'][()].ravel()[0], x=x[ix], y=y[iy], ro=g('ro_p'), T=g('T_nei'), ne=g('ne_nei'))
    h.close()
    d['q'] = d['ne'] / (d['ro'] * n0); d['r'] = d['q'] / q_eq(d['T'])
    return d

rows = []
summ = open(os.path.join(out, 'ionstate.txt'), 'w')
def say(s):
    print(s); summ.write(s + '\n')
say('# run %s; r = n_e/n_e,eq(T); mass fractions' % a.run)
say('%8s %8s | %9s %9s %9s %9s | %10s %10s | %8s %8s' % ('t[t0]', 't[s]', 'r>2', 'r>10', 'r<1/2', 'r<1/10',
    'max r', 'T(max r)', 'max T', 'min T'))
for f in files:
    d = load(f); w = d['ro'] / d['ro'].sum(); r = d['r']
    k = np.unravel_index(np.argmax(r), r.shape)
    row = [d['t'], d['t'] * t0, w[r > 2].sum(), w[r > 10].sum(), w[r < 0.5].sum(), w[r < 0.1].sum(),
           r.max(), d['T'][k], d['T'].max(), d['T'].min()]
    rows.append(row)
    say('%8.2f %8.1f | %9.2e %9.2e %9.2e %9.2e | %10.3g %10.0f | %8.0f %8.0f' % tuple(row))
R = np.array(rows)

fig, ax = plt.subplots(2, 1, figsize=(9, 8), sharex=True)
for j, (lab, c, ls) in enumerate([('r > 2', '#d62728', '-'), ('r > 10', '#d62728', '--'),
                                  ('r < 1/2', '#1f77b4', '-'), ('r < 1/10', '#1f77b4', '--')]):
    ax[0].semilogy(R[:, 1], np.maximum(R[:, 2 + j], 1e-8), ls, color=c, lw=2, label=lab)
ax[0].set_ylabel('mass fraction'); ax[0].set_ylim(1e-7, 1.5)
ax[0].legend(frameon=False, fontsize=9, ncol=2)
ax[0].set_title('over-ionised (red) and under-ionised (blue) gas, r = n$_e$/n$_{e,eq}$(T)')
ax[1].semilogy(R[:, 1], R[:, 6], 'k', lw=2, label='max r')
ax[1].set_ylabel('max r'); ax[1].set_xlabel('t [s]')
for x in ax: x.grid(color='#e6e6e6', which='both')
fig.tight_layout(); fig.savefig(os.path.join(out, 'ionstate_series.png'), dpi=120); plt.close(fig)

tall = R[:, 0]
tsel = [float(v) for v in a.times.split(',')] if a.times else list(np.unique(np.round(np.linspace(tall[-1] / 4, tall[-1], 4), 2)))
Tg = np.logspace(3.8, 5.3, 300)
for ts in tsel:
    d = load(files[int(np.argmin(abs(tall - ts)))])
    fig, ax = plt.subplots(1, 3, figsize=(18, 5.6))
    H, xe, ye = np.histogram2d(np.log10(d['T']).ravel(), np.log10(np.maximum(d['q'], 1e-8)).ravel(), bins=[150, 150],
                               weights=d['ro'].ravel(), range=[[3.8, 5.3], [-5, 0.3]])
    ax[0].pcolormesh(10 ** xe, 10 ** ye, np.log10(np.maximum(H.T, 1e-30)), cmap='Greys', vmin=np.log10(H.max()) - 6)
    ax[0].plot(Tg, q_eq(Tg), color='#d62728', lw=2, label='equilibrium')
    ax[0].set_xscale('log'); ax[0].set_yscale('log'); ax[0].set_xlabel('T [K]'); ax[0].set_ylabel('n$_e$/n$_H$')
    ax[0].set_title('all cells, mass weighted (above the red curve: over-ionised)'); ax[0].legend(frameon=False)
    ext = [d['x'][0], d['x'][-1], d['y'][0], d['y'][-1]]
    im = ax[1].imshow(np.log10(d['r']), origin='lower', extent=ext, cmap='RdBu_r', vmin=-3, vmax=3)
    fig.colorbar(im, ax=ax[1], label='log$_{10}$ n$_e$/n$_{e,eq}$(T)'); ax[1].set_title('t = %.1f t0 = %.0f s' % (d['t'], d['t'] * t0))
    im = ax[2].imshow(d['T'], origin='lower', extent=ext, cmap='inferno')
    fig.colorbar(im, ax=ax[2], label='T [K]')
    for x in ax[1:]: x.set_xlabel('x [L0]'); x.set_ylabel('y [L0]')
    fig.tight_layout(); fig.savefig(os.path.join(out, 'ionstate_t%05.1f.png' % d['t']), dpi=110); plt.close(fig)
say('plots written to ' + out)
summ.close()
