#!/usr/bin/env python3
"""Plots of the 1D slow-shock comparison (scripts/paper_shocks.sh): two-fluid PIP (n-level H) against
single-fluid NEI (H, H+He) and ideal MHD, for each radiation set-up and end time.

usage: python3 paper_shocks_analysis.py [--runs shock_runs] [--out shock_runs/plots] [--time-index -1]

For every (radiation, t_end): shocks_<rad>_t<t_end>.png with profiles against the self-similar
coordinate x/t (field-reversal Riemann problem): total density, v_x (two-fluid: ions solid, neutrals
dashed), temperature (two-fluid: neutrals and plasma), hydrogen ionisation fraction, B_y.
Temperatures: NEI from T_nei; two-fluid from p/rho of each fluid relative to the initial state
(T0 from units.txt / T_norm); ideal MHD fully ionised, T = T_norm 0.5 gamma p/rho.
summary.txt: maximum T, maximum ionisation fraction and total density compression per run.
"""
import argparse, glob, os, re
import numpy as np, h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

p = argparse.ArgumentParser()
p.add_argument('--runs', default='shock_runs')
p.add_argument('--out', default=None)
p.add_argument('--time-index', type=int, default=-1, help='output to plot (default: the last)')
a = p.parse_args()
out = a.out or os.path.join(a.runs, 'plots')
os.makedirs(out, exist_ok=True)
gm = 5.0 / 3.0
MODELS = ['tf', 'neih', 'neihhe', 'ideal']
LABEL = {'tf': 'two-fluid (n-level H)', 'neih': 'NEI, H', 'neihhe': 'NEI, H+He', 'ideal': 'ideal MHD'}
COL = {'tf': '#1f77b4', 'neih': '#d62728', 'neihhe': '#ff7f0e', 'ideal': '#7f7f7f'}

def setting(d, key):
    for line in open(os.path.join(d, 'setting.txt')):
        m = re.match(r'^\s*([^:]+):' + key + r';', line)
        if m: return m.group(1).strip()
    return None

def sq(h, k):
    return np.squeeze(h[k][()]) if k in h else None

def v0_of(d):
    """velocity unit [km/s] of a run: NEI/ideal sqrt(gamma k T_norm/m_p); two-fluid from the probe units"""
    if setting(d, 'flag_eqs') == 'PIP':
        rad = re.search(r'_(rad\d)_', os.path.basename(d)).group(1)
        u = open(os.path.join(os.path.dirname(d), 'probe_' + rad, 'units.txt')).readline()
        return float(re.search(r'V0=(\S+)', u).group(1)) / 1e3
    Tn = float(setting(d, 'T_norm').replace('d', 'e'))
    return np.sqrt(gm * 1.380649e-23 * Tn / 1.67262192e-27) / 1e3

def kin(h, ro, f):
    """kinetic energy density of fluid f ('p' or 'n'), all three momentum components
    (the field reversal drives v_y as well as v_x)"""
    return 0.5 * sum(sq(h, 'm%s_%s' % (c, f)) ** 2 for c in 'xyz') / ro

def load(d, idx):
    fs = sorted(glob.glob(os.path.join(d, 'out', 't*.h5')))
    if not fs: return None
    h = h5py.File(fs[idx], 'r'); h0 = h5py.File(fs[0], 'r')
    t = float(h['time'][()]); x = np.squeeze(h['xgrid'][()]); ins = slice(3, -3)
    v0 = v0_of(d)
    r = dict(t=t, xi=x[ins] / max(t, 1e-30) * v0, by=sq(h, 'by')[ins])   # x/t in km/s
    if 'ro_n' in h:          # two-fluid
        rn, rp = sq(h, 'ro_n'), sq(h, 'ro_p')
        pn = (gm - 1) * (sq(h, 'en_n') - kin(h, rn, 'n'))
        pp = (gm - 1) * (sq(h, 'en_p') - kin(h, rp, 'p') - 0.5 * (sq(h, 'bx') ** 2 + sq(h, 'by') ** 2 + sq(h, 'bz') ** 2))
        rn0, rp0 = sq(h0, 'ro_n')[5], sq(h0, 'ro_p')[5]
        pn0 = (gm - 1) * sq(h0, 'en_n')[5]
        pp0 = (gm - 1) * (sq(h0, 'en_p')[5] - 0.5 * (sq(h0, 'bx')[5] ** 2 + sq(h0, 'by')[5] ** 2 + sq(h0, 'bz')[5] ** 2))
        T0 = float(setting(d, 'T_norm').replace('d', 'e'))
        r.update(rho=(rn + rp)[ins], vx=(sq(h, 'mx_p') / rp)[ins], vxn=(sq(h, 'mx_n') / rn)[ins],
                 T=(T0 * (pp / rp) / (pp0 / rp0))[ins], Tn=(T0 * (pn / rn) / (pn0 / rn0))[ins],
                 xion=(rp / (rn + rp))[ins])
    else:
        ro = sq(h, 'ro_p')
        r.update(rho=ro[ins], vx=(sq(h, 'mx_p') / ro)[ins])
        if 'T_nei' in h:
            r.update(T=sq(h, 'T_nei')[ins], xion=(sq(h, 'nhii') / ro)[ins])
        else:
            pr = (gm - 1) * (sq(h, 'en_p') - kin(h, ro, 'p') - 0.5 * (sq(h, 'bx') ** 2 + sq(h, 'by') ** 2 + sq(h, 'bz') ** 2))
            Tn = float(setting(d, 'T_norm').replace('d', 'e'))
            npart = float((setting(d, 'nei_passive_n') or '0').replace('d', 'e')) or 2.0   # particles per H (2: fully ionised)
            r.update(T=(Tn * gm * pr / ro / npart)[ins], xion=np.ones_like(ro[ins]))
    return r

runs = {}
for d in sorted(glob.glob(os.path.join(a.runs, 'shock_*_rad*_t*'))):
    m = re.match(r'shock_(\w+?)_(rad\d)_t([0-9.e+]+)$', os.path.basename(d))
    if m: runs[(m.group(1), m.group(2), float(m.group(3)))] = d
summ = open(os.path.join(out, 'summary.txt'), 'w')
summ.write('%-7s %-5s %8s | %10s %10s %10s %10s\n' % ('model', 'rad', 't_end', 't_out', 'max T', 'max x_ion', 'max rho'))
for rad in sorted({k[1] for k in runs}):
    for te in sorted({k[2] for k in runs if k[1] == rad}):
        fig, ax = plt.subplots(5, 1, figsize=(9, 15), sharex=True)
        for mdl in MODELS:
            if (mdl, rad, te) not in runs: continue
            r = load(runs[(mdl, rad, te)], a.time_index)
            if r is None: continue
            c = COL[mdl]; lab = LABEL[mdl]
            ax[0].plot(r['xi'], r['rho'], color=c, lw=1.6, label=lab)
            ax[1].plot(r['xi'], r['vx'], color=c, lw=1.6)
            if 'vxn' in r: ax[1].plot(r['xi'], r['vxn'], '--', color=c, lw=1.2)
            ax[2].plot(r['xi'], r['T'], color=c, lw=1.6)
            if 'Tn' in r: ax[2].plot(r['xi'], r['Tn'], '--', color=c, lw=1.2)
            ax[3].semilogy(r['xi'], np.maximum(r['xion'], 1e-8), color=c, lw=1.6)
            ax[4].plot(r['xi'], r['by'], color=c, lw=1.6)
            summ.write('%-7s %-5s %8.0f | %10.3f %10.0f %10.4f %10.3f\n' % (mdl, rad, te, r['t'], np.max(r['T']),
                       np.max(r['xion']), np.max(r['rho'])))
        ax[0].set_ylabel(r'$\rho$ (total)'); ax[0].legend(fontsize=8, frameon=False)
        ax[0].set_title('field-reversal Riemann problem, %s, t = %g (collision times)' % (rad, te))
        ax[1].set_ylabel(r'$v_x$ (two-fluid: ions solid, neutrals dashed)')
        ax[2].set_ylabel('T [K] (two-fluid: plasma solid, neutrals dashed)')
        ax[3].set_ylabel('H ionisation fraction'); ax[4].set_ylabel(r'$B_y$'); ax[4].set_xlabel('x / t  [km s$^{-1}$]')
        for x in ax: x.grid(color='#e6e6e6')
        fig.tight_layout(); fig.savefig(os.path.join(out, 'shocks_%s_t%g.png' % (rad, te)), dpi=110); plt.close(fig)
summ.close()
print(open(os.path.join(out, 'summary.txt')).read())
print('plots written to', out)
