#!/usr/bin/env python3
"""Plots of the heating-pulse scan (scripts/nei_pulse_scan.sh): over-ionisation of NEI gas.

usage:  python3 nei_pulse_analysis.py [--runs pulse_runs] [--out pulse_runs/plots]

At the pulse centre (x = 0) of every run (density n_H, pulse T_peak; NEI and equilibrium):
  centre_T<Tp>.png     T(t); n_e/n_H with the equilibrium value at the same T (dotted);
                       the losses relative to the equilibrium losses at the same T and density,
                       Q / [n_e,eq(T) n_H Lambda(T)] (1 = equilibrium; > 1 over-ionised gas)
  phase_T<Tp>.png      path in the (T, n_e/n_H) plane with the equilibrium curve: above it the gas
                       is over-ionised (recombination lagging), below under-ionised
  losses_T<Tp>.png     -Q/n_H^2 of every cell of the NEI runs (all outputs) on the equilibrium curve
  summary.txt          per run: peak T, peak n_e/n_H, the largest over-ionisation (n_e / n_e,eq(T)),
                       the time spent with n_e > 2 n_e,eq(T) after the pulse, the state at the end
                       (T, n_e/n_H, n_e/n_e,eq) and the energy radiated by the box
The equilibrium curve is atomic/radloss_nei_h_he.dat (n_e/n_H and Lambda; density independent
to <1% for 1e15-1e18 m^-3 without a radiation field).
"""
import argparse, glob, os, re
import numpy as np, h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

p = argparse.ArgumentParser()
p.add_argument('--runs', default='pulse_runs')
p.add_argument('--out', default=None)
a = p.parse_args()
out = a.out or os.path.join(a.runs, 'plots')
os.makedirs(out, exist_ok=True)

runs = {}
for d in sorted(glob.glob(os.path.join(a.runs, 'pulse_*_n*_T*'))):
    m = re.match(r'pulse_(\w+?)_n([0-9.e+]+)_T([0-9.e+]+)$', os.path.basename(d))
    if m and glob.glob(os.path.join(d, 'out', 't*.h5')):
        runs[(m.group(1), float(m.group(2)), float(m.group(3)))] = d
if not runs:
    raise SystemExit('no runs in %s' % a.runs)
dens = sorted({k[1] for k in runs}); tps = sorted({k[2] for k in runs})
tabf = None
for d in runs.values():
    if os.path.exists(os.path.join(d, 'atomic', 'radloss_nei_h_he.dat')):
        tabf = os.path.join(d, 'atomic', 'radloss_nei_h_he.dat'); break
tab = np.loadtxt(tabf); _, iu = np.unique(tab[:, 0], return_index=True); tab = tab[iu]
lT, Lam, qeq = tab[:, 0], tab[:, 1], tab[:, 5]
def q_eq(T): return np.interp(np.log10(T), lT, qeq)
def lam(T): return 10 ** np.interp(np.log10(T), lT, np.log10(np.maximum(Lam, 1e-300)))

def t0_of(d):
    m = re.search(r't0\[s\]=\s*(\S+)', open(os.path.join(d, 'log.txt')).read())
    return float(m.group(1)) if m else 2.7339

def load(d, n0):
    """centre time series and box integrals"""
    t0 = t0_of(d); rows = []; cells = []
    for f in sorted(glob.glob(os.path.join(d, 'out', 't*.h5'))):
        h = h5py.File(f, 'r'); x = h['xgrid'][()].ravel(); g = lambda k: np.squeeze(h[k][()])
        ins = (x > x.min() + 1e-9) & (x < x.max() - 1e-9)
        i = int(np.argmin(abs(x))); ro = g('ro_p'); T = g('T_nei'); ne = g('ne_nei'); Q = -g('Q_nei')
        dx = (x[1] - x[0]) * 1e5                                   # m (L0 = 100 km)
        nH = ro * n0
        Qeq = q_eq(T) * nH ** 2 * lam(T)
        rows.append([h['time'][()] * t0, T[i], ne[i] / nH[i], q_eq(T[i]), Q[i] / max(Qeq[i], 1e-300), ro[i],
                     np.sum(Q[ins]) * dx, np.sum(Qeq[ins]) * dx, T.max()])
        cells.append((T[ins], Q[ins] / nH[ins] ** 2))
        h.close()
    return np.array(rows), cells

D = {k: load(d, k[1]) for k, d in runs.items()}
col = dict(zip(dens, plt.get_cmap('viridis')(np.linspace(0.05, 0.85, len(dens)))))
summ = open(os.path.join(out, 'summary.txt'), 'w')
def say(s):
    print(s); summ.write(s + '\n')
say('%-6s %8s %8s | %9s %8s %11s %13s %12s | %8s %8s %7s %10s | %12s' % ('case', 'n_H', 'T_peak', 'max T', 'max ne/nH',
    'max ne/ne_eq', 't(ne>2ne_eq)', 'loss/eq max', 't_end[s]', 'T_end', 'ne/nH', 'ne/ne_eq', 'E_rad [J/m2]'))
for k in sorted(D):
    r, _ = D[k]; t = r[:, 0]; ratio = r[:, 2] / np.maximum(r[:, 3], 1e-30)
    post = t > 2 * (t[1] if len(t) > 1 else 0)
    over = post & (ratio > 2)
    # time with n_e > 2 n_e,eq after the first outputs (trapezoid on the output times)
    tover = np.sum(np.diff(t)[over[1:]]) if over.any() else 0.0
    Erad = np.trapz(r[:, 6], t)
    say('%-6s %8.0e %8.0e | %9.0f %8.4f %11.1f %12.1fs %12.1f | %8.0f %8.0f %7.4f %10.1f | %12.4e' % (k[0], k[1], k[2],
        r[:, 8].max(), r[:, 2].max(), ratio[post].max() if post.any() else np.nan, tover,
        r[post, 4].max() if post.any() else np.nan, t[-1], r[-1, 1], r[-1, 2], ratio[-1], Erad))
    if over.any() and over[-1]:
        say('       (still over-ionised at the end of the run: t(ne>2ne_eq) is a lower limit)')

for tp in tps:
    #---- centre time series
    fig, ax = plt.subplots(3, 1, figsize=(9, 12), sharex=True)
    for n in dens:
        for c, ls in (('nei', '-'), ('eqnei', '--')):
            if (c, n, tp) not in D: continue
            r, _ = D[(c, n, tp)]; t = np.maximum(r[:, 0], 1e-2)
            lab = '%s, n$_H$ = %.0e m$^{-3}$' % ('NEI' if c == 'nei' else 'equilibrium', n)
            ax[0].semilogx(t, r[:, 1], ls, color=col[n], lw=2, label=lab)
            ax[1].loglog(t, r[:, 2], ls, color=col[n], lw=2)
            if c == 'nei':
                ax[1].loglog(t, r[:, 3], ':', color=col[n], lw=1.2)
                ax[2].loglog(t, r[:, 4], ls, color=col[n], lw=2)
    ax[0].set_ylabel('T at x = 0 [K]'); ax[0].legend(fontsize=7, ncol=2, frameon=False)
    ax[0].set_title('heating pulse to T$_{peak}$ = %.0e K: pulse centre' % tp)
    ax[1].set_ylabel('n$_e$/n$_H$ (dotted: equilibrium at the same T)')
    ax[2].set_ylabel('NEI losses / equilibrium losses at the same T, n'); ax[2].axhline(1, color='k', lw=0.6)
    ax[2].set_xlabel('t [s]')
    for x in ax: x.grid(color='#e6e6e6', which='both')
    fig.tight_layout(); fig.savefig(os.path.join(out, 'centre_T%.0e.png' % tp), dpi=120); plt.close(fig)

    #---- phase plane
    fig, ax = plt.subplots(figsize=(8, 6))
    Tg = np.logspace(3.85, 5.2, 300)
    ax.loglog(Tg, q_eq(Tg), 'k', lw=2.5, label='equilibrium', zorder=5)
    for n in dens:
        for c, ls in (('nei', '-'), ('eqnei', '--')):
            if (c, n, tp) not in D: continue
            r, _ = D[(c, n, tp)]
            ax.loglog(r[:, 1], r[:, 2], ls, color=col[n], lw=1.8,
                      label='%s, n$_H$ = %.0e' % ('NEI' if c == 'nei' else 'equilibrium', n))
            ax.plot(r[-1, 1], r[-1, 2], 'o', color=col[n], ms=5)
    ax.set_xlabel('T [K]'); ax.set_ylabel('n$_e$/n$_H$ at x = 0')
    ax.set_ylim(1e-5, 2); ax.set_xlim(7e3, 1.6e5)
    ax.set_title('path of the pulse centre (dot: end); above the curve: over-ionised')
    ax.legend(fontsize=7, frameon=False); ax.grid(color='#e6e6e6', which='both')
    fig.tight_layout(); fig.savefig(os.path.join(out, 'phase_T%.0e.png' % tp), dpi=120); plt.close(fig)

    #---- losses of all cells (NEI) on the equilibrium curve per n_H^2
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.loglog(Tg, lam(Tg) * q_eq(Tg), 'k', lw=2.5, label='equilibrium', zorder=5)
    for n in dens:
        if ('nei', n, tp) not in D: continue
        _, cells = D[('nei', n, tp)]
        TT = np.concatenate([cc[0] for cc in cells]); LL = np.concatenate([cc[1] for cc in cells])
        k = np.random.default_rng(1).choice(TT.size, min(30000, TT.size), replace=False)
        ax.scatter(TT[k], LL[k], s=1.5, color=col[n], alpha=0.3, rasterized=True, label='NEI, n$_H$ = %.0e' % n)
    ax.set_xlabel('T [K]'); ax.set_ylabel('-Q / n$_H^2$  [W m$^3$]'); ax.set_xlim(7e3, 1.6e5); ax.set_ylim(1e-42, 1e-34)
    ax.set_title('NEI losses, every cell and output (T$_{peak}$ = %.0e K)' % tp)
    leg = ax.legend(fontsize=8, frameon=False)
    for hdl in getattr(leg, 'legend_handles', None) or leg.legendHandles:
        if hasattr(hdl, 'set_sizes'): hdl.set_sizes([20])
    ax.grid(color='#e6e6e6', which='both')
    fig.tight_layout(); fig.savefig(os.path.join(out, 'losses_T%.0e.png' % tp), dpi=120); plt.close(fig)
say('plots written to ' + out)
summ.close()
