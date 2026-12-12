#!/usr/bin/env python3
"""Plots and comparison of the four sprec_nei reconnection runs (scripts/sprec_reconnection.sh):
ideal (ideal gas + CHIANTI loss curve), eqchi (equilibrium ionisation + CHIANTI), eqnei
(equilibrium ionisation + NEI-model curve), nei (non-equilibrium, self-consistent losses).

usage:  python3 sprec_analysis.py [--runs sprec_runs] [--N 1024] [--out sprec_runs/plots]
                                  [--times 10,20,40,60] [--sample 40000]

Writes (in --out):
  losscurve_nei.png  equilibrium loss curves (stationary: the NEI-model curve of eqnei and
                     the CHIANTI curve) with the actual losses of the NEI run as a scatter:
                     left  Lambda_eff = -Q/(n_e n_H) vs T, right -Q/n_H^2 vs T (includes n_e)
  total_losses.png   total radiative losses int(-Q) dA [W per m in z] vs time for all runs,
                     net cooling (losses - fixed heating) and the cumulative net radiated energy
  evolution.png      magnetic, kinetic, thermal energy, max T, max |v| vs time
  reconnection_rate.png  reconnected flux Psi(t) of each sheet and the reconnection rate dPsi/dt in units of
                     B0 v_A0 (code units): A_z from B (B_x = dA/dy, B_y = -dA/dx), the sheet spine A_c(x) =
                     extremum of A across each sheet (where B_x changes sign), Psi = max_x A_c - min_x A_c
                     (flux between the dominant X- and O-point; with plasmoids, the largest island)
  energy_budget.png  energy budget: changes of the thermal, kinetic, magnetic and ionisation/excitation
                     energy, and of thermal+kinetic+magnetic (E_tkm); loss rates: radiation, radiation
                     minus heating, the rate of energy locked into ionisation (feedback runs), the net
                     loss rate -dE_tkm/dt and -dE_th/dt; ratios of each run's loss rates to the
                     first run's (e.g. nei/ideal) when two or more runs are present
  maps_t<t>.png      T, x_p and -Q of the four runs at the chosen times
  summary.txt        numbers behind the plots
Times are in units of t0 = L0/V0 (from the logs); the plots show seconds.
"""
import argparse, glob, os, re
import numpy as np, h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.collections
from matplotlib.colors import LogNorm

CASES = ['ideal', 'eqchi', 'eqnei', 'nei']
FEEDBACK = {'ideal': False, 'eqchi': True, 'eqnei': True, 'nei': True}   # ionisation energy taken from the gas
EH = np.array([13.598433, 3.399608, 1.510937, 0.849902, 0.543937])         # H level binding energies [eV]
CHI_HE = [24.587, 54.418]                                                  # He I, He II ionisation [eV]
eV = 1.602176634e-19
LABEL = {'ideal': 'ideal gas + CHIANTI curve', 'eqchi': 'equilibrium ion. + CHIANTI curve',
         'eqnei': 'equilibrium ion. + NEI-model curve', 'nei': 'non-equilibrium (NEI)'}
COL = {'ideal': '#ec4647', 'eqchi': '#f2a600', 'eqnei': '#6a4ce2', 'nei': '#00b894'}
kB = 1.380649e-23

p = argparse.ArgumentParser()
p.add_argument('--runs', default='sprec_runs')
p.add_argument('--N', type=int, default=1024)
p.add_argument('--tag', default='', help='run-folder suffix (TAG of sprec_reconnection.sh)')
p.add_argument('--out', default=None)
p.add_argument('--times', default=None, help='comma list of times [t0] for maps and the scatter')
p.add_argument('--sample', type=int, default=40000, help='points per time in the loss-curve scatter')
a = p.parse_args()
out = a.out or os.path.join(a.runs, 'plots' + a.tag)
os.makedirs(out, exist_ok=True)

def rundir(c): return os.path.join(a.runs, 'sprec_%s_N%d%s' % (c, a.N, a.tag))

def units(c):
    log = open(os.path.join(rundir(c), 'log.txt')).read()
    g = lambda k: float(re.search(k + r'\s*=?\s*(\S+)', log).group(1))
    u = dict(t0=g(r't0\[s\]='), V0=g(r'V0\[m/s\]='), L0=g(r'L0\[m\]='), n0=g(r'n0\[m\^-3\]='), T0=g(r'T0\[K\]='))
    m = re.search(r'mass factor\s+(\S+)', log)
    u['mfac'] = float(m.group(1)) if m else 1.0
    u['e0'] = u['n0'] * u['mfac'] * (5.0 / 3.0) * kB * u['T0']        # energy density unit [J m^-3]
    m = re.search(r'fixed heating[^\n]*?(\d\.\d+E[-+]\d+)', log)
    u['heat'] = float(m.group(1)) if m else np.nan                     # [W m^-3]
    return u

def files(c): return sorted(glob.glob(os.path.join(rundir(c), 'out', 't*.h5')))

def load(f, keys):
    h = h5py.File(f, 'r')
    x = h['xgrid'][()].ravel(); y = h['ygrid'][()].ravel()
    ix = np.where((x > -10) & (x < 10))[0]; iy = np.where((y > -10) & (y < 10))[0]
    d = {'time': h['time'][()].ravel()[0], 'x': x[ix], 'y': y[iy]}
    for k in keys:
        if k in h: d[k] = np.squeeze(h[k][()])[np.ix_(iy, ix)]
    h.close()
    return d

def curve(name):
    t = np.loadtxt(name)
    _, i = np.unique(t[:, 0], return_index=True); t = t[i]
    return 10 ** t[:, 0], t[:, 1], t[:, 5]

present = [c for c in CASES if files(c)]
if not present:
    raise SystemExit('no runs found in %s (sprec_<case>_N%d)' % (a.runs, a.N))
U = {c: units(c) for c in present}
m = re.search(r'element\s+he:.*?n/n_H = (\S+),', open(os.path.join(rundir(present[0]), 'log.txt')).read())
U_he = float(m.group(1)) if m else 0.085
atomic = os.path.join(rundir(present[0]), 'atomic')
curves = {'NEI-model equilibrium (eqnei)': curve(os.path.join(atomic, 'radloss_nei_h_he.dat')),
          'CHIANTI H+He (ideal, eqchi)': curve(os.path.join(atomic, 'radloss_h_he_ext.dat'))}
summ = open(os.path.join(out, 'summary.txt'), 'w')
def say(s):
    print(s); summ.write(s + '\n')

#---- time series (all outputs of all runs)
keys = ['ro_p', 'mx_p', 'my_p', 'mz_p', 'en_p', 'bx', 'by', 'bz', 'T_nei', 'ne_nei', 'Q_nei', 'nhii',
        'nh1', 'nh2', 'nh3', 'nh4', 'nh5', 'he1', 'he2', 'he3']
def e_ion(d, n0):
    """ionisation + excitation energy density [J m^-3] from the tracers (levels n/n0; He stages per element)"""
    hk = [d[k] for k in ('nh1', 'nh2', 'nh3', 'nh4', 'nh5') if k in d]
    if not hk or 'nhii' not in d: return np.zeros_like(d['ro_p'])
    sH = sum(hk) + d['nhii']; nH = d['ro_p'] * n0
    e = sum(h * (EH[0] - EH[i]) for i, h in enumerate(hk)) + d['nhii'] * EH[0]
    e = e / sH * nH
    if all(k in d for k in ('he1', 'he2', 'he3')):
        sHe = d['he1'] + d['he2'] + d['he3']
        AHe = U_he
        e = e + AHe * nH * (d['he2'] * CHI_HE[0] + d['he3'] * (CHI_HE[0] + CHI_HE[1])) / sHe
    return e * eV
def flux_psi(d):
    """reconnected flux [B0 L0] of the upper (y ~ +5) and lower (y ~ -5) sheet"""
    x, y = d['x'], d['y']; dx = x[1] - x[0]; dy = y[1] - y[0]
    bx, by = d['bx'], d['by']                                    # [iy, ix]
    # A(x, y) = -int_x B_y(x', y0) dx' + int_y B_x(x, y') dy'   (cell centres, trapezoid)
    a0 = -np.concatenate([[0.0], np.cumsum(0.5 * (by[0, 1:] + by[0, :-1]) * dx)])
    A = a0[None, :] + np.concatenate([np.zeros((1, x.size)), np.cumsum(0.5 * (bx[1:] + bx[:-1]) * dy, axis=0)])
    up = (y > 2.5) & (y < 7.5); lo = (y > -7.5) & (y < -2.5)
    Ac_up = A[up].min(axis=0)       # B_x: -1 -> +1 across the upper sheet: A minimum on the spine
    Ac_lo = A[lo].max(axis=0)       # B_x: +1 -> -1 across the lower sheet: A maximum
    return np.ptp(Ac_up), np.ptp(Ac_lo)

TS = {}; PSI = {}
for c in present:
    u = U[c]; rows = []; prow = []
    for f in files(c):
        d = load(f, keys)
        prow.append([d['time'], *flux_psi(d)])
        dA = (d['x'][1] - d['x'][0]) * (d['y'][1] - d['y'][0]) * u['L0'] ** 2      # m^2 per cell
        ro = d['ro_p']; b2 = d['bx'] ** 2 + d['by'] ** 2 + d['bz'] ** 2
        m2 = d['mx_p'] ** 2 + d['my_p'] ** 2 + d['mz_p'] ** 2
        emag = 0.5 * b2; ekin = 0.5 * m2 / ro; eth = d['en_p'] - emag - ekin
        eion = np.sum(e_ion(d, u['n0'])) * dA if FEEDBACK[c] else 0.0
        rows.append([d['time'] * u['t0'], np.sum(-d['Q_nei']) * dA,
                     np.sum(emag) * u['e0'] * dA, np.sum(ekin) * u['e0'] * dA, np.sum(eth) * u['e0'] * dA,
                     d['T_nei'].max(), eion,
                     np.sqrt((m2 / ro ** 2).max()) * u['V0'] / 1e3, (d['nhii'] / ro).max(), dA * ro.size])
    TS[c] = np.array(rows); PSI[c] = np.array(prow)

#---- total losses
fig, ax = plt.subplots(3, 1, figsize=(9, 11), sharex=True)
for c in present:
    s = TS[c]; t = s[:, 0]; L = s[:, 1]; H = U[c]['heat'] * s[0, 9]          # fixed heating [W per m]
    ax[0].plot(t, L, color=COL[c], lw=2, label=LABEL[c])
    ax[0].axhline(H, color=COL[c], lw=0.8, ls=':')
    ax[1].plot(t, L - H, color=COL[c], lw=2)
    cum = np.concatenate([[0], np.cumsum(0.5 * (L[1:] + L[:-1] - 2 * H) * np.diff(t))])
    ax[2].plot(t, cum, color=COL[c], lw=2)
    say('%-6s total losses: t=0 %.4e, max %.4e at t=%.1f s, end %.4e W/m; fixed heating %.4e W/m; '
        'net radiated by t=%.1f s: %.4e J/m' % (c, L[0], L.max(), t[np.argmax(L)], L[-1], H, t[-1], cum[-1]))
ax[0].set_ylabel('total losses  int(-Q) dA  [W m$^{-1}$]'); ax[0].legend(fontsize=9, frameon=False)
ax[0].set_title('radiative losses of the box (dotted: fixed heating = initial losses)')
ax[1].set_ylabel('losses - heating [W m$^{-1}$]'); ax[1].axhline(0, color='k', lw=0.5)
ax[2].set_ylabel('cumulative net radiated energy [J m$^{-1}$]'); ax[2].set_xlabel('t [s]')
for x in ax: x.grid(color='#e6e6e6')
fig.tight_layout(); fig.savefig(os.path.join(out, 'total_losses.png'), dpi=120); plt.close(fig)

#---- energies and extrema
fig, ax = plt.subplots(2, 2, figsize=(12, 8), sharex=True); ax = ax.ravel()
for c in present:
    s = TS[c]; t = s[:, 0]
    ax[0].plot(t, s[:, 2] / s[0, 2], color=COL[c], lw=2, label=LABEL[c])
    ax[1].plot(t, s[:, 3], color=COL[c], lw=2)
    ax[2].plot(t, s[:, 5], color=COL[c], lw=2)
    ax[3].plot(t, s[:, 7], color=COL[c], lw=2)
ax[0].set_ylabel('magnetic energy / initial'); ax[1].set_ylabel('kinetic energy [J m$^{-1}$]')
ax[2].set_ylabel('max T [K]'); ax[3].set_ylabel('max |v| [km/s]')
ax[0].legend(fontsize=8, frameon=False)
for x in ax: x.grid(color='#e6e6e6')
ax[2].set_xlabel('t [s]'); ax[3].set_xlabel('t [s]')
fig.tight_layout(); fig.savefig(os.path.join(out, 'evolution.png'), dpi=120); plt.close(fig)
for c in present:
    s = TS[c]
    say('%-6s magnetic energy %.4e -> %.4e J/m; max T %.0f K (end), max over run %.0f K; max |v| %.1f km/s; max x_p %.4f'
        % (c, s[0, 2], s[-1, 2], s[-1, 5], s[:, 5].max(), s[:, 7].max(), s[:, 8].max()))

#---- reconnection rate
fig, ax = plt.subplots(2, 1, figsize=(9, 8), sharex=True)
for c in present:
    p = PSI[c]; tc = p[:, 0]; ts = tc * U[c]['t0']
    for k, ls, lab in [(1, '-', 'upper sheet'), (2, '--', 'lower sheet')]:
        ax[0].plot(ts, p[:, k], ls, color=COL[c], lw=1.8, label='%s, %s' % (LABEL[c], lab))
        if len(tc) > 2:
            ax[1].plot(ts, np.gradient(p[:, k], tc), ls, color=COL[c], lw=1.5)
    if len(tc) > 2:
        r = 0.5 * (np.gradient(p[:, 1], tc) + np.gradient(p[:, 2], tc))
        late = tc > tc[-1] / 2
        say('%-6s reconnection rate (mean of the two sheets) [B0 v_A0]: max %.4f at t=%.1f s, mean over t > %.0f s %.4f; '
            'reconnected flux at the end: upper %.3f lower %.3f [B0 L0]' % (c, r.max(), ts[np.argmax(r)], ts[-1] / 2,
            r[late].mean(), p[-1, 1], p[-1, 2]))
ax[0].set_ylabel(r'reconnected flux $\Psi$ [B$_0$ L$_0$]'); ax[0].legend(fontsize=7, frameon=False, ncol=2)
ax[0].set_title('flux between the dominant X- and O-point of each sheet')
ax[1].set_ylabel(r'reconnection rate d$\Psi$/dt [B$_0$ v$_{A0}$]'); ax[1].set_xlabel('t [s]'); ax[1].axhline(0, color='k', lw=0.5)
for x in ax: x.grid(color='#e6e6e6')
fig.tight_layout(); fig.savefig(os.path.join(out, 'reconnection_rate.png'), dpi=120); plt.close(fig)

#---- energy budget (columns of TS: 0 t, 1 losses, 2 mag, 3 kin, 4 th, 6 ionisation energy [J/m])
def rate(t, E):   # -dE/dt, centred differences
    return -np.gradient(E, t)
fig, ax = plt.subplots(3, 2, figsize=(14, 13), sharex=True); ax = ax.ravel()
R = {}
for c in present:
    s = TS[c]; t = s[:, 0]; H = U[c]['heat'] * s[0, 9]
    tkm = s[:, 2] + s[:, 3] + s[:, 4]
    R[c] = dict(t=t, rad=s[:, 1], net=s[:, 1] - H, ion=-rate(t, s[:, 6]), tkm=rate(t, tkm), th=rate(t, s[:, 4]))
    R[c]['gross'] = R[c]['rad'] + R[c]['ion']
    ax[0].plot(t, s[:, 4] - s[0, 4], color=COL[c], lw=2, label=LABEL[c] + ': thermal')
    ax[0].plot(t, s[:, 2] - s[0, 2], color=COL[c], lw=1.2, ls='--')
    ax[0].plot(t, s[:, 3] - s[0, 3], color=COL[c], lw=1.2, ls=':')
    ax[1].plot(t, tkm - tkm[0], color=COL[c], lw=2, label=LABEL[c] + ': thermal+kinetic+magnetic')
    if FEEDBACK[c]: ax[1].plot(t, s[:, 6] - s[0, 6], color=COL[c], lw=1.2, ls='-.', label=LABEL[c] + ': ionisation/excitation')
    ax[2].plot(t, R[c]['rad'], color=COL[c], lw=2, label=LABEL[c] + ': radiation')
    if FEEDBACK[c]: ax[2].plot(t, R[c]['gross'], color=COL[c], lw=1.2, ls='--', label=LABEL[c] + ': radiation + ionisation')
    ax[2].axhline(H, color=COL[c], lw=0.8, ls=':')
    ax[3].plot(t, R[c]['tkm'], color=COL[c], lw=2, label=LABEL[c] + ': -dE_tkm/dt')
    ax[3].plot(t, R[c]['th'], color=COL[c], lw=1.2, ls='--', label=LABEL[c] + ': -dE_th/dt')
ref = present[0]
for c in present[1:]:
    tt = R[ref]['t']; f = lambda k: np.interp(tt, R[c]['t'], R[c][k])
    ok = tt <= R[c]['t'][-1]
    ax[4].plot(tt[ok], (f('rad') / R[ref]['rad'])[ok], color=COL[c], lw=2, label='radiation: %s / %s' % (c, ref))
    ax[4].plot(tt[ok], (f('gross') / R[ref]['gross'])[ok], color=COL[c], lw=1.2, ls='--', label='radiation + ionisation')
    ax[5].plot(tt[ok], (f('tkm') / R[ref]['tkm'])[ok], color=COL[c], lw=2, label='-dE_tkm/dt: %s / %s' % (c, ref))
    ax[5].plot(tt[ok], (f('th') / R[ref]['th'])[ok], color=COL[c], lw=1.2, ls='--', label='-dE_th/dt')
    for k, lab in [('rad', 'radiation'), ('gross', 'radiation+ionisation'), ('tkm', '-dE_tkm/dt'), ('th', '-dE_th/dt')]:
        r = f(k)[ok] / R[ref][k][ok]
        say('%-6s/%-6s %-22s ratio: median %.2f, max %.2f (t=%.0f s); mean over t > %.0f s: %.2f' % (c, ref, lab,
            np.median(r), np.max(r), tt[ok][np.argmax(r)], tt[ok][-1] / 2,
            np.mean(f(k)[ok][tt[ok] > tt[ok][-1] / 2]) / np.mean(R[ref][k][ok][tt[ok] > tt[ok][-1] / 2])))
ax[0].set_ylabel('energy change [J m$^{-1}$]'); ax[0].set_title('thermal (solid), magnetic (dashed), kinetic (dotted)')
ax[1].set_ylabel('energy change [J m$^{-1}$]'); ax[1].set_title('thermal+kinetic+magnetic, and ionisation/excitation')
ax[2].set_ylabel('loss rate [W m$^{-1}$]'); ax[2].set_title('radiation (dotted: fixed heating)')
ax[3].set_ylabel('rate [W m$^{-1}$]'); ax[3].set_title('net loss rates of the gas (incl. heating)'); ax[3].axhline(0, color='k', lw=0.5)
ax[4].set_ylabel('ratio'); ax[4].set_title('loss-rate ratios'); ax[4].axhline(1, color='k', lw=0.5)
ax[5].set_ylabel('ratio'); ax[5].set_title('net-loss ratios'); ax[5].axhline(1, color='k', lw=0.5)
for x in ax:
    x.grid(color='#e6e6e6'); x.legend(fontsize=7, frameon=False)
ax[4].set_xlabel('t [s]'); ax[5].set_xlabel('t [s]')
fig.tight_layout(); fig.savefig(os.path.join(out, 'energy_budget.png'), dpi=120); plt.close(fig)

#---- chosen times
tend = min(load(files(c)[-1], [])['time'] for c in present)     # reached by all runs (some may still be running)
if a.times:
    tsel = [float(v) for v in a.times.split(',')]
else:
    tsel = list(np.unique(np.round(np.linspace(tend / 4, tend, 4), 3)))
def nearest(c, t):
    fs = files(c); tt = np.array([load(f, [])['time'] for f in fs]); return fs[int(np.argmin(abs(tt - t)))]

#---- loss curve with the NEI losses (scatter)
if 'nei' in present:
    u = U['nei']; rng = np.random.default_rng(1)
    fig, ax = plt.subplots(1, 2, figsize=(14, 6))
    cmap = plt.get_cmap('viridis')
    for name, (T, L, ne) in curves.items():
        ls = '-' if 'NEI' in name else '--'
        ax[0].loglog(T, L, 'k', ls=ls, lw=2, label=name, zorder=5)
        ax[1].loglog(T, L * ne, 'k', ls=ls, lw=2, label=name, zorder=5)
    for i, t in enumerate(tsel):
        d = load(nearest('nei', t), ['ro_p', 'T_nei', 'ne_nei', 'Q_nei'])
        nH = d['ro_p'] * u['n0']; T = d['T_nei'].ravel(); Q = -d['Q_nei'].ravel()
        lam = (Q / (d['ne_nei'] * nH).ravel()); lq = Q / (nH.ravel() ** 2)
        k = rng.choice(T.size, min(a.sample, T.size), replace=False)
        col = cmap(i / max(len(tsel) - 1, 1))
        lab = 'NEI run, t = %.0f s' % (d['time'] * u['t0'])
        ax[0].scatter(T[k], lam[k], s=2, color=col, alpha=0.4, label=lab, rasterized=True)
        ax[1].scatter(T[k], lq[k], s=2, color=col, alpha=0.4, label=lab, rasterized=True)
    d0 = load(files('nei')[0], ['ro_p', 'T_nei', 'ne_nei', 'Q_nei'])
    T0i = d0['T_nei'].mean(); nH0 = d0['ro_p'].mean() * u['n0']
    ax[0].plot(T0i, -d0['Q_nei'].mean() / (d0['ne_nei'].mean() * nH0), 'r*', ms=14, label='initial state', zorder=6)
    ax[1].plot(T0i, -d0['Q_nei'].mean() / nH0 ** 2, 'r*', ms=14, label='initial state', zorder=6)
    ax[0].set_ylabel(r'$\Lambda_{\rm eff} = -Q/(n_e n_H)$  [W m$^3$]')
    ax[1].set_ylabel(r'$-Q/n_H^2 = \Lambda\, n_e/n_H$  [W m$^3$]')
    for x in ax:
        x.set_xlabel('T [K]'); x.set_xlim(5e3, 2e5); x.grid(color='#e6e6e6', which='both')
        leg = x.legend(fontsize=8, frameon=False)
        for hdl in getattr(leg, 'legend_handles', None) or leg.legendHandles:   # enlarge the scatter dots only (both matplotlib APIs)
            if isinstance(hdl, matplotlib.collections.PathCollection): hdl.set_sizes([30])
    ax[0].set_ylim(1e-40, 1e-33); ax[1].set_ylim(1e-44, 1e-33)
    ax[0].set_title('loss curves (equilibrium, stationary) and NEI-run losses (each cell)')
    ax[1].set_title('per n_H$^2$: includes the non-equilibrium electron density')
    fig.tight_layout(); fig.savefig(os.path.join(out, 'losscurve_nei.png'), dpi=120); plt.close(fig)

#---- maps
for t in tsel:
    fig, ax = plt.subplots(3, len(present), figsize=(4.2 * len(present), 11), squeeze=False)
    D = {c: load(nearest(c, t), ['ro_p', 'T_nei', 'Q_nei', 'nhii']) for c in present}
    Tmax = max(D[c]['T_nei'].max() for c in present); Tmin = min(D[c]['T_nei'].min() for c in present)
    qmax = max((-D[c]['Q_nei']).max() for c in present)
    xmax = max((D[c]['nhii'] / D[c]['ro_p']).max() for c in present)
    xmin = max(min((D[c]['nhii'] / D[c]['ro_p']).min() for c in present), 1e-5)
    for j, c in enumerate(present):
        d = D[c]; ext = [-10, 10, -10, 10]; L0 = U[c]['L0'] / 1e3
        ext = [e * L0 for e in ext]
        # log colour scales shared by all runs: the runs differ by orders of magnitude (e.g. ideal gas
        # at 1e5-1e6 K, NEI at 1e4-4e4 K), so linear scales hide the structure of the cooler run
        im0 = ax[0, j].imshow(d['T_nei'], origin='lower', extent=ext, cmap='inferno',
                              norm=LogNorm(vmin=max(Tmin, 1e3), vmax=Tmax))
        im1 = ax[1, j].imshow(np.maximum(d['nhii'] / d['ro_p'], xmin), origin='lower', extent=ext, cmap='viridis',
                              norm=LogNorm(vmin=xmin, vmax=max(xmax, 1.01 * xmin)))
        im2 = ax[2, j].imshow(np.log10(np.maximum(-d['Q_nei'], 1e-30)), origin='lower', extent=ext, cmap='magma',
                              vmin=np.log10(qmax) - 4, vmax=np.log10(qmax))
        ax[0, j].set_title('%s\nt = %.0f s' % (LABEL[c], d['time'] * U[c]['t0']), fontsize=9)
        for i in range(3): ax[i, j].set_xlabel('x [km]')
    ax[0, 0].set_ylabel('y [km]'); ax[1, 0].set_ylabel('y [km]'); ax[2, 0].set_ylabel('y [km]')
    fig.colorbar(im0, ax=ax[0, :], label='T [K] (log scale)', shrink=0.8)
    fig.colorbar(im1, ax=ax[1, :], label='H ionisation fraction (log scale)', shrink=0.8)
    fig.colorbar(im2, ax=ax[2, :], label='log$_{10}$ losses [W m$^{-3}$]', shrink=0.8)
    fig.savefig(os.path.join(out, 'maps_t%05.1f.png' % t), dpi=110); plt.close(fig)
say('plots written to ' + out)
summ.close()
