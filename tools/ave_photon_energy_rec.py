#!/usr/bin/env python3
"""
Regenerate ave_photon_energy_rec.hdf5: the mean kinetic energy [eV] of the electron captured in a radiative
recombination into hydrogen level n, as a function of the electron temperature (the energy the electrons lose per
recombination; the photon also carries the ionisation energy I_n, which was taken from them at ionisation).
PIP (IRgetionpot, flag_photo_heat = 1) multiplies it by the radiative recombination rates of get_radrat_fixed.

With the Kramers cross-section sigma ~ nu^-3 (the Gaunt factor cancels in the mean) and stimulated recombination in
a diluted blackbody J = W B_nu(T_rad), as get_radrat_fixed:
    rate   ~ E1(x0) + W sum_{k>=1} E1(a_k x0),
    energy ~ [kT e^-x0 - I E1(x0)] + W sum_{k>=1} [(kT/a_k) e^{-a_k x0} - I E1(a_k x0)],
with x0 = I/kT, a_k = 1 + k T/T_rad.

Layout as read by read_rad_cooling_hydrogen: T_elec = log10 T [K] (2001 points, 2 to 8; the old table: 3 to 6), n_elements, and p-n0 ...
p-n5 for levels n = 1 ... 6 (p-n(n-1)), level energies as get_radrat_fixed (NIST: 13.598433, 3.399608, 1.510937,
0.849902, 0.543937 eV; n = 6: 13.598433/36). The previous table gave 0.05 eV for n = 1 at 1e4 K (kT = 0.86 eV), rising with n.

usage: python3 tools/ave_photon_energy_rec.py [T_rad = 5777] [W = 1]   (writes ./ave_photon_energy_rec.hdf5)
"""
import sys, numpy as np, h5py
from scipy.special import exp1
T_rad = float(sys.argv[1]) if len(sys.argv) > 1 else 5777.0
W = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
kB = 8.617333262e-5                       # eV/K
E = [13.598433, 3.399608, 1.510937, 0.849902, 0.543937, 13.598433/36.0]   # NIST, as get_radrat_fixed

def e1s(x):                               # e^x E1(x), stable for large x
    return np.exp(x)*exp1(x) if x < 600 else 1.0/x*(1 - 1/x + 2/x**2 - 6/x**3)

def mean_energy(I, T):
    kT = kB*T; x0 = I/kT; xr = I/(kB*T_rad)
    num = kT/1.0 - I*e1s(x0); den = e1s(x0)          # k = 0 (spontaneous), relative to e^{-x0}
    for k in range(1, 200000):
        a = 1.0 + k*T/T_rad; w = W*np.exp(-k*xr)      # e^{-(a_k - 1) x0} = e^{-k xr}
        dd = w*e1s(a*x0); num += w*(kT/a - I*e1s(a*x0)); den += dd
        if dd < 1e-16*den: break
    return num/den

logT = np.linspace(2.0, 8.0, 2001)
with h5py.File('ave_photon_energy_rec.hdf5', 'w') as f:
    f['T_elec'] = logT
    f["n_elements"] = np.int64(len(logT))
    for n, I in enumerate(E):
        f[f'p-n{n}'] = np.array([mean_energy(I, 10**lt) for lt in logT])
    f.attrs['T_rad'] = T_rad; f.attrs['dilution'] = W
    f.attrs['description'] = 'mean kinetic energy [eV] of the electron captured in a radiative recombination into level n+1'
print('written; n = 1 at 1e4 K:', mean_energy(E[0], 1e4), 'eV')
