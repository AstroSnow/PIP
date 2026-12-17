# Known issues and outstanding problems

Found while testing the code (December 2026).
Fixed issues are in the git history; this file lists what is still open.

## Heat conduction

- Implicit conduction in 3D uses the general matrix builder (`set_matrix_source_gen`):
  `hc_split=2` (19-point, cross terms implicit) is accurate for oblique fields;
  `hc_split=1` (7-point) treats the cross terms explicitly and loses accuracy for
  large steps (-7% vs +0.4% on a diagonal-field test at 32^3, safety 0.2).
- The implicit solver (`hc_integ=1`): default
  `hc_order=2`: TR-BDF2 half steps before and after the MHD step with Picard
  iteration on the conductivities (second order; ~3-4x the cost of `hc_order=1`,
  backward Euler with the start-of-step conductivities, first order). Where a
  stage would give a non-positive temperature the half step is substepped (up to
  8), then done by backward Euler.
- Heat-flux saturation (`hc_sat`, default 1) assumes fully ionised hydrogen for
  n_e (n_e = n_H); with NEI or partial ionisation q_sat is overestimated.
- The conductivity is Spitzer (fully ionised) also in partially ionised gas.

## Numerical schemes

- SLW (`flag_sch=1`) artificial diffusion: the default is now the slope-limited
  diffusion of Rempel (2014) on primitive variables (`artvis_type=1`, `artvis_h=1`,
  `artvis_osc=0.25`): non-oscillatory at contacts, but second order on smooth flow
  (`artvis_h>1` keeps 4th order but contacts ring by ~10%; `artvis_type=0` is the
  original, velocity-switched diffusion, bit-identical to before). The SLW velocity
  overshoots behind shocks (~10% in Sod) as before.
- GLM divergence cleaning (`flag_divb=1`): the mixed GLM conserves the total energy,
  so the change of B^2/2 by the cleaning term -grad(psi) came out of the thermal
  energy (rate +B.grad(psi)). At low beta this drove the pressure to the floor (a
  2D reconnection run at beta ~0.05: cells next to the current sheets cooled from
  6500 K to 0 within one Alfven time). `divb_esrc=1` (default) adds the extended-GLM
  energy source -B.grad(psi) (Dedner et al. 2002), so the cleaning leaves the
  thermal energy unchanged; the total energy is then not conserved exactly (the
  cleaned field's energy is removed). `divb_esrc=0` restores the previous behaviour.
- The HLLD flux (flag_hll=2) with GLM uses the GLM midpoint normal field
  bn_m = (B_nL+B_nR)/2 - (psi_R-psi_L)/(2 c_h) on both sides of the interface (as
  OpenMHD); before, it used different left/right B_n, inconsistent with the HLLD
  assumption of a continuous B_n (max divB dx/|B| 3-7x lower in the reconnection
  test). The HLL flux (`hll_flux_mhd`, flag_hll=0) still uses the left/right B_n.
- `out_divb=1` writes div B ('divb', central differences) in each output.

- **SLW scheme** (`flag_sch=1`) oscillates at contact discontinuities (density
  over/undershoots by ~30% in a uniform-flow advection test): the artificial
  viscosity is switched on by velocity jumps only.

## n-level PIP model

- `hydrogen_excitation_update` is not called in the SSPRK branch of
  `time_integral` (`flag_time=1`), so the level populations do not evolve there.
  (In the RK branch every stage now starts from the populations at the start of
  the step; they were advanced over 1.5 dt per step with t_order=2.)
- On a restart the populations are read back, but the divergence-cleaning
  potential psi is not saved, so it restarts at 0 (agreement ~1e-9 after one
  output interval).
- The radiative rates (`get_radrat_fixed`, flag_rad>=2) are recomputed in every
  cell twice per step, with exponential-integral series, although
  photoionisation and the line rates depend only on rad_temp: a radiative
  n-level run costs ~15 times a collisional one per unit time.
- `PIP_rot.f90` `source_PIP` declares `U_h0(ix,jx,kx,nvar_m)` (should be
  `nvar_h`); harmless at present because only indices 1-5 are used.
- The direct evaluation of the collisional ionisation rates
  (`get_col_ion_coeff`, exponential integrals from `expintcalc/colexp.dat`)
  has numerical noise: the scatter of ln R about a smooth fit is ~1e-2 for
  ground-state ionisation below 2500 K, 2e-3 at 4000-8000 K, 5e-4 at
  0.8-2e4 K and 8e-5 above (excitation rates: ~1e-5). Physically negligible.
- Single-precision constants in the rate code (`1.0e14`) limit the agreement
  of the level populations with Saha-Boltzmann to ~1e-6. (The level energies
  are now the NIST values converted with the exact elementary charge.)

## Other

- `cfl_mhd` starts from `dt_min=10.0`, so the time step never exceeds 10 code
  units, whatever the CFL condition and `safety`. In coarse runs (e.g.
  shock_tube_ion with 2048 cells, CFL dt ~16) dt is this cap, not the CFL value.
- Restart with `indir` different from `outdir` stops at the end of the run:
  `epilogue` opens `outdir/config.txt`, which a restart does not create.
- The Makefile has no module dependencies: after changing a module run
  `make -r -B` (plain `make -B` applies make's built-in Modula-2 rule to the
  `.mod` files and fails).

## Two-fluid ionisation energy (fixed 15 Dec 2026)

- n-level model (`flag_IR=4`, `IRgetionpot`): the energy of transitions between excited
  levels was counted twice (+14-19% net energy exchange behind a shock), and the eV to
  code-unit conversion for `flag_col` even lacked 1/(1+f_p_ini) (pressure unit
  (1+x0) n_H k T0/(beta/2)); together ~1.4x too much energy per ionisation. Also in the
  photo heating/cooling terms. Check: energy conservation in shock_tube_ion without
  radiation, 0.1152 -> 0.0813 code units per eV (NEI 0.0814).
- empirical models, `flag_col` even: `flag_IR=3` (and its arb_heat) lacked 1/(1+f_p)
  (T = Te_p T0/tfac); `flag_IR` 1-2 used beta/(2 k T0) instead of 1/(gm k T0) (T = Te_p T0),
  gm beta/2 times too small. Odd `flag_col` with `flag_IR` 3-4 not checked (T0 cancels in
  the temperature conversion there).
- Runs before this fix with these models had a too strong (n-level, `flag_IR=3`) or too
  weak (`flag_IR` 1-2, even `flag_col`) ionisation energy sink.
