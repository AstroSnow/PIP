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
