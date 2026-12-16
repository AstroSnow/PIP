# Known issues and outstanding problems

Found while adding non-equilibrium ionisation (NEI) tracers (December 2026).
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

## NEI (NEI_rot.f90)

- Radiation (`flag_rad=2`) is optically thin in a fixed external field
  (`rad_field`: W*B_nu(T_rad) or a tabulated spectrum): no optical depth, so
  the Lyman lines and continuum (optically thick in the chromosphere) and
  Lyman-alpha cooling are overestimated there. `flag_rad=3` (T_rad = T for
  Lyman) is not supported with NEI.
- Element line emission (bound-bound) is only included with `nei_lines=1` (default 0;
  tables atomic/<el>_lines.dat from atomic/make_ionloss.sh). Free-free emission of all ions
  is always part of the radiative source (flag_rad=2); before 14 Dec 2026 it was only added
  with `nei_lines=1` and elements, so earlier hydrogen-only runs had no free-free.
  Without it the elements radiate only by recombination: the NEI 8-element equilibrium
  curve was 2-5% of CHIANTI's at 1e5-1e6 K (with it: 1-3% agreement). The line term itself
  costs ~2% (evaluating it once per step, or from a finer table without exp, gave no
  measurable gain). The cost of 8 elements is the 82 extra tracers: a step costs 4.6x the
  ideal-gas run (256^2, same build and machine load), from the tracer advection, boundaries,
  SLW diffusion and the implicit reaction step.
- The radiative energy loss of the elements' recombination is chi + k T_e per
  recombination (approximate; the kinetic energy carried by radiative
  recombination is ~0.5-1 k T_e, and dielectronic recombination differs).
  Possible refinement: CHIANTI radiative recombination losses (Mao et al. 2017,
  `continuum/rrloss_mao_2017_pars.dat`) and dielectronic parameters.
- Element photoionisation is from the ground state, outer shell only (Verner et
  al. 1996 fits, `atomic/verner_short.txt`); no inner-shell (Auger) ionisation.
- With fast, unresolved transients (initial state far from equilibrium) the
  reaction step is L-stable but the observed time order drops below 2 until the
  transient is resolved; resolved evolution converges at second order.
- Rates are evaluated at T >= 1500 K (table limit of `expintcalc/colexp.dat`);
  above ~1e5 K the excitation rates between the upper levels use extrapolated
  table values.
- The direct evaluation of the collisional ionisation rates
  (`get_col_ion_coeff`, exponential integrals from `expintcalc/colexp.dat`)
  has numerical noise: the scatter of ln R about a smooth fit is ~1e-2 for
  ground-state ionisation below 2500 K, 2e-3 at 4000-8000 K, 5e-4 at
  0.8-2e4 K and 8e-5 above (excitation rates: ~1e-5). Physically negligible,
  but it is the accuracy limit of the rate table (`nei_tab=1`).
- Single-precision constants in the rate code (`1.0e14`) limit the agreement
  with Saha-Boltzmann to ~1e-6.

- **Element rate tables come from the CHIANTI IDL routines, not ChiantiPy.**
  `atomic/<el>_rates.dat` are generated with `atomic/make_rates.sh` (IDL,
  `ioniz_rate`/`recomb_rate`, CHIANTI database 11.0.2, routines 11.0.5,
  standalone in /media/snow/store21/CHIANTI_11); they reproduce
  `chianti.ioneq` (version 11) to 4e-4 for He and O. ChiantiPy (0.14.0 and
  0.15.2) gives ionisation rates up to ~30% different at chromospheric
  temperatures (He I x0.76 at 1e4 K, O I-VI -17% to +26%) and is known to
  diverge from the official IDL software (the CHIANTI developer's assessment);
  do not use it for the rate tables.
- No charge exchange for the elements (O locks to H in the chromosphere).
- Stratified atmosphere (`flag_ini=nei_atmos`, `flag_bnd=21`): 1D only. The top
  boundary extrapolates rho and p isothermally-hydrostatically with zero-gradient
  velocity, so after a wave has passed, gas can fall in through it (downflows of
  10-17 km/s at the top in `atm_wave`). The hydrostatic state is discrete
  (trapezoid rule), not exactly balanced by the HLLD + gravity source: residual
  flows of a few m/s over 300 s at 1 km resolution. The bottom pulse is imposed
  in the ghost cells (velocity only), at the time of the step start.
- `nei_heat_eq=1` (fixed heating = -Q of the initial state) with optically thin
  radiation: the heating needed is up to ~600 W m^-3 in FAL-C (optically thin
  Lyman alpha); realistic only once the Lyman lines are optically thick.
- Cells that the MHD step leaves at the thermal-energy floor (pr_lim/(gm-1))
  have their reactions and radiation frozen for that step (reported once per
  rank) instead of stopping the run; such cells have T = 0 and no meaningful
  ionisation state. They came from the GLM cleaning energy exchange at low beta
  (see Numerical schemes), which `divb_esrc=1` (default) removes.
- `nei_heat_eq=1` recomputes the heating from the restart state on a restart;
  set `nei_heat_val` (the initial value, printed at the start of the run) when
  restarting.
- Time series across a restart: the cumulative columns (net, heating, radiated)
  start again at 0 (stitch them in post-processing), and the deferred reaction half
  step completed at the restart output is in neither segment (the row at an output
  time is written before `nei_complete`): one dt/2 of heating and losses is missing
  (negligible at production resolution, ~1e-5 of the total at 4608^2). On a restart
  `tend` is the time to run after the restart time (IO_rot adds it);
  `scripts/paper_recon.sh extend` handles both `tend` and `nei_heat_val`.

## Numerical schemes

- GLM divergence cleaning (`flag_divb=1`) with the default mixed GLM conserves the
  total energy, so the change of B^2/2 by the cleaning term -grad(psi) comes out
  of the thermal energy (rate +B.grad(psi)). At low beta this can drive the
  pressure to the floor: in the sprec_nei NEI run (beta ~0.05 locally, 1024^2)
  B.grad(psi) reached 0.7 per t0 against eth ~0.07, and cells next to the sheets
  cooled from 6500 K to 0 within one t0 (t = 46-47). `divb_esrc=1` adds the
  extended-GLM energy source -B.grad(psi) (Dedner et al. 2002), so the cleaning
  leaves the thermal energy unchanged (min eth 0.014 instead of the floor, no
  cells below 2000 K); total energy is then not conserved exactly (the cleaned
  field's energy is removed). Default 1 since b75c361; `divb_esrc=0` restores the
  previous behaviour (results of earlier runs).
- HLLD branch at low beta (sprec_nei, beta = 0.02, 512^2, eta = 3e-4, under-resolved
  current layers): grid-scale stripes in T across the inflow regions and, from t ~ 22, cells
  driven to the pressure floor (36 by t = 24; the ideal-gas run from t ~ 28). Not the time
  step (half the CFL number only delays it), worse without divb_esrc. Suspected: the
  HLL-branch resistive term (eta J from 2-cell central differences averaged to faces: a wide
  stencil that does not damp odd-even modes, and an energy flux not consistent with the
  B update cell by cell). The SLW scheme (flag_sch=1, artvis_type=1, artvis_h=1.5) runs the
  same case cleanly to t = 24 and is ~1.5x faster.
- flag_sch=0 with s_order=1 fails (Orszag-Tang dt -> 1e-12; sprec_nei restarts blow up within
  one t0); restarts with flag_resi=0 from a resistive run also blew up. Not investigated.
- A run cannot be restarted with the other scheme (SLW uses 3 ghost cells, HLLD 2: the
  stored arrays do not match).
- The HLLD flux (flag_hll=2) with GLM now uses the GLM midpoint normal field
  bn_m = (B_nL+B_nR)/2 - (psi_R-psi_L)/(2 c_h) on both sides of the interface (as
  OpenMHD); before, it used different left/right B_n, inconsistent with the HLLD
  assumption of a continuous B_n. The GLM fluxes are unchanged. The HLL flux
  (`hll_flux_mhd`, flag_hll=0) still uses the left/right B_n.
- The repository setting.txt (Orszag-Tang, SLW) with flag_sch=0 and s_order=1,
  safety=0.8 collapses (dt -> 1e-12 at t ~ 0.06, before and after the HLLD change);
  with s_order=2, safety=0.4 it runs.

- SLW (`flag_sch=1`) artificial diffusion: the default is now the slope-limited
  diffusion of Rempel (2014) on primitive variables (`artvis_type=1`, `artvis_h=1`,
  `artvis_osc=0.25`): non-oscillatory at contacts and bounded tracers, but second
  order on smooth flow (`artvis_h>1` keeps 4th order but contacts ring by ~10%;
  `artvis_type=0` is the original, velocity-switched diffusion, bit-identical to
  before). The SLW velocity overshoots behind shocks (~10% in Sod) as before.
- Static stratified atmospheres with SLW drift more than with HLLD (~5 m/s vs
  1.6 m/s after 300 s in FAL-C, both diffusion types), mostly from the top boundary.

## n-level PIP model

- `hydrogen_excitation_update` is not called in the SSPRK branch of
  `time_integral` (`flag_time=1`), so the level populations do not evolve there.
  (In the RK branch every stage now starts from the populations at the start of
  the step; they were advanced over 1.5 dt per step with t_order=2.)
- The level populations (`Nexcite`) are advected non-conservatively (v.grad N
  with the central `derivative`), without the artificial diffusion of the
  conserved variables (SLW), then clipped at 1e-16 and rescaled to the neutral
  density: sharp population gradients ring, and each level is not conserved.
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

- MPI decomposition: if ix (jx, kx) is not divisible by mpi_x (mpi_y, mpi_z), the
  extra cells go to the last block and the grid spacing differs from the even split
  (a 64-cell box on 3 ranks gives a different dx than on 1): use divisible layouts.

- `cfl_mhd` starts from `dt_min=10.0`, so the time step never exceeds 10 code
  units, whatever the CFL condition and `safety`. In coarse runs (e.g.
  shock_tube_ion with 2048 cells, CFL dt ~16) dt is this cap, not the CFL value.

- Restart with `indir` different from `outdir` stops at the end of the run:
  `epilogue` opens `outdir/config.txt`, which a restart does not create.
- The Makefile has no module dependencies: after changing a module run
  `make -r -B` (plain `make -B` applies make's built-in Modula-2 rule to the
  `.mod` files and fails).
- The custom boundaries `flag_bnd=20` and `99` set variables by index and do
  not handle passive tracers.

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

