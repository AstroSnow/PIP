# Known issues and outstanding problems

Found while adding non-equilibrium ionisation (NEI) tracers (December 2026).
Fixed issues are in the git history; this file lists what is still open.

## Heat conduction (needed in the future)

- **Serial implicit solver ignores periodic boundaries during the iterations.**
  `HC_rot.f90` `BiCGstab` (and `SOR`) do not update the ghost cells of the
  iterated fields, whereas `BiCGstabMPI` exchanges them every iteration
  (`mpiBND`). With periodic boundaries the serial result differs from the MPI
  result by up to 3% next to the boundaries after one step (2 and 4 ranks agree
  to 2e-11). Affects `hc_integ=1` on one process.
- **Implicit solver is 2D only.** The `BiCGstab`/`BiCGstabMPI` stencils are
  written for the 5- and 9-point 2D matrices; in 1D (`n_hc=3`) they index
  `matrix(:,:,:,4)` and stop with a bounds error. `hc_integ=2,3` (super time
  stepping, subcycling) work in 1D.
- The conductivity is Spitzer (fully ionised) also in partially ionised gas.

## NEI (NEI_rot.f90)

- Radiative rates (`flag_rad>=2`) are the existing optically thin, fixed-T_rad
  rates; the Lyman continuum optical thickness and the photo-heating/cooling
  energy terms are not in the feedback yet. Deferred.
- Rates are evaluated at T >= 1500 K (table limit of `expintcalc/colexp.dat`);
  above ~1e5 K the excitation rates between the upper levels use extrapolated
  table values.
- The direct evaluation of the collisional ionisation rates
  (`get_col_ion_coeff`, exponential integrals from `expintcalc/colexp.dat`)
  has numerical noise: the scatter of ln R about a smooth fit is ~1e-2 for
  ground-state ionisation below 2500 K, 2e-3 at 4000-8000 K, 5e-4 at
  0.8-2e4 K and 8e-5 above (excitation rates: ~1e-5). Physically negligible,
  but it is the accuracy limit of the rate table (`nei_tab=1`).
- Single-precision constants in the existing rate code (`2.18e-18`, `1.0e14`)
  limit the agreement with Saha-Boltzmann to ~1e-6.

- **Element rates from ChiantiPy differ from the CHIANTI IDL routines.** The
  tables `atomic/<el>_rates.dat` are generated with ChiantiPy 0.14.0
  (`atomic/make_rates.py`, CHIANTI 10.0.2). Their collisional ionisation
  rates differ from IDL `ioniz_rate` on the same database, most at
  chromospheric temperatures: He I -> He II x0.76 / 0.82 / 0.86 / 0.91 and
  He II -> He III x1.09 / 1.08 / 1.07 / 1.06 at log T = 4.0 / 4.3 / 4.5 / 4.7;
  O I x1.19-1.06 and O II x0.77-0.87 at log T 3.7-4.5; O III-O VII x1.00-1.07
  at log T 5.0-5.7; also Mg I/III, Ca I-III up to 25%. Recombination rates
  are identical; ChiantiPy 0.15.2 gives the same; not a quadrature-resolution
  effect. The IDL values reproduce `chianti.ioneq` (He II/He I = 1.90e-9 at
  1e4 K; ChiantiPy rates: 1.45e-9). With the ChiantiPy tables the oxygen
  equilibrium agrees with `chianti.ioneq` to 0-3% at log T 5.0-6.0 (O VI to
  the third decimal) and 5-8% at log T 4.3-4.7. Asked the ChiantiPy
  developers (December 2026).
- Elements other than hydrogen have collisional ionisation and recombination
  only: no photoionisation (needed for Mg, Ca in the chromosphere) and no
  charge exchange (O locks to H in the chromosphere).

## Numerical schemes

- **SLW scheme** (`flag_sch=1`) oscillates at contact discontinuities (density
  and tracers over/undershoot by ~30% in a uniform-flow advection test): the
  artificial viscosity is switched on by velocity jumps only.
  `flag_artvis=2` diffuses only variables 1-5, not the tracers.

## n-level PIP model

- `Solver_rot.f90` calls `hydrogen_excitation_update(dt_sub,...)` at every
  RK stage and updates `Nexcite` in place, so one step integrates sum(dt_sub)
  (1.5 dt for t_order=2); it is also not called in the SSPRK branch.
- `Nexcite`, `colrat` and `nexcite0` are not restored on restart.
- `PIP_rot.f90` `source_PIP` declares `U_h0(ix,jx,kx,nvar_m)` (should be
  `nvar_h`); harmless at present because only indices 1-5 are used.

## Other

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
