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
- Single-precision constants in the existing rate code (`2.18e-18`, `1.0e14`)
  limit the agreement with Saha-Boltzmann to ~1e-6.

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

- Restart with `indir` different from `outdir` stops at the end of the run:
  `epilogue` opens `outdir/config.txt`, which a restart does not create.
- The Makefile has no module dependencies: after changing a module run
  `make -r -B` (plain `make -B` applies make's built-in Modula-2 rule to the
  `.mod` files and fails).
- The custom boundaries `flag_bnd=20` and `99` set variables by index and do
  not handle passive tracers.
