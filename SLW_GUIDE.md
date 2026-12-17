# Using the 4th-order SLW solver in PIP

A short guide to the SLW scheme (`flag_sch=1`): what it does, the settings that control it, and how
to choose them. All settings go in `setting.txt` (`value:key; comment`).

## What the scheme is

- **Space:** 4th-order central differences of the fluxes (`s_order` is set to 4 automatically).
- **Time:** 4-stage Runge-Kutta (`t_order` follows `s_order` when `flag_time=0`).
- **Stability:** central schemes do not damp anything by themselves, so an **artificial diffusion**
  is applied after every step. It switches on at shocks, contacts and extrema and (with the right
  settings) stays off in smooth flow. This diffusion is what you tune.
- **Ghost cells:** 3 (the HLL/HLLD branch, `flag_sch=0`, uses 2). A run therefore **cannot be
  restarted with the other scheme**.

Compared with HLLD (`flag_sch=0, flag_hll=2`): SLW is 4th order in smooth regions and keeps sharp
features on fewer cells, which helps for waves, instabilities and current sheets. HLLD is the more
robust choice at strong shocks; at very low plasma beta (beta ~ 0.02, reconnection), HLLD produced cells
at the density/pressure floors where SLW with `divb_esrc=1` ran cleanly.

## Minimal settings

```
1:flag_sch;        SLW
1:flag_artvis;     artificial diffusion on (the default -1 also means 1 for SLW)
1:artvis_type;     slope-limited diffusion (Rempel 2014) - recommended
1.5:artvis_h;      limiter parameter (see below)
0.25:artvis_osc;   oscillation sensor
1.4:theta;         reconstruction limiter of the diffusion (1-2)
0.4:safety;        CFL number
1:flag_divb;       GLM divergence cleaning (MHD)
1:divb_esrc;       energy-conserving cleaning (default)
```

## The parameters

| setting | values | what it does |
|---|---|---|
| `flag_sch` | 0, **1** | numerical scheme: 0 = HLL branch (HLL/HLLD, see `flag_hll`), 1 = SLW |
| `flag_artvis` | -1, 0, **1**, 2 | artificial diffusion: 1 = diffuse all variables, including B; 2 = diffuse the hydrodynamic variables and add an *artificial resistivity* for B instead (it then also switches on the resistive terms, `flag_resi`); 0 = none (unstable at any discontinuity); -1 = default, becomes 1 for SLW |
| `artvis_type` | 0, **1** | 0 = the original diffusion (switched on by velocity jumps); 1 = slope-limited diffusion of Rempel (2014, ApJ 789, 132) on the primitive variables (rho, v, internal energy, B, psi), with fluxes built so that a contact is diffused without creating spurious velocities or pressure jumps |
| `artvis_h` | 1-2 | `artvis_type=1` only. Limiter Phi = max(0, 1 + h(r-1)), where r measures how smooth the solution is (r ~ 1 in smooth flow). **h = 1**: never oscillates, but the diffusion stays on in smooth flow, so the scheme is only 2nd order there. **h >= 1.5**: no diffusion in smooth flow (full 4th order), contacts may ring slightly (~10%). |
| `artvis_osc` | 0-1 | `artvis_type=1` only. Oscillation sensor: full diffusion where the curvature changes sign with an amplitude above `artvis_osc` x the local jump. Catches grid-scale wiggles that the limiter alone misses. 0 = off; 0.25 is a good default. |
| `theta` | 1-2 | generalised minmod limiter used to reconstruct the face values in the diffusion (both types): 1 = minmod (most diffusive), 2 = MC (least diffusive) |
| `safety` | 0.3-0.5 | CFL number. 0.4 is safe for SLW with RK4. |
| `flag_divb` | 0, **1**, 2 | div B control (MHD): 1 = GLM cleaning (Dedner et al. 2002, "9-wave"); 2 = iterative GLM; 0 = none |
| `divb_esrc` | 0, **1** | GLM only: 1 = add the energy source -B.grad(psi) (extended GLM), so the cleaning does not change the thermal energy - important at low beta, keep it on |
| `db_clean` | 0-1 | GLM damping of the cleaning field psi (ratio of damping to propagation time); 0.5-0.7 typical |
| `b_cr` | > 0 | iterative cleaning (`flag_divb=2`) only: field strength scale; it iterates until div B x dx < 1% of `b_cr` |
| `out_divb` | 0, 1 | 1 = write div B as the field `divb` in every output (useful to check the cleaning) |
| `flag_resi`, `eta_0` | | physical resistivity (1 = uniform eta_0); independent of the artificial diffusion |

## Choosing `artvis_h`

Order of accuracy measured with the smooth advection test (`smooth_adv`, 1D, 64/128/256 cells, L1
error of the density after one crossing):

| setting | L1 error (64 / 128 / 256) | order |
|---|---|---|
| `artvis_type=0` | 2.5e-6 / 1.6e-7 / 9.7e-9 | 4.0 |
| `artvis_type=1`, h = 1 | 5.9e-4 / 1.5e-4 / 4.2e-5 | 1.9 |
| `artvis_type=1`, h = 1.5 or 2 | 2.5e-6 / 1.6e-7 / 9.7e-9 | 4.0 |

- Start with **h = 1.5**: 4th order in smooth flow, diffusion only where it is needed.
- Use **h = 1** if a problem with strong shocks or sharp contacts shows oscillations or fails; it is
  the most robust setting, at the cost of 2nd-order accuracy away from discontinuities.
- `artvis_type=0` is kept for comparison with older runs (results are identical to before).
- Passive tracers and NEI populations (branch `nei` only) are diffused with the same limiter, on the
  fractions, so that the fractions of each element still sum to one.

Behind strong shocks the SLW velocity overshoots by ~10% (Sod problem) with any setting; this is a
property of the scheme, not of the diffusion.

## Test problems to try first

| `flag_ini` | settings | checks |
|---|---|---|
| `smooth_adv` | `ndim=1`, `ix=64,128,256`, `tend=1`, periodic boundaries (`flag_bnd_x_l=1`, `flag_bnd_x_r=1`) | order of accuracy (the exact solution after t = 1 is the initial state shifted by t) |
| `riemann1d` | `debug_parameter=0` (Sod) or `1` (Brio-Wu), `ix=400`, `tend=0.15` / `0.1` | shocks, contacts and rarefactions; compare with the exact / reference solutions |
| `khi_lecoanet` | `ndim=2`, `ix=128, jx=256`, `tend=6`, `debug_parameter` = density jump | Kelvin-Helmholtz benchmark of Lecoanet et al. (2016): smooth start, so the solution converges with resolution; with `n_tracer>=1` tracer 1 is the passive dye of the benchmark |
| `Orszag_Tang` | `ndim=2` | standard 2D MHD test; check `divb` with `out_divb=1` |

Run each at two resolutions: if the answer changes a lot, the problem is under-resolved, whatever the
diffusion settings.

## Common problems

- **The run blows up at a shock or contact:** lower `artvis_h` towards 1, keep `artvis_osc=0.25`, lower
  `safety` to 0.3.
- **Features look smeared:** check `artvis_h` is >= 1.5 and `theta` is not too low (1.4-1.8).
- **div B grows:** use `flag_divb=1` with `divb_esrc=1`; check with `out_divb=1`.
- **Restart fails after changing the scheme:** not possible (different number of ghost cells); restart
  with the scheme the run was made with.
