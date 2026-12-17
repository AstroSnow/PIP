#!/bin/bash
#=====================================================================================
# 1D slow shocks for the H+He NEI paper: single-fluid NEI against the two-fluid PIP model with
# the same n-level hydrogen (plan: PIP_nei_H-He_paper/plan/simulations.md, section A).
#
# Field-reversal Riemann problem (flag_ini=shock_tube_ion, default case: equal pressure, B_y
# reversing, B_x = 0.3 B0; reflecting boundary at x = 0), as the PIPnleveldata runs:
# T = 6000 K, n = 7.6e16 m^-3, L0 = 300 km, beta = 0.1, 10000 cells over x = 0..1.5 t_end.
# The coupling regime is scanned in time: runs to t_end = 10, 100, 1000, 1e4 (decoupled early,
# coupled late; self-similar). HLLD, second order, for all models.
#
#   tf      two-fluid PIP, n-level hydrogen (flag_IR=4, 5 levels + continuum)
#   neih    single-fluid NEI, hydrogen (5 levels + continuum), feedback
#   neihhe  single-fluid NEI, H + He, He line emission (nei_lines=1)
#   ideal   ideal MHD with the mean molecular weight of the initial gas (nei_passive_n = 1+x0); radiative variant:
#           CHIANTI H curve (radloss_h_ext.dat)
# radiation: rad0 = flag_rad=0 (collisional processes only, no radiative losses);
#            rad2 = flag_rad=2, diluted photospheric field (rad_temp=5777 K, rad_dil=0.5),
#            optically thin. No fixed heating (nei_heat_eq=0): the two-fluid model has none.
#
# Physical units, the same for all models (per radiation set-up, x = initial ionisation fraction
# of the two-fluid equilibrium at T0, from a short probe run, with Gm_rec_ref):
#   V0 = sqrt(k T0 (1+x) / (m_H beta/2))    (rho = 1, p = beta/2 is the gas at T0)
#   alpha_c = sigma_in sqrt(16 k T0/(pi m_H)) / m_H   (ion-neutral momentum exchange)
#   L0 = V0 / (alpha_c rho0 sqrt(1+x)), t0 = L0/V0: one code time = one ion-neutral collision
#        time (two-fluid col = 1, flag_col=2: alpha = col sqrt(T/T0) / sqrt(1+x) at the start)
#   two-fluid: t_IR = t0 Gm_rec_ref (rates in s^-1 -> code: rate t_IR / Gm_rec_ref)
#   NEI: T_norm = m_p V0^2/(gamma k), L_norm = L0, n_norm = n0, nei_ic_p=1 (same p, rho, B, T)
#   NEI H+He: same n_H, T0 and beta (T_norm = T0 (1+A+x)/(gamma beta/2 mfac)), same t0
#
# Usage:  bash paper_shocks.sh              (uses the a.out of the repository this script is in)
# Options (environment): RUNS (default $PWD/shock_runs), MODELS ("tf neih neihhe ideal"),
#   RADS ("rad0 rad2"), TENDS ("10 100 1000 10000"), NX (10000), NP (ranks per run, 4),
#   JOBS (runs at once, 8), MPIRUN, SRC, SIGMA_IN (ion-neutral cross-section, 5e-19 m^2),
#   T0 (6000 K), N0 (7.6e16 m^-3), BETA (0.1).
# Folders: $RUNS/shock_<model>_<rad>_t<tend> (existing ones are skipped).
# Analysis: python3 scripts/paper_shocks_analysis.py --runs $RUNS
#=====================================================================================
set -e
SRC=${SRC:-$(cd "$(dirname "$0")/.." && pwd)}
RUNS=${RUNS:-$PWD/shock_runs}
MODELS=${MODELS:-"tf neih neihhe ideal"}
RADS=${RADS:-"rad0 rad2"}
TENDS=${TENDS:-"10 100 1000 10000"}
NX=${NX:-10000}; NP=${NP:-4}; JOBS=${JOBS:-8}
SIGMA_IN=${SIGMA_IN:-5.0e-19}; T0=${T0:-6000.0}; N0=${N0:-7.6e16}; BETA=${BETA:-0.1}
MPIRUN=${MPIRUN:-mpirun}
[ -x "$SRC/a.out" ] || { echo "no executable $SRC/a.out (make OPT=1 in $SRC)"; exit 1; }
[ $((NX % NP)) -eq 0 ] || { echo "NX=$NX must be divisible by NP=$NP"; exit 1; }
mkdir -p "$RUNS"
EXE="$RUNS/pip_shock.exe"; cp "$SRC/a.out" "$EXE"
echo "$(git -C "$SRC" log --oneline -1 2>/dev/null) ($(git -C "$SRC" status --short --untracked-files=no 2>/dev/null | wc -l) modified files)" > "$RUNS/code_version.txt"

mkset() {   # mkset outfile key=value ...
  python3 - "$SRC/setting.txt" "$@" <<'PY'
import sys, re
src = open(sys.argv[1]).read().splitlines(); out = sys.argv[2]
kv = dict(a.split('=', 1) for a in sys.argv[3:]); seen = set(); lines = []
for line in src:
    m = re.match(r'^([^:]*):([A-Za-z0-9_]+)(;.*)?$', line)
    if m and m.group(2) in kv:
        line = '%s:%s%s' % (kv[m.group(2)], m.group(2), m.group(3) or ''); seen.add(m.group(2))
    lines.append(line)
for k, v in kv.items():
    if k not in seen: lines.append('%s:%s;added' % (v, k))
open(out, 'w').write('\n'.join(lines) + '\n')
PY
}
# the PIPnleveldata set-up (keys that differ from the repository defaults), second order
COMMON="flag_ini=shock_tube_ion ndim=1 ix=$NX jx=1 kx=1 flag_mpi=1 mpi_x=$NP mpi_y=1 mpi_z=1
 flag_sch=0 flag_hll=2 s_order=2 safety=0.4 theta=1.8 flag_artvis=-1 flag_resi=0 flag_restart=-1
 beta=$BETA n_norm=$N0 debug_option=3 debug_direction=1
 nlevels=5 flag_heat=0 flag_grav=0 flag_visc=0"
declare -A MOD
MOD[tf]="flag_eqs=PIP flag_IR=4 flag_IR_type=0 flag_col=2 col=1.0 t_IR=1.0e-5 flag_pip_imp=0 flag_nei=0 dt_init=1.0e-5 dt_growth=1.1"
MOD[neih]="flag_eqs=MHD flag_IR=0 flag_nei=1 flag_nei_fb=1 nei_elements=none nei_order=2 nei_heat_eq=0 nei_ic_p=1"
MOD[neihhe]="flag_eqs=MHD flag_IR=0 flag_nei=1 flag_nei_fb=1 nei_elements=he nei_lines=1 nei_order=2 nei_heat_eq=0 nei_ic_p=1"
MOD[ideal]="flag_eqs=MHD flag_IR=0 flag_nei=0"

radset() {  # radiation settings of a set-up
  case $1 in
    rad0) echo "flag_rad=0 rad_temp=5777.0 rad_dil=0.0";;
    rad2) echo "flag_rad=2 rad_temp=5777.0 rad_dil=0.5";;
    *) echo "unknown radiation $1" >&2; exit 1;;
  esac
}
#---- units per radiation set-up. The two-fluid n_norm is the initial ELECTRON density (total n_H =
# n_norm/x); NEI's n_norm is n_H. The two-fluid n_norm = n_e is found self-consistently,
# n_e = x(n_e) n_H with N0 = n_H, by secant iteration on log n_e; x(n_e) and Gm_rec_ref come from
# short two-fluid probe runs (the initial equilibrium at T0).
probe() {  # probe dir rad n_e -> prints "x Gm_rec_ref"
  local p=$1
  mkdir -p "$p/out"
  for l in atomic atmos expintcalc ave_photon_energy_rec.hdf5; do ln -sfn "$SRC/$l" "$p/$l"; done
  mkset "$p/setting.txt" $COMMON ${MOD[tf]} $(radset $2) ix=$((8*NP)) mpi_x=$NP T_norm=$T0 L_norm=1.0 \
        n_norm=$3 t_IR=1.0e-5 tend=1.0e-6 dtout=1.0 domain_x=1.0 outdir="$p/out/" indir="$p/out/"
  (cd "$p" && $MPIRUN -np $NP "$EXE" > log.txt 2>&1) || true
  python3 -c "
import re; log=open('$p/log.txt').read()
print(1-float(re.search(r'Neutral fraction =\s*(\S+)',log).group(1)), float(re.search(r'broadcasting Gm_rec_ref=\s*(\S+)',log).group(1)))"
}
declare -A UNITS
for r in $RADS; do
  p="$RUNS/probe_$r"
  if [ ! -f "$p/units.txt" ]; then
    mkdir -p "$p"
    # secant on f(l) = log(x(e^l) n_H) - l, l = log n_e
    l1=$(python3 -c "import math; print(math.log(0.1*$N0))"); l2=$(python3 -c "import math; print(math.log(0.01*$N0))")
    read x1 g1 < <(probe "$p/it" $r $(python3 -c "import math; print('%.8e'%math.exp($l1))"))
    read x2 g2 < <(probe "$p/it" $r $(python3 -c "import math; print('%.8e'%math.exp($l2))"))
    for it in $(seq 1 12); do
      out=$(python3 -c "
import math
N=$N0; l1,l2,x1,x2=$l1,$l2,$x1,$x2
f1=math.log(x1*N)-l1; f2=math.log(x2*N)-l2
l3=l2-f2*(l2-l1)/(f2-f1) if f2!=f1 else l2
print(l3, abs(f2))")
      read l3 err <<< "$out"
      l1=$l2; x1=$x2; l2=$l3
      read x2 g2 < <(probe "$p/it" $r $(python3 -c "import math; print('%.8e'%math.exp($l2))"))
      python3 -c "import sys; sys.exit(0 if $err<1e-7 else 1)" && break
    done
    ne=$(python3 -c "import math; print('%.8e'%math.exp($l2))")
    python3 - "$T0" "$N0" "$BETA" "$SIGMA_IN" "$x2" "$g2" "$ne" > "$p/units.txt" <<'PY'
import sys, math
T0, nH, beta, sig, x, g, ne = map(float, sys.argv[1:8])
k, mH, mp, gm = 1.380649e-23, 1.6735575e-27, 1.67262192e-27, 5.0 / 3.0
V0 = math.sqrt(k * T0 * (1 + x) / (mH * beta / 2))
ac = sig * math.sqrt(16 * k * T0 / (math.pi * mH)) / mH
L0 = V0 / (ac * nH * mH * math.sqrt(1 + x)); t0 = L0 / V0
print('x=%.6e n_e=%.6e n_H=%.6e Gm_rec_ref=%.6e V0=%.6e L0=%.6e t0=%.6e' % (x, ne, nH, g, V0, L0, t0))
print('TF="T_norm=%.6e n_norm=%.6e L_norm=%.6e col=1.0 t_IR=%.6e"' % (T0, ne, L0, t0 * g))
print('NEI="T_norm=%.6e n_norm=%.6e L_norm=%.6e"' % (mp * V0 ** 2 / (gm * k), nH, L0))
# H+He: same n_H, T0 and beta of the actual gas (helium neutral at T0, same hydrogen x):
# T = T_norm gamma (p/rho) mfac/N  ->  T_norm = T0 N/(gamma beta/2 mfac); same t0 (L0 scaled with V0)
A, mfac = 0.085, 1.0 + 4.0 * 0.085
Th = T0 * (1 + A + x) / (gm * beta / 2 * mfac); Vh = math.sqrt(gm * k * Th / mp)
print('NEIHHE="T_norm=%.6e n_norm=%.6e L_norm=%.6e"' % (Th, nH, Vh * t0))
PY
  fi
  head -1 "$p/units.txt" | sed "s/^/$r: /"
  UNITS[$r]="$p/units.txt"
done

list=""
for t in $TENDS; do for r in $RADS; do for m in $MODELS; do
  [ -n "${MOD[$m]}" ] || { echo "unknown model $m"; exit 1; }
  d="$RUNS/shock_${m}_${r}_t$t"
  if [ -e "$d" ]; then echo "$d exists: skipped"; continue; fi
  R=$(radset $r)
  # radiative ideal MHD: passive tracers + the CHIANTI hydrogen loss curve
  [ $r = rad2 ] && [ $m = ideal ] && R="$R flag_nei=1 flag_nei_fb=0 nei_elements=none cool_file=atomic/radloss_h_ext.dat nei_heat_eq=0"
  # ideal MHD with the mean molecular weight of the initial (partially ionised) gas: 1+x0 particles per H
  # atom, so that it starts at T0 like the other models (the temperature sets the losses of rad2; for rad0
  # it is only recorded for the analysis)
  if [ $m = ideal ]; then
    x0=$(head -1 "${UNITS[$r]}" | sed 's/^x=\([^ ]*\).*/\1/'); R="$R nei_passive_n=$(python3 -c "print('%.8f' % (1 + $x0))")"
  fi
  eval "$(grep -E '^(TF|NEI|NEIHHE)=' "${UNITS[$r]}")"
  case $m in tf) U="$TF";; neihhe) U="$NEIHHE";; *) U="$NEI";; esac
  dom=$(python3 -c "print(1.5*$t)"); dto=$(python3 -c "print($t/10.)")
  mkdir -p "$d/out"
  ln -s "$SRC/atomic" "$d/atomic"; ln -s "$SRC/atmos" "$d/atmos"; ln -s "$SRC/expintcalc" "$d/expintcalc"
  ln -s "$SRC/ave_photon_energy_rec.hdf5" "$d/ave_photon_energy_rec.hdf5"   # n-level recombination photon energies
  mkset "$d/setting.txt" $COMMON ${MOD[$m]} $R $U tend=$t dtout=$dto domain_x=$dom outdir="$d/out/" indir="$d/out/"
  list="$list $d"
done; done; done
[ -n "$list" ] || { echo "nothing to run"; exit 0; }
echo "running $(echo $list | wc -w) runs, $JOBS at a time ($NP ranks each); logs in <run>/log.txt"
printf '%s\n' $list | xargs -P "$JOBS" -I{} sh -c "cd {} && $MPIRUN -np $NP '$EXE' > log.txt 2>&1; echo \"\$? {}\" >> '$RUNS/finished.txt'"
echo "all finished (exit status per run in $RUNS/finished.txt)"
