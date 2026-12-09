#!/bin/bash
#=====================================================================================
# Heating-pulse scan for over-ionisation (flag_ini=nei_pulse, 1D): density x pulse energy,
# NEI vs equilibrium ionisation (same atomic model).
#
#   nei   : non-equilibrium ionisation, self-consistent losses (flag_rad=2)
#   eqnei : equilibrium ionisation, equilibrium loss curve of the NEI model
#           (atomic/radloss_nei_h_he.dat; the curve is density independent to <1% for
#           1e15-1e18 m^-3 without a radiation field)
#
# Set-up: 1D slab x in [-100,100] L0 (L0 = 100 km), open boundaries, uniform n_H, T_init = 1e4 K
# (beta = 0.1 of the equilibrium gas), transverse B; fixed heating = initial losses; a Gaussian
# heating pulse (half-width PW L0, duration PTAU t0, t0 = 2.73 s) with the energy that would
# take the gas at x = 0 to ionisation equilibrium at T_peak (without losses or expansion).
# Runs at different densities have identical dynamics in code units (v_A fixed); only the
# atomic time scales (~1/n) change.
#
# Usage:  bash nei_pulse_scan.sh            (uses the a.out of the repository this script is in)
# Options (environment variables):
#   DENS="1e15 1e16 1e17 1e18"   n_H [m^-3]
#   TPEAK="3e4 5e4 1e5"          pulse T_peak [K]
#   CASES="nei eqnei"
#   PW=2.0 PTAU=0.1              pulse half-width [L0] and duration [t0]
#   N=1000                       grid points
#   TEND_<n>                     end time [t0] per density (defaults: 1e18 30, 1e17 200, 1e16 1000, 1e15 2000)
#   DT0=0.02 FAC=1.05            outputs at DT0*FAC^k [t0] (logarithmic: the pulse and the slow recombination)
#   JOBS=16                      runs at once (1 MPI rank each)
#   RUNS=$PWD/pulse_runs SRC=<repository> MPIRUN=mpirun
# Existing run folders are never overwritten (skipped).
# Analysis: python3 scripts/nei_pulse_analysis.py --runs $RUNS
#=====================================================================================
set -e
SRC=${SRC:-$(cd "$(dirname "$0")/.." && pwd)}
RUNS=${RUNS:-$PWD/pulse_runs}
DENS=${DENS:-"1e15 1e16 1e17 1e18"}
TPEAK=${TPEAK:-"3e4 5e4 1e5"}
CASES=${CASES:-"nei eqnei"}
PW=${PW:-2.0}; PTAU=${PTAU:-0.1}; N=${N:-1000}
DT0=${DT0:-0.02}; FAC=${FAC:-1.05}; JOBS=${JOBS:-16}
MPIRUN=${MPIRUN:-mpirun}
declare -A TEND=( [1e18]=${TEND_1e18:-30} [1e17]=${TEND_1e17:-200} [1e16]=${TEND_1e16:-1000} [1e15]=${TEND_1e15:-2000} )

[ -x "$SRC/a.out" ] || { echo "no executable $SRC/a.out (run make in $SRC)"; exit 1; }
mkdir -p "$RUNS"
EXE="$RUNS/pip_pulse.exe"
cp "$SRC/a.out" "$EXE"
echo "$(git -C "$SRC" log --oneline -1 2>/dev/null) $(git -C "$SRC" status --short --untracked-files=no 2>/dev/null | wc -l) modified files" > "$RUNS/code_version.txt"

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
COMMON="flag_ini=nei_pulse flag_eqs=MHD ndim=1 ix=$N jx=1 kx=1 flag_mpi=1 mpi_x=1 mpi_y=1 mpi_z=1 domain_x=200
 flag_sch=0 flag_hll=2 s_order=2 flag_time=0 safety=0.4 flag_divb=1 flag_resi=0
 flag_heat=0 flag_grav=0 flag_visc=0 flag_IR=0 flag_restart=-1 flag_artvis=-1
 flag_nei=1 nei_elements=he nlevels=5 beta=0.1 T_norm=9.7254e4 L_norm=1.0e5
 flag_rad=2 rad_dil=0.0 nei_heat_eq=1 pulse_w=$PW pulse_tau=$PTAU pulse_x0=0.0
 output_type=1 dtout=$DT0 out_factor=$FAC"
declare -A CASE
CASE[nei]="flag_nei_fb=1 nei_eqmode=0 cool_file=none"
CASE[eqnei]="flag_nei_fb=1 nei_eqmode=1 cool_file=atomic/radloss_nei_h_he.dat"

list=""
for n in $DENS; do for tp in $TPEAK; do for c in $CASES; do
  [ -n "${CASE[$c]}" ] || { echo "unknown case $c"; exit 1; }
  te=${TEND[$n]}; [ -n "$te" ] || { echo "no TEND for density $n (set TEND_$n)"; exit 1; }
  d="$RUNS/pulse_${c}_n${n}_T${tp}"
  if [ -e "$d" ]; then echo "$d exists: skipped (never overwritten)"; continue; fi
  mkdir -p "$d/out"
  ln -s "$SRC/atomic" "$d/atomic"; ln -s "$SRC/atmos" "$d/atmos"; ln -s "$SRC/expintcalc" "$d/expintcalc"
  mkset "$d/setting.txt" $COMMON ${CASE[$c]} n_norm=$n pulse_T=$tp tend=$te outdir="$d/out/" indir="$d/out/"
  list="$list $d"
done; done; done
[ -n "$list" ] || { echo "nothing to run"; exit 0; }
echo "running $(echo $list | wc -w) runs, $JOBS at a time (1 rank each); logs in <run>/log.txt"
printf '%s\n' $list | xargs -P "$JOBS" -I{} sh -c "cd {} && $MPIRUN -np 1 '$EXE' > log.txt 2>&1; echo \"\$? {}\" >> '$RUNS/finished.txt'"
echo "all finished (exit status per run in $RUNS/finished.txt)"
