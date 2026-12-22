#!/bin/bash
#=====================================================================================
# 2D double-current-sheet reconnection with radiative losses (flag_ini=sprec_nei):
# four runs at 1024^2 on one machine (written for tonkotsu.ex.ac.uk).
#
#   ideal : ideal gas (fully ionised H+He, fixed mu), CHIANTI H+He loss curve
#   mhd   : ideal gas without radiative losses or heating (upper bound on the temperature)
#   eqchi : equilibrium ionisation (feedback EOS + ionisation energy), CHIANTI curve
#   eqnei : equilibrium ionisation, equilibrium loss curve of the PIP NEI atomic model
#   nei   : non-equilibrium ionisation, losses from the NEI rates (self-consistent)
#
# Common set-up: x,y in [-10,10] L0 (L0 = 100 km), doubly periodic; force-free sheets
# at y = +-5 L0 (half-width 0.1 L0), seeded (eps = 1e-3); n_H = 1e17 m^-3, T_init = 1e4 K
# (beta = 0.1 of the equilibrium gas; the ideal-gas run has the same T, n_H and B, so
# beta ~0.21); H (5 levels + continuum) and He; no radiation field (flag_rad=2,
# rad_dil=0: spontaneous emission only); fixed heating = initial loss (nei_heat_eq=1);
# uniform resistivity eta_0 = 1e-4; HLLD, 2nd order; t0 = L0/V0 = 2.72 s.
# CHIANTI curve: atomic/radloss_h_he_ext.dat (CHIANTI 11, extended below 1e4 K with
# the NEI-model curve); NEI-model curve: atomic/radloss_nei_h_he.dat.
#
# Usage:   bash sprec_reconnection.sh            (build, then start all four runs)
# Options (environment variables):
#   NP=64 MPIX=8 MPIY=8   MPI ranks per run (MPIX*MPIY must equal NP); per case:
#                         NP_<case>, MPIX_<case>, MPIY_<case> (e.g. NP_eqchi=128 MPIX_eqchi=16 MPIY_eqchi=8);
#                         N must be divisible by MPIX and MPIY (uneven blocks change the grid spacing)
#   ETA=1.0e-4            uniform resistivity (code units, L0 V0)
#   BETA=0.1              plasma beta of the equilibrium gas; T_norm = 9.7254e4*0.1/BETA keeps T_init = 1e4 K
#                         (lower beta: stronger field, v_A = 36.6 km/s*sqrt(0.1/BETA), t0 = 2.73 s*sqrt(BETA/0.1))
#   WIDTH=0.1             current-sheet half-width [L0]
#   SCHEME=hlld           hlld: 2nd-order HLLD (flag_sch=0); slw: 4th-order SLW with slope-limited diffusion
#                         (flag_sch=1, artvis_type=1; H=1.5 OSC=0.25 are artvis_h, artvis_osc). At low beta the
#                         HLLD branch drives cells to the pressure floor (KNOWN_ISSUES); SLW is ~1.5x faster.
#   NOISE=0 NMODES=64     seed: 0 single mode, 1 broadband noise (NMODES modes, random phases)
#   EPS=1.0e-3            seed amplitude (vector potential)
#   TAG=""                appended to the run folder names (e.g. TAG=_set2)
#   NEI_LINES=0           nei_lines of the nei case (1: He line emission + free-free in the NEI losses)
#   TS_DT=0               time-series diagnostics every TS_DT t0 (outdir/timeseries.dat, spine.bin; 0: off)
#   SKIP_BUILD=0          1: use the existing build in SRC (no fetch/checkout/make; for concurrent calls)
#   BUILD_ONLY=0          1: only clone/update and build, start no runs
#   N=1024                grid points per direction
#   TEND=60 DTOUT=1       end time and output interval [t0 = 2.72 s]
#   CASES="ideal eqchi eqnei nei"   which runs
#   MODE=parallel         parallel (all at once, 4*NP ranks) or serial (one after another)
#   RUNS=$PWD/sprec_runs  where the run folders go
#   SRC=$PWD/PIP_sprec_src  where the code is cloned and built
#   COMMIT=e6630e2        code version (branch nei; fdb70c1 = first set, b75c361 = set 2, f84be68 = 3072^2 low beta)
#   MPIRUN=mpirun         MPI launcher (NPFLAG: its rank-count option, default -np; srun: -n)
#   FC=h5pfc              Fortran compiler with parallel HDF5 (Cray: ftn); MAKE_ARGS: extra make arguments
# Existing run folders are never overwritten: a case whose folder exists is skipped.
# Analysis (plots and comparison, any time during or after the runs):
#   python3 sprec_analysis.py --runs $RUNS --N $N [--tag $TAG]   (scripts/sprec_analysis.py; needs numpy, h5py, matplotlib)
# Estimated cost (ideal scaling from 128^2 tests): ~1.5 h (ideal, nei) and ~6 h
# (eqchi, eqnei) on 64 ranks each; output ~170 MB per snapshot per run.
#=====================================================================================
set -e
REPO=${REPO:-https://github.com/AstroSnow/PIP.git}
COMMIT=${COMMIT:-e6630e2}
SRC=${SRC:-$PWD/PIP_sprec_src}
RUNS=${RUNS:-$PWD/sprec_runs}
NP=${NP:-64}; MPIX=${MPIX:-8}; MPIY=${MPIY:-8}
SCHEME=${SCHEME:-hlld}; H=${H:-1.5}; OSC=${OSC:-0.25}; BETA=${BETA:-0.1}; TNORM=$(python3 -c "print('%.6e' % (9.7254e4*0.1/float('$BETA')))"); ETA=${ETA:-1.0e-4}; WIDTH=${WIDTH:-0.1}; NOISE=${NOISE:-0}; NMODES=${NMODES:-64}; EPS=${EPS:-1.0e-3}; TAG=${TAG:-}
N=${N:-1024}; TEND=${TEND:-60}; DTOUT=${DTOUT:-1}
YSHEET=${YSHEET:-5}            # 2 sheets: at y = +-YSHEET, periodic box y in [-2,2]*YSHEET
SAFETY=${SAFETY:-0.4}          # CFL factor
NSHEET=${NSHEET:-2}            # 1: one sheet at y = 0, conducting walls at y = +-YSHEET (half the cells)
NY=${NY:-$(python3 -c "n=$N*$YSHEET*$NSHEET/10.; print(int(round(n)) if abs(n-round(n))<1e-9 else 'bad')")}   # square cells
[ "$NY" = bad ] && { echo "N*YSHEET*NSHEET/10 is not an integer (N=$N, YSHEET=$YSHEET, NSHEET=$NSHEET): choose YSHEET or set NY"; exit 1; }
CASES=${CASES:-"ideal eqchi eqnei nei"}
ELEMENTS=${ELEMENTS:-he}                          # NEI elements besides H (e.g. he,c,o,ne,mg,si,fe)
COOL=${COOL:-atomic/radloss_h_he_ext.dat}        # CHIANTI loss curve of the ideal-gas case (8 elements: atomic/radloss_8el_ext.dat)
MODE=${MODE:-parallel}
MPIRUN=${MPIRUN:-mpirun}
NPFLAG=${NPFLAG:--np}            # launcher option for the rank count (srun: -n)
FC=${FC:-h5pfc}                  # Fortran compiler with parallel HDF5 (Cray: ftn)
MAKE_ARGS=${MAKE_ARGS:-}         # extra make arguments, e.g. FC=ftn FFLAGS="-O3 -mcpu=native"

for c in git make $FC python3 "${MPIRUN%% *}"; do      # (MPIRUN may carry options)
  command -v $c >/dev/null || { echo "missing: $c (load the compiler/HDF5/MPI modules first)"; exit 1; }
done

#---- code: clone (or update) and build the pinned version of branch nei
NEI_LINES=${NEI_LINES:-0}; TS_DT=${TS_DT:-0}; SKIP_BUILD=${SKIP_BUILD:-0}
if [ "$SKIP_BUILD" = 1 ]; then
  [ -x "$SRC/a.out" ] || { echo "SKIP_BUILD=1 but no executable $SRC/a.out"; exit 1; }
  cd "$SRC"; echo "using the existing build: PIP $(git log --oneline -1)"
else
if [ ! -d "$SRC/.git" ]; then
  git clone -b nei "$REPO" "$SRC"
fi
cd "$SRC"
git fetch -q origin
git checkout -q "$COMMIT"
eval make -r OPT=1 FC=$FC $MAKE_ARGS > build.log 2>&1 || { echo "build failed: $SRC/build.log"; exit 1; }   # production flags (Makefile: OPT=1)
[ -x a.out ] || { echo "no executable"; exit 1; }
echo "built PIP $(git log --oneline -1)"
fi
[ "${BUILD_ONLY:-0}" = 1 ] && { echo "BUILD_ONLY=1: no runs started"; exit 0; }

#---- settings: the repository setting.txt with the overrides of each case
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
case $SCHEME in
  hlld) SCHEME_SET="flag_sch=0 flag_hll=2 flag_artvis=-1";;
  slw)  SCHEME_SET="flag_sch=1 flag_hll=2 flag_artvis=1 artvis_type=1 artvis_h=$H artvis_osc=$OSC";;
  *) echo "SCHEME must be hlld or slw"; exit 1;;
esac
COMMON="flag_ini=sprec_nei flag_eqs=MHD ndim=2 ix=$N jx=$NY kx=1 mpi_z=1
 $SCHEME_SET s_order=2 flag_time=0 safety=$SAFETY flag_divb=1 flag_resi=1 eta_0=$ETA
 sp_width=$WIDTH sp_ysheet=$YSHEET sp_nsheet=$NSHEET sp_noise=$NOISE sp_nmodes=$NMODES
 flag_heat=0 flag_grav=0 flag_visc=0 flag_IR=0 flag_restart=-1
 flag_nei=1 nei_elements=$ELEMENTS nlevels=5 beta=$BETA T_norm=$TNORM n_norm=1.0e17 L_norm=1.0e5
 flag_rad=2 rad_dil=0.0 nei_heat_eq=1 debug_parameter=$EPS tend=$TEND dtout=$DTOUT ts_dt=$TS_DT"
declare -A CASE
CASE[ideal]="flag_nei_fb=0 cool_file=$COOL"
CASE[eqchi]="flag_nei_fb=1 nei_eqmode=1 cool_file=$COOL"
CASE[eqnei]="flag_nei_fb=1 nei_eqmode=1 cool_file=atomic/radloss_nei_h_he.dat"
CASE[nei]="flag_nei_fb=1 nei_eqmode=0 cool_file=none nei_lines=$NEI_LINES"
CASE[mhd]="flag_nei_fb=0 cool_file=none"

mkdir -p "$RUNS"
pids=""
for c in $CASES; do
  [ -n "${CASE[$c]}" ] || { echo "unknown case $c"; exit 1; }
  d="$RUNS/sprec_${c}_N$N$TAG"
  if [ -e "$d" ]; then echo "$d exists: skipped (never overwritten)"; continue; fi
  v="NP_$c"; np=${!v:-$NP}; v="MPIX_$c"; mx=${!v:-$MPIX}; v="MPIY_$c"; my=${!v:-$MPIY}
  [ $((mx*my)) -eq $np ] || { echo "$c: MPIX*MPIY ($mx*$my) must equal NP ($np)"; exit 1; }
  [ $((N % mx)) -eq 0 ] && [ $((NY % my)) -eq 0 ] || { echo "$c: N=$N and NY=$NY must be divisible by MPIX=$mx and MPIY=$my (uneven blocks change the grid)"; exit 1; }
  mkdir -p "$d/out"
  ln -s "$SRC/atomic" "$d/atomic"; ln -s "$SRC/atmos" "$d/atmos"; ln -s "$SRC/expintcalc" "$d/expintcalc"
  mkset "$d/setting.txt" $COMMON ${CASE[$c]} mpi_x=$mx mpi_y=$my outdir="$d/out/" indir="$d/out/"
  echo "$(git -C "$SRC" log --oneline -1)" > "$d/code_version.txt"
  echo "starting $c in $d ($np ranks, $mx x $my)"
  if [ "$MODE" = serial ]; then
    (cd "$d" && $MPIRUN $NPFLAG $np "$SRC/a.out" > log.txt 2>&1); echo "$c finished: $?"
  else
    (cd "$d" && nohup $MPIRUN $NPFLAG $np "$SRC/a.out" > log.txt 2>&1 &)
  fi
done
[ "$MODE" = serial ] || echo "runs started in the background; follow with: tail -f $RUNS/sprec_*_N$N$TAG/log.txt"
