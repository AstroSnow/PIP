#!/bin/bash
#=====================================================================================
# Reconnection runs for the H+He NEI paper (plan: PIP_nei_H-He_paper/plan/simulations.md),
# on tonkotsu (192 cores: two runs at a time on 96 ranks each, 12 x 8).
#
#   bash paper_recon.sh ladder        convergence ladder: beta = 0.05, nei + ideal, N = LADDER_N
#                                      (default "2304 4608 6144"), to t = 30; pairs one after another
#   bash paper_recon.sh production    production: BETAS (default "0.1 0.05 0.01") x CASES (default
#                                      "nei ideal mhd") at N = PROD_N (default 4608), to t = 40;
#                                      two runs at a time until all are done
#   bash paper_recon.sh extend        restart finished runs to a later end time: EXT_BETA (default
#                                      0.05) x EXT_CASES (default "nei ideal") at N = EXT_N (default
#                                      4608), to t = TEND (default 40), from their last snapshot
#
# Order after the ladder: production skips the beta = 0.05 runs whose folders the ladder made (same
# names), so extend those to t = 40 first:  paper_recon.sh extend && paper_recon.sh production
#
# Physics (both stages): low-beta double current sheet (sprec_nei), SLW (h = 1.5), eta = 3e-4,
# sheet half-width 0.1, broadband seed (16 modes, eps = 1e-2), NEI H+He with He line emission
# (nei_lines=1); ideal = ideal gas + CHIANTI H+He curve; mhd = no cooling or heating.
# Output: snapshots every DTOUT = 2 t0, time series every TS_DT = 0.1 t0 (timeseries.dat, spine.bin).
# Run folders: $RUNS/sprec_<case>_N<N>_b<beta>_paper (never overwritten: existing ones are skipped).
# N must be a multiple of 24 (12 x 8 ranks).
#
# Usage on tonkotsu, from the folder that holds Data/ (as for the other sets), e.g.
#   nohup bash PIP/scripts/paper_recon.sh ladder > ladder.log 2>&1 &
# Options (environment): RUNS, SRC, COMMIT, LADDER_N, PROD_N, BETAS, CASES, TEND, DTOUT, TS_DT,
#   NP, MPIX, MPIY, JOBS (concurrent runs, default 2), MPIRUN; extend: EXT_BETA, EXT_N, EXT_CASES.
# Restarts (extend): the run must have finished (END of simulation in log.txt) and its build
# (code_version.txt) must be the one in SRC; setting.txt and log.txt are kept as *.run<k>; the
# setting tend is the time to run after the restart (PIP adds the restart time); the
# fixed heating is passed as nei_heat_val (from out/t0000.h5, else the log) because a restart would
# recompute it from the restart state; timeseries.dat is appended, its cumulative columns (net,
# heating, radiated) start again at 0 at the restart.
# Disk: a snapshot is ~(N/1000)^2 x 0.17 GB (4608^2: 3.6 GB); with DTOUT=2 to t=40, ~20 per run.
#=====================================================================================
set -e
stage=${1:?usage: paper_recon.sh ladder|production|extend}
HERE=$(cd "$(dirname "$0")" && pwd)
export RUNS=${RUNS:-$PWD/Data/sprec_runs} SRC=${SRC:-$PWD/PIP_sprec_src}
export SCHEME=slw H=1.5 OSC=0.25 ETA=${ETA:-3.0e-4} WIDTH=0.1 NOISE=1 NMODES=16 EPS=1.0e-2
export NEI_LINES=1 DTOUT=${DTOUT:-2} TS_DT=${TS_DT:-0.1}
export NP=${NP:-96} MPIX=${MPIX:-12} MPIY=${MPIY:-8} MODE=serial
[ -n "$COMMIT" ] && export COMMIT
JOBS=${JOBS:-2}

disk() {  # disk  N  nruns  tend : rough disk need in GB
  python3 -c "print('%.0f' % (($1/1000.)**2*0.17*($3/$DTOUT+1)*$2))"
}

# build once (no runs), then every run uses SKIP_BUILD=1 (concurrent runs share the build);
# extend restarts with the existing build (the one the runs were made with)
if [ "$stage" != extend ]; then
  echo "== build"
  BUILD_ONLY=1 bash "$HERE/sprec_reconnection.sh"
fi
export SKIP_BUILD=1

run_one() {  # run_one beta case N tend
  BETA=$1 CASES=$2 N=$3 TEND=$4 TAG=_b$1_paper bash "$HERE/sprec_reconnection.sh"
}
export -f run_one; export HERE

extend_one() {  # extend_one beta case N tend : restart a finished run to tend
  local d="$RUNS/sprec_$2_N$3_b$1_paper" tend=$4 k=1 heat
  [ -d "$d" ] || { echo "$d: no such run, skipped"; return 0; }
  grep -q "END of simulation" "$d/log.txt" 2>/dev/null || { echo "$d: not finished (no END in log.txt), skipped"; return 0; }
  local tlast; tlast=$(awk '!/^#/{t=$1} END{print t}' "$d/out/timeseries.dat")
  python3 -c "import sys; sys.exit(0 if $tlast < $tend - 1e-6 else 1)" || { echo "$d: already at t = $tlast, skipped"; return 0; }
  local built; built=$(git -C "$SRC" log --oneline -1)
  [ "$(cat "$d/code_version.txt")" = "$built" ] || { echo "$d: made with '$(cat "$d/code_version.txt")', SRC has '$built': not restarted"; return 0; }
  heat=$(cd "$d" && python3 -c "
import h5py, numpy as np
print('%.15e' % -np.median(h5py.File('out/t0000.h5', 'r')['Q_nei'][()]))" 2>/dev/null) || \
    heat=$(grep -h "fixed heating" "$d/log.txt" | head -1 | grep -oE '[0-9.]+E[-+][0-9]+' | tail -1)
  # on a restart PIP runs for tend after the restart time (IO_rot: tend=tend+time), so tend is the
  # target minus the time of the snapshot restarted from (the last one; else the end of the time series)
  local tsnap ksnap; read ksnap tsnap <<< "$(cd "$d" && python3 -c "
import h5py, glob, os, re
best = (-1, 0.0)
for f in glob.glob('out/t*.h5'):
    m = re.fullmatch(r't(\d{4})\.h5', os.path.basename(f))
    if not m: continue
    try: best = max(best, (int(m.group(1)), float(h5py.File(f, 'r')['time'][()].ravel()[0])))
    except Exception: pass
print('%d %.10f' % best)" 2>/dev/null)"
  [ "${ksnap:--1}" -ge 0 ] || { echo "$d: no readable snapshot (needs h5py): not restarted"; return 0; }
  local trun; trun=$(python3 -c "print('%.10f' % ($tend - $tsnap))")
  while [ -e "$d/setting.run$k.txt" ]; do k=$((k+1)); done
  cp "$d/setting.txt" "$d/setting.run$k.txt"; mv "$d/log.txt" "$d/log.run$k.txt"
  python3 - "$d/setting.txt" "$trun" "${heat:-0}" "$2" "$ksnap" <<'PY'
import re, sys
f, tend, heat, case, ks = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4], sys.argv[5]
kv = {'flag_restart': ks, 'tend': tend}   # snapshot number explicitly (flag_restart=0 needs config.txt's nout)
if heat > 0 and case != 'mhd':
    kv['nei_heat_val'] = '%.15e' % heat
lines, seen = [], set()
for line in open(f).read().splitlines():
    m = re.match(r'^([^:]*):([A-Za-z0-9_]+)(;.*)?$', line)
    if m and m.group(2) in kv:
        line = '%s:%s%s' % (kv[m.group(2)], m.group(2), m.group(3) or ''); seen.add(m.group(2))
    lines.append(line)
for k, v in kv.items():
    if k not in seen: lines.append('%s:%s;added' % (v, k))
open(f, 'w').write('\n'.join(lines) + '\n')
PY
  echo "restarting $d from t = $tsnap to $tend (tend = $trun after the restart; heating $heat W m^-3; previous setting/log: *.run$k.txt): $(date)"
  (cd "$d" && ${MPIRUN:-mpirun} ${NPFLAG:--np} $NP "$SRC/a.out" > log.txt 2>&1); echo "$d finished: $? $(date)"
}
export -f extend_one

case $stage in
  ladder)
    LADDER_N=${LADDER_N:-"2304 4608 6144"}; TEND=${TEND:-30}
    echo "== ladder: beta 0.05, nei + ideal, N = $LADDER_N, to t = $TEND; ~$(python3 -c "print(round(sum((int(n)/1000.)**2*0.17*($TEND/$DTOUT+1)*2 for n in '$LADDER_N'.split())))") GB"
    for n in $LADDER_N; do
      [ $((n % 24)) -eq 0 ] || { echo "N=$n is not a multiple of 24"; exit 1; }
      echo "-- N = $n: $(date)"
      printf '%s\n' "0.05 nei $n $TEND" "0.05 ideal $n $TEND" | xargs -P 2 -L 1 bash -c 'run_one $0 $1 $2 $3'
    done
    ;;
  production)
    PROD_N=${PROD_N:-4608}; TEND=${TEND:-40}; BETAS=${BETAS:-"0.1 0.05 0.01"}; CASES_P=${CASES:-"nei ideal mhd"}
    [ $((PROD_N % 24)) -eq 0 ] || { echo "PROD_N=$PROD_N is not a multiple of 24"; exit 1; }
    nr=$(( $(echo $BETAS | wc -w) * $(echo $CASES_P | wc -w) ))
    echo "== production: beta = $BETAS x $CASES_P at N = $PROD_N to t = $TEND ($nr runs, $JOBS at a time); ~$(disk $PROD_N $nr $TEND) GB"
    for b in $BETAS; do for c in $CASES_P; do echo "$b $c $PROD_N $TEND"; done; done | \
      xargs -P "$JOBS" -L 1 bash -c 'run_one $0 $1 $2 $3'
    ;;
  extend)
    EXT_BETA=${EXT_BETA:-0.05}; EXT_N=${EXT_N:-4608}; EXT_CASES=${EXT_CASES:-"nei ideal"}; TEND=${TEND:-40}
    echo "== extend: beta $EXT_BETA, $EXT_CASES, N = $EXT_N, to t = $TEND ($JOBS at a time)"
    for c in $EXT_CASES; do echo "$EXT_BETA $c $EXT_N $TEND"; done | xargs -P "$JOBS" -L 1 bash -c 'extend_one $0 $1 $2 $3'
    ;;
  *) echo "stage must be ladder, production or extend"; exit 1;;
esac
echo "== $stage finished: $(date)"
