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
#   NP, MPIX, MPIY, JOBS (concurrent runs, default 2), MPIRUN.
# Disk: a snapshot is ~(N/1000)^2 x 0.17 GB (4608^2: 3.6 GB); with DTOUT=2 to t=40, ~20 per run.
#=====================================================================================
set -e
stage=${1:?usage: paper_recon.sh ladder|production}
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

# build once (no runs), then every run uses SKIP_BUILD=1 (concurrent runs share the build)
echo "== build"
BUILD_ONLY=1 bash "$HERE/sprec_reconnection.sh"
export SKIP_BUILD=1

run_one() {  # run_one beta case N tend
  BETA=$1 CASES=$2 N=$3 TEND=$4 TAG=_b$1_paper bash "$HERE/sprec_reconnection.sh"
}
export -f run_one; export HERE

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
  *) echo "stage must be ladder or production"; exit 1;;
esac
echo "== $stage finished: $(date)"
