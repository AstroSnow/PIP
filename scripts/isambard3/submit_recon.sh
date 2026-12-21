#!/bin/bash
# Submit the reconnection runs on Isambard 3 (one chain of jobs per run, see recon_job.sh).
# Usage:  BETAS="0.1 0.05 0.01" CASES="nei ideal mhd" N=6144 NODES=8 bash PIP/scripts/isambard3/submit_recon.sh
# Options (environment): BETAS, CASES, N (6144), TEND (40), NODES (8), DTOUT (2), WALLTIME (24:00:00),
#   RESUBMIT (follow-on jobs per run, default 3), SUFFIX (run-folder suffix, default _paper), ELEMENTS
#   (NEI elements besides H, default he), COOL (loss curve of the ideal gas), YSHEET (sheets at +-YSHEET, box
#   y in [-2,2]*YSHEET, default 5; e.g. 3.125: 37.5% fewer cells), NSHEET (2, or 1: one sheet between conducting
#   walls at +-YSHEET, half the cells); NY = N*YSHEET*NSHEET/10 rows (square cells). Choose NODES from the scaling test.
# 8-element runs (sequel):  SUFFIX=_8el ELEMENTS=he,c,o,ne,mg,si,fe COOL=atomic/radloss_8el_ext.dat ...
HERE=$(cd "$(dirname "$0")" && pwd); . "$HERE/env.sh"
BETAS=${BETAS:-"0.1 0.05 0.01"}; CASES=${CASES:-"nei ideal mhd"}; N=${N:-6144}; TEND=${TEND:-40}
NODES=${NODES:-8}; WALLTIME=${WALLTIME:-24:00:00}; RESUBMIT=${RESUBMIT:-3}; SUFFIX=${SUFFIX:-_paper}
export ELEMENTS=${ELEMENTS:-he} COOL=${COOL:-atomic/radloss_h_he_ext.dat}
[ -x "$SRC/a.out" ] || { echo "no build in $SRC: run build.sh first"; exit 1; }
export YSHEET=${YSHEET:-5} NSHEET=${NSHEET:-2}; NY=$(python3 -c "n=$N*$YSHEET*$NSHEET/10.; print(int(round(n)) if abs(n-round(n))<1e-9 else 'bad')")
[ "$NY" = bad ] && { echo "N*YSHEET*NSHEET/10 is not an integer (N=$N, YSHEET=$YSHEET, NSHEET=$NSHEET)"; exit 1; }
export NY
read MPIX MPIY <<< "$(decomp $NODES $N $NY)"; [ "$MPIX" = none ] && { echo "no rank layout for N=$N on $NODES nodes"; exit 1; }
mkdir -p "$RUNS" "$WORK/slurm"
echo "N=$N x $NY ($NSHEET sheet(s), YSHEET=$YSHEET) on $NODES nodes ($((NODES * CORES_PER_NODE)) ranks, ${MPIX}x$MPIY), to t = $TEND; ~$(python3 -c "print(round(($N*$NY/1.e6)*(0.17 if '$ELEMENTS'=='he' else 0.89)*($TEND/${DTOUT:-2}+1)))") GB per run"
for b in $BETAS; do for c in $CASES; do
  jid=$(sbatch --parsable $(sbatch_opts) --job-name=pip_${c}_b$b${SUFFIX#_paper} --nodes=$NODES --ntasks-per-node=$CORES_PER_NODE \
    --cpus-per-task=1 --time=$WALLTIME --exclusive --output="$WORK/slurm/${c}_b${b}_N${N}${SUFFIX}_%j.out" \
    --export=ALL,HERE=$HERE,BETA=$b,CASE=$c,N=$N,TEND=$TEND,NODES=$NODES,MPIX=$MPIX,MPIY=$MPIY,RESUBMIT=$RESUBMIT,SUFFIX=$SUFFIX,SBATCH_TIMELIMIT_RECON=$WALLTIME \
    "$HERE/recon_job.sh")
  echo "$c beta=$b: job $jid"
done; done
