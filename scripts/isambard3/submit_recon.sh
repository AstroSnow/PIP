#!/bin/bash
# Submit the reconnection runs on Isambard 3 (one chain of jobs per run, see recon_job.sh).
# Usage:  BETAS="0.1 0.05 0.01" CASES="nei ideal mhd" N=6144 NODES=8 bash PIP/scripts/isambard3/submit_recon.sh
# Options (environment): BETAS, CASES, N (6144), TEND (40), NODES (8), DTOUT (2), WALLTIME (24:00:00),
#   RESUBMIT (follow-on jobs per run, default 3). Choose NODES from the scaling test.
HERE=$(cd "$(dirname "$0")" && pwd); . "$HERE/env.sh"
BETAS=${BETAS:-"0.1 0.05 0.01"}; CASES=${CASES:-"nei ideal mhd"}; N=${N:-6144}; TEND=${TEND:-40}
NODES=${NODES:-8}; WALLTIME=${WALLTIME:-24:00:00}; RESUBMIT=${RESUBMIT:-3}
[ -x "$SRC/a.out" ] || { echo "no build in $SRC: run build.sh first"; exit 1; }
read MPIX MPIY <<< "$(decomp $NODES $N)"; [ "$MPIX" = none ] && { echo "no rank layout for N=$N on $NODES nodes"; exit 1; }
mkdir -p "$RUNS" "$WORK/slurm"
echo "N=$N on $NODES nodes ($((NODES * CORES_PER_NODE)) ranks, ${MPIX}x$MPIY), to t = $TEND; ~$(python3 -c "print(round(($N/1000.)**2*0.17*($TEND/${DTOUT:-2}+1)))") GB per run"
for b in $BETAS; do for c in $CASES; do
  jid=$(sbatch --parsable $(sbatch_opts) --job-name=pip_${c}_b$b --nodes=$NODES --ntasks-per-node=$CORES_PER_NODE \
    --cpus-per-task=1 --time=$WALLTIME --exclusive --output="$WORK/slurm/${c}_b${b}_N${N}_%j.out" \
    --export=ALL,HERE=$HERE,BETA=$b,CASE=$c,N=$N,TEND=$TEND,NODES=$NODES,MPIX=$MPIX,MPIY=$MPIY,RESUBMIT=$RESUBMIT,SBATCH_TIMELIMIT_RECON=$WALLTIME \
    "$HERE/recon_job.sh")
  echo "$c beta=$b: job $jid"
done; done
