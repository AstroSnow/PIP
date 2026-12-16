#!/bin/bash
# One scaling-test run (submitted by scaling.sh with N, TEND, NP, MPIX, MPIY, TAG, CASE, HERE).
. "$HERE/env.sh"
cd "$WORK"
echo "job $SLURM_JOB_ID on $SLURM_JOB_NUM_NODES nodes: $(date)"
SKIP_BUILD=1 MODE=serial BETA=0.05 CASES=$CASE N=$N TEND=$TEND DTOUT=$TEND TAG=$TAG \
  NP=$NP MPIX=$MPIX MPIY=$MPIY bash "$HERE/../sprec_reconnection.sh"
echo "done: $(date)"
