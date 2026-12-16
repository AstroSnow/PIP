#!/bin/bash
# Strong-scaling test of PIP on Isambard 3: the NEI reconnection case (beta = 0.05, H+He with line
# emission, SLW, as the paper runs) for ~300 steps at N = 4608 and 6144 on 1, 2, 4 and 8 nodes.
# Usage (after build.sh):   bash PIP/scripts/isambard3/scaling.sh
#   then, when the jobs are done:   python3 PIP/scripts/isambard3/scaling_report.py
# Options (environment): SCAL_N (default "4608 6144"), SCAL_NODES (default "1 2 4 8"), CASE (nei).
# Cost: ~4-6 node-hours in total (wall-time limits below are generous; jobs end when the run does).
HERE=$(cd "$(dirname "$0")" && pwd); . "$HERE/env.sh"
SCAL_N=${SCAL_N:-"4608 6144"}; SCAL_NODES=${SCAL_NODES:-"1 2 4 8"}; CASE=${CASE:-nei}
[ -x "$SRC/a.out" ] || { echo "no build in $SRC: run build.sh first"; exit 1; }
mkdir -p "$RUNS" "$WORK/slurm"
for N in $SCAL_N; do
  # ~300 steps: dt ~ 1e-3 t_A at 4608^2 (tonkotsu ladder), proportional to the cell size
  TEND=$(python3 -c "print('%.3f' % (0.3 * 4608 / $N))")
  for nodes in $SCAL_NODES; do
    read MPIX MPIY <<< "$(decomp $nodes $N)"
    [ "$MPIX" = none ] && { echo "N=$N on $nodes nodes: no rank layout"; continue; }
    np=$((nodes * CORES_PER_NODE))
    case $nodes in 1) wt=02:00:00;; 2) wt=01:15:00;; *) wt=00:50:00;; esac
    [ $N -gt 4608 ] && [ $nodes -le 2 ] && wt=03:00:00
    tag=_scal${nodes}n
    if [ -e "$RUNS/sprec_${CASE}_N${N}${tag}" ]; then echo "N=$N ${nodes}n: exists, skipped"; continue; fi
    jid=$(sbatch --parsable $(sbatch_opts) --job-name=pip_s${N}_${nodes}n --nodes=$nodes \
      --ntasks-per-node=$CORES_PER_NODE --cpus-per-task=1 --time=$wt --exclusive \
      --output="$WORK/slurm/scal_N${N}_${nodes}n_%j.out" \
      --export=ALL,HERE=$HERE,N=$N,TEND=$TEND,NP=$np,MPIX=$MPIX,MPIY=$MPIY,TAG=$tag,CASE=$CASE \
      "$HERE/scaling_job.sh")
    echo "N=$N on $nodes nodes ($np ranks, ${MPIX}x$MPIY), to t = $TEND: job $jid"
  done
done
