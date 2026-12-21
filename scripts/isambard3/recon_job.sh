#!/bin/bash
# One reconnection run on Isambard 3 that survives the job time limit: starts the run if its folder
# does not exist, otherwise resumes it from the last snapshot (flag_restart=0, tend = time still to run,
# the fixed heating passed as nei_heat_val), and queues a follow-on copy of itself (RESUBMIT times) that
# exits at once if the run has finished. Submitted by submit_recon.sh with BETA, CASE, N, TEND, NODES,
# MPIX, MPIY, RESUBMIT, HERE.
. "$HERE/env.sh"
SUFFIX=${SUFFIX:-_paper}                         # run folder sprec_<case>_N<N>_b<beta><SUFFIX>
d="$RUNS/sprec_${CASE}_N${N}_b${BETA}${SUFFIX}"; np=$((NODES * CORES_PER_NODE))
echo "job $SLURM_JOB_ID: $CASE beta=$BETA N=$N to t=$TEND on $NODES nodes: $(date)"

tsnap() {   # "index time" of the last readable snapshot out/tNNNN.h5 ("-1 0" if none); other files
  # (e.g. t****.h5 from a failed restart) are ignored
  python3 - "$d" <<'PY'
import glob, os, re, sys, h5py
best = (-1, 0.0)
for f in glob.glob(sys.argv[1] + '/out/t*.h5'):
    m = re.fullmatch(r't(\d{4})\.h5', os.path.basename(f))
    if not m: continue
    try: best = max(best, (int(m.group(1)), float(h5py.File(f, 'r')['time'][()].ravel()[0])))
    except Exception: pass
print('%d %.10f' % best)
PY
}
if [ -d "$d" ]; then
  read ks ts <<< "$(tsnap)"
  [ "$ks" -ge 0 ] || { echo "no readable snapshot in $d/out: not resumed"; exit 1; }
  [ -n "$ts" ] || { echo "cannot read the last snapshot of $d (python3 with h5py on the compute node?): not resumed"; exit 1; }
  python3 -c "import sys; sys.exit(0 if $ts < $TEND - 1e-6 else 1)" || { echo "finished (t = $ts): nothing to do"; exit 0; }
fi
# follow-on job, in case this one hits the time limit
if [ "${RESUBMIT:-0}" -gt 0 ]; then
  nj=$(sbatch --parsable $(sbatch_opts) --dependency=afterany:$SLURM_JOB_ID --job-name=$SLURM_JOB_NAME \
    --nodes=$NODES --ntasks-per-node=$CORES_PER_NODE --cpus-per-task=1 --time=$SBATCH_TIMELIMIT_RECON --exclusive \
    --output="$WORK/slurm/${CASE}_b${BETA}_N${N}${SUFFIX}_%j.out" \
    --export=ALL,RESUBMIT=$((RESUBMIT - 1)) "$HERE/recon_job.sh")
  echo "follow-on job $nj (RESUBMIT=$((RESUBMIT - 1)))"
fi
cd "$WORK"
if [ ! -d "$d" ]; then
  SKIP_BUILD=1 MODE=serial BETA=$BETA CASES=$CASE N=$N TEND=$TEND DTOUT=${DTOUT:-2} TAG=_b${BETA}${SUFFIX} \
    NP=$np MPIX=$MPIX MPIY=$MPIY bash "$HERE/../sprec_reconnection.sh"
else
  grep -q "mpi_x" "$d/setting.txt" && [ "$(grep -E ':mpi_x;' "$d/setting.txt" | cut -d: -f1)" = "$MPIX" ] && \
    [ "$(grep -E ':mpi_y;' "$d/setting.txt" | cut -d: -f1)" = "$MPIY" ] || \
    { echo "rank layout differs from the run's ($d/setting.txt): not resumed"; exit 1; }
  heat=$(cd "$d" && python3 -c "
import h5py, numpy as np
print('%.15e' % -np.median(h5py.File('out/t0000.h5', 'r')['Q_nei'][()]))" 2>/dev/null || echo 0)
  trun=$(python3 -c "print('%.10f' % ($TEND - $ts))")
  k=1; while [ -e "$d/setting.run$k.txt" ]; do k=$((k+1)); done
  cp "$d/setting.txt" "$d/setting.run$k.txt"; [ -e "$d/log.txt" ] && mv "$d/log.txt" "$d/log.run$k.txt"
  python3 - "$d/setting.txt" "$trun" "$heat" "$CASE" "$ks" <<'PY'
import re, sys
f, trun, heat, case, ks = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4], sys.argv[5]
# restart from snapshot number ks explicitly: flag_restart=0 reads it from config.txt, which only a run
# that ended normally has (a run stopped by the time limit has none: the restart then fails)
kv = {'flag_restart': ks, 'tend': trun}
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
  echo "resuming from snapshot $ks, t = $ts (tend = $trun after the restart; heating $heat W m^-3; previous: *.run$k.txt)"
  (cd "$d" && $MPIRUN $NPFLAG $np "$SRC/a.out" > log.txt 2>&1)
  # the run must have advanced past the snapshot; otherwise stop the chain (no point in follow-ons)
  tnow=$(awk '!/^#/{t=$1} END{print t+0}' "$d/out/timeseries.dat")
  if ! python3 -c "import sys; sys.exit(0 if $tnow > $ts + 1e-6 else 1)"; then
    echo "ERROR: the restart did not advance (time series at t = $tnow); see $d/log.txt"
    [ -n "$nj" ] && scancel "$nj" && echo "follow-on job $nj cancelled"
    exit 1
  fi
fi
echo "job end: $(date)"
