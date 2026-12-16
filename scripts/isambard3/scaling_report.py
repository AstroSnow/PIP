#!/usr/bin/env python3
"""Report of the Isambard 3 scaling test (scaling.sh): seconds per step, parallel efficiency, and the
estimated cost of the production runs.
usage: python3 scaling_report.py [RUNS folder]   (default: $RUNS from env.sh, or ./sprec_runs)
Cost estimates: steps to t = 40 t_A from the tonkotsu ladder (4608^2: ~22650 steps at t = 22,
dt ~7e-4 there, so ~48000 to t = 40; the step count scales with N); 8 elements ~4.3x the H+He NEI
step (512^2 benchmark: ideal 1.59, NEI 8 elements 7.32 s/step; H+He NEI ~ ideal at 4608^2).
Tonkotsu reference: 4.8 s/step at 4608^2 on 96 ranks (H+He NEI)."""
import glob, os, re, sys

runs = sys.argv[1] if len(sys.argv) > 1 else os.environ.get('RUNS', 'sprec_runs')
pat = re.compile(r'Time,dt,nout,nt,elapsed time:\s+(\S+)\s+(\S+)\s+(\d+)\s+(\d+)\s+(\S+)')
res = {}
for d in sorted(glob.glob(os.path.join(runs, 'sprec_*_N*_scal*n'))):
    m = re.search(r'_N(\d+)_scal(\d+)n$', d)
    try:
        rows = [pat.search(l).groups() for l in open(os.path.join(d, 'log.txt')) if pat.search(l)]
    except OSError:
        continue
    if len(rows) < 2:
        print('%s: not finished (%d outputs)' % (os.path.basename(d), len(rows))); continue
    (t0, _, _, n0, e0), (t1, _, _, n1, e1) = rows[0], rows[-1]
    steps = int(n1) - int(n0)
    res[(int(m.group(1)), int(m.group(2)))] = ((float(e1) - float(e0)) / max(steps, 1), steps, float(e0))
steps40 = {4608: 48000}
print('%6s %6s %8s %10s %9s %14s %14s' % ('N', 'nodes', 'steps', 's/step', 'eff.', 'H+He to t=40', '8 el. to t=40'))
for (N, nodes), (sps, steps, e0) in sorted(res.items()):
    base = min(k[1] for k in res if k[0] == N)
    eff = res[(N, base)][0] * base / (sps * nodes)
    s40 = steps40.get(N, 48000 * N / 4608)
    nh = sps * s40 * nodes / 3600
    print('%6d %6d %8d %10.3f %9.2f %8.0f nh %4.0f h %8.0f nh %4.0f h' % (
        N, nodes, steps, sps, eff, nh, sps * s40 / 3600, 4.3 * nh, 4.3 * sps * s40 / 3600))
print('nh = node-hours per run; h = wall-clock hours per run. Tonkotsu: 4.8 s/step at 4608^2, 96 ranks.')
