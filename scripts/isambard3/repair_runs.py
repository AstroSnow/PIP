#!/usr/bin/env python3
"""Repair runs after failed restarts (flag_restart=0 on a run stopped by the time limit: the restart
read no snapshot, wrote junk output such as out/t****.h5 and time-series rows from t = 0, and ended).

For each run folder:
  - snapshots: lists out/tNNNN.h5 with their times; other out/t*.h5 files (e.g. t****.h5) are moved to
    out/failed_restart/;
  - out/timeseries.dat and out/spine.bin: cut at the first row/record whose time is more than DT_BACK
    below the largest time before it (a proper restart goes back by less than one snapshot interval;
    the failed ones went back to t = 0); the originals are kept as *.before_repair.
Nothing is deleted. Without --apply it only reports.

usage: python3 repair_runs.py RUN [RUN ...] [--apply] [--dt-back 2.5]"""
import argparse, glob, os, re, shutil
import numpy as np

p = argparse.ArgumentParser()
p.add_argument('runs', nargs='+')
p.add_argument('--apply', action='store_true')
p.add_argument('--dt-back', type=float, default=2.5, help='largest legitimate step back in time [t_A]')
a = p.parse_args()


def cut_index(t, dtb):
    """first index whose time is more than dtb below the running maximum, or None"""
    tmax = -np.inf
    for i, ti in enumerate(t):
        if ti < tmax - dtb:
            return i
        tmax = max(tmax, ti)
    return None


for run in a.runs:
    out = os.path.join(run, 'out')
    print('==', run)
    # snapshots
    try:
        import h5py
        snaps = []
        for f in sorted(glob.glob(os.path.join(out, 't*.h5'))):
            m = re.fullmatch(r't(\d{4})\.h5', os.path.basename(f))
            if not m:
                print('  junk output file:', os.path.basename(f), '-> failed_restart/' if a.apply else '(would move)')
                if a.apply:
                    os.makedirs(os.path.join(out, 'failed_restart'), exist_ok=True)
                    shutil.move(f, os.path.join(out, 'failed_restart', os.path.basename(f)))
                continue
            try:
                snaps.append((int(m.group(1)), float(h5py.File(f, 'r')['time'][()].ravel()[0])))
            except Exception as e:
                print('  unreadable snapshot:', os.path.basename(f), e)
        if snaps:
            print('  snapshots: %d, last t%04d at t = %.4f' % (len(snaps), snaps[-1][0], snaps[-1][1]))
            bad = [s for s, t in snaps if s > 0 and t <= 0]
            if bad:
                print('  WARNING: snapshots with t <= 0 (overwritten?):', bad)
    except ImportError:
        print('  (h5py not available: snapshots not checked)')
    # time series
    f = os.path.join(out, 'timeseries.dat')
    if os.path.exists(f):
        lines = open(f).read().splitlines(keepends=True)
        data = [(i, float(l.split()[0])) for i, l in enumerate(lines) if l.strip() and not l.startswith('#')]
        k = cut_index([t for _, t in data], a.dt_back)
        if k is None:
            print('  timeseries.dat: OK (ends at t = %.4f)' % data[-1][1])
        else:
            i0 = data[k][0]
            print('  timeseries.dat: cut %d rows from line %d (t = %.4f after t = %.4f)%s' % (
                len(lines) - i0, i0 + 1, data[k][1], max(t for _, t in data[:k]), '' if a.apply else ' (would cut)'))
            if a.apply:
                shutil.copy2(f, f + '.before_repair')
                open(f, 'w').writelines(lines[:i0])
    # spines: records [t, Nx, A_up(Nx), A_lo(Nx)] (doubles)
    f = os.path.join(out, 'spine.bin')
    if os.path.exists(f):
        raw = np.fromfile(f, dtype='<f8')
        pos, recs = 0, []
        while pos + 2 <= len(raw):
            nx = int(raw[pos + 1]); n = 2 + 2 * nx
            if nx <= 0 or pos + n > len(raw):
                break
            recs.append((pos, raw[pos])); pos += n
        k = cut_index([t for _, t in recs], a.dt_back)
        if k is None and pos == len(raw):
            print('  spine.bin: OK (%d records)' % len(recs))
        else:
            end = recs[k][0] if k is not None else pos
            print('  spine.bin: keep %d of %d records%s' % (k if k is not None else len(recs), len(recs),
                                                          '' if a.apply else ' (would cut)'))
            if a.apply:
                shutil.copy2(f, f + '.before_repair')
                raw[:end].tofile(f)
