# PIP on Isambard 3

Scripts for the NEI reconnection runs on Isambard 3 (H+He paper production at 6144^2, and later the
8-element sequel). Node: 1 NVIDIA Grace CPU Superchip, 2 x 72 Arm cores, 2 x 120 GB (240 GB; two NUMA
domains: ranks are pinned to cores in blocks). Memory is not a constraint: ~1-1.5 kB per cell for the
H+He model (~30 GB at 4608^2, ~50 GB at 6144^2), perhaps 3x that with 8 elements. Assumed (check):
Slurm, the Cray programming environment with the GNU compiler and parallel HDF5, a ~24 h job limit.

## 1. Set-up (login node)

    git clone -b nei https://github.com/AstroSnow/PIP.git      # the scripts (latest nei)
    vi PIP/scripts/isambard3/env.sh       # modules, ACCOUNT/PARTITION, WORK (scratch), COMMIT
    . PIP/scripts/isambard3/env.sh; python3 -m venv ~/pip_venv && ~/pip_venv/bin/pip install numpy h5py matplotlib
    bash PIP/scripts/isambard3/build.sh   # builds COMMIT (default e6630e2, as the tonkotsu runs) in $SRC

`env.sh` is the only file to adapt: module names, `FC` (Cray wrapper `ftn`, else `h5pfc`), compiler flags
(`MAKE_ARGS`: `-O3 -mcpu=native` for gfortran on Arm), the launcher (`srun -n`), the Slurm account and
partition, and `WORK` (runs and build; snapshots are 3.6 GB at 4608^2 and 6.4 GB at 6144^2, ~21 per run).

## 2. Scaling test (~4-6 node-hours)

    bash PIP/scripts/isambard3/scaling.sh          # 8 jobs: N = 4608, 6144 on 1, 2, 4, 8 nodes
    python3 PIP/scripts/isambard3/scaling_report.py   # when they are done

Each job runs the NEI case (beta = 0.05, H+He with line emission, SLW, as the paper runs) for ~300 steps
from t = 0 (the cost per step changes little during a run: 4.8 s at t = 10, 5.1 s at t = 21 on tonkotsu at
4608^2, 96 ranks). The report gives seconds per step, parallel efficiency, and the node-hours and
wall-clock time of a run to t = 40 for H+He and for 8 elements (x4.3).

## 3. Production

    BETAS="0.1 0.05 0.01" CASES="nei ideal mhd" N=6144 NODES=8 bash PIP/scripts/isambard3/submit_recon.sh

One chain of jobs per run (`recon_job.sh`): the first job starts the run and queues a follow-on job
(`RESUBMIT`, default 3) that resumes it from the last snapshot if the time limit stopped it (end time and
fixed heating handled as in `paper_recon.sh extend`), and exits at once if the run has finished. Run
folders: `$RUNS/sprec_<case>_N<N>_b<beta>_paper`, as on tonkotsu, so the analysis scripts work unchanged
(`scripts/sprec_analysis.py`; the paper figure scripts stitch the time series across restarts).
Choose `NODES` from the scaling test (a run must keep the same NODES across restarts: the rank layout is
fixed by the first job).

Tested locally (mpirun, 4 ranks, 48^2): scaling job and report; production job started, resumed from
t = 2 to 4 (time series identical to a straight run to t = 4), and a finished run is recognised.
