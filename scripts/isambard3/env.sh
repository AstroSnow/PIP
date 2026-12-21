# Environment for PIP on Isambard 3 (sourced by the other scripts in this folder).
# Node (confirmed): 1 NVIDIA Grace CPU Superchip = 2 Grace CPUs x 72 cores (Arm Neoverse V2), 2 x 120 GB
# LPDDR5X, NVLink-C2C between the two CPUs: 144 cores, 240 GB, two NUMA domains.
# CHECK on the machine: module names, account, partition, file system. Assumed: Slurm, Cray programming
# environment with the GNU compiler and parallel HDF5.
module purge 2>/dev/null
module load PrgEnv-gnu 2>/dev/null || module load gcc 2>/dev/null
module load cray-hdf5-parallel 2>/dev/null || module load hdf5 2>/dev/null
module load python 2>/dev/null || module load cray-python 2>/dev/null
# python3 with numpy and h5py is needed on the compute nodes (resuming runs reads the snapshots):
# a virtual environment made once on a login node (see README), activated here if it exists
export PIP_VENV=${PIP_VENV:-$HOME/pip_venv}
[ -f "$PIP_VENV/bin/activate" ] && . "$PIP_VENV/bin/activate"

export FC=${FC:-ftn}                                   # Cray wrapper (MPI + HDF5); else h5pfc
# Arm: -mcpu=native (gfortran); keep the floating-point traps of OPT=1
export MAKE_ARGS=${MAKE_ARGS:-"FFLAGS='-O3 -mcpu=native' DEBUG='-ffpe-trap=invalid,zero,overflow -fbacktrace -g'"}
# ranks pinned to cores, in blocks (consecutive ranks share a CPU and its memory)
export MPIRUN=${MPIRUN:-"srun --cpu-bind=cores --distribution=block:block"} NPFLAG=${NPFLAG:--n}
export CORES_PER_NODE=${CORES_PER_NODE:-144}

# Slurm job options (set ACCOUNT/PARTITION for your project; leave empty to use the defaults)
export ACCOUNT=${ACCOUNT:-} PARTITION=${PARTITION:-} QOS=${QOS:-}
# Where runs and the build go (a fast scratch file system; snapshots are 3.6 GB at 4608^2, 6.4 GB at 6144^2)
export WORK=${WORK:-/projects/e5j/bsnow/pip_nei_data}   # project storage on Isambard 3
export SRC=${SRC:-$WORK/PIP_sprec_src} RUNS=${RUNS:-$WORK/sprec_runs}
# Same physics and build as the tonkotsu ladder (scripts/paper_recon.sh) unless changed
export COMMIT=${COMMIT:-e6630e2}
export SCHEME=slw H=1.5 OSC=0.25 ETA=${ETA:-3.0e-4} WIDTH=0.1 NOISE=1 NMODES=16 EPS=1.0e-2
export NEI_LINES=${NEI_LINES:-1} TS_DT=${TS_DT:-0.1}

sbatch_opts() {   # common sbatch options
  local o=""
  [ -n "$ACCOUNT" ] && o="$o --account=$ACCOUNT"
  [ -n "$PARTITION" ] && o="$o --partition=$PARTITION"
  [ -n "$QOS" ] && o="$o --qos=$QOS"
  echo "$o"
}

decomp() {   # decomp nodes Nx [Ny] -> "MPIX MPIY": CORES_PER_NODE ranks per node, MPIX | Nx, MPIY | Ny,
             # blocks closest to square
  python3 -c "
n, Nx, Ny = $1 * $CORES_PER_NODE, $2, ${3:-$2}
c = [(abs(Nx / a - Ny / (n // a)), a, n // a) for a in range(1, n + 1) if n % a == 0 and Nx % a == 0 and Ny % (n // a) == 0]
print('%d %d' % min(c)[1:] if c else 'none')"
}
