#!/bin/bash
#=====================================================================================
# Low-beta, plasmoid-dominated double current sheet: NEI against the ideal-gas run with the
# CHIANTI optically thin loss curve (proof of concept: does NEI raise the losses?).
# Wrapper around sprec_reconnection.sh with these defaults (each can be overridden by the
# environment variable of the same name):
#   CASES="ideal nei"  SCHEME=slw (H=1.5, OSC=0.25)  BETA=0.02 (T_norm scaled: T_init = 1e4 K,
#   v_A = 81.8 km/s, t0 = 1.22 s)  ETA=3e-4 (Lundquist number ~7e4: plasmoid unstable)
#   WIDTH=0.1  NOISE=1 NMODES=16 EPS=1e-2 (broadband seed, different phases in the two sheets)
#   N=3072  NP=96 MPIX=12 MPIY=8 (per run: 192 ranks for the two)  TEND=150 DTOUT=1  TAG=_lowbeta
# Cost (from 512^2 tests, scaled): ~2000 s per t0 on 96 ranks; output ~1.6 GB per snapshot per
# run (DTOUT=2 halves the disk use). The NEI run slows down as more gas is heated.
# Usage (from the folder that holds Data/, as for the other sets):
#   RUNS=$(pwd)/Data/sprec_runs SRC=$(pwd)/PIP_sprec_src bash PIP/scripts/sprec_lowbeta.sh
# Analysis: python3 PIP/scripts/sprec_analysis.py --runs Data/sprec_runs --N 3072 --tag _lowbeta
#=====================================================================================
DIR=$(cd "$(dirname "$0")" && pwd)
export CASES=${CASES:-"ideal nei"} SCHEME=${SCHEME:-slw} H=${H:-1.5} OSC=${OSC:-0.25}
export BETA=${BETA:-0.02} ETA=${ETA:-3.0e-4} WIDTH=${WIDTH:-0.1}
export NOISE=${NOISE:-1} NMODES=${NMODES:-16} EPS=${EPS:-1.0e-2}
export N=${N:-3072} NP=${NP:-96} MPIX=${MPIX:-12} MPIY=${MPIY:-8}
export TEND=${TEND:-150} DTOUT=${DTOUT:-1} TAG=${TAG:-_lowbeta}
exec bash "$DIR/sprec_reconnection.sh"
