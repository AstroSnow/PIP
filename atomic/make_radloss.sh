#!/bin/bash
# Generate atomic/radloss_h_he.dat with the CHIANTI IDL routines (make_radloss.pro).
# usage: atomic/make_radloss.sh [CHIANTI_DIR]   (default /media/snow/store21/CHIANTI_11)
set -e
CH=${1:-/media/snow/store21/CHIANTI_11}
here=$(cd "$(dirname "$0")" && pwd)
export XUVTOP=$CH/dbase
cd "$here"
# !ioneq_file and !abund_file are set to real files so that CHIANTI never opens its
# file-selection widgets (the abundance file is written by make_radloss.pro)
IDL_PATH="+$here:+$CH/pro:<IDL_DEFAULT>" idl -quiet -e "defsysv,'!xuvtop',getenv('XUVTOP') & defsysv,'!ioneq_file','$CH/dbase/ioneq/chianti.ioneq' & defsysv,'!abund_file','$here/h_he.abund' & make_radloss"
