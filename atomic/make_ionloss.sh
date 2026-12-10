#!/bin/bash
# Generate atomic/<el>_lines.dat (line power per ion) with the CHIANTI IDL routines (make_ionloss.pro).
# usage: atomic/make_ionloss.sh <element> [CHIANTI_DIR]
#   CHIANTI_DIR: folder holding the standalone CHIANTI IDL routines (pro/) and the
#   database (dbase/), default /media/snow/store21/CHIANTI_11
set -e
el=$1
CH=${2:-/media/snow/store21/CHIANTI_11}
here=$(cd "$(dirname "$0")" && pwd)
export XUVTOP=$CH/dbase
cd "$here"
IDL_PATH="+$here:+$CH/pro:<IDL_DEFAULT>" idl -quiet -e "defsysv,'!xuvtop',getenv('XUVTOP') & defsysv,'!abund_file','$CH/dbase/abundance/archive/sun_photospheric_2007_grevesse.abund' & defsysv,'!ioneq_file','$CH/dbase/ioneq/chianti.ioneq' & make_ionloss,'$el'"
