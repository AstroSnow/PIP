#!/bin/bash
# Generate an optically thin loss table atomic/<outfile> with the CHIANTI IDL routines (make_radloss.pro).
# usage: atomic/make_radloss.sh [elements] [outfile] [CHIANTI_DIR]
#   elements : comma list of element symbols (default h,he), or all (Z = 1-30 of the base abundances)
#   outfile  : default radloss_h_he.dat
#   abundances: He 0.085 (as the NEI model), others sun_photospheric_2007_grevesse (as make_rates.sh)
# e.g. atomic/make_radloss.sh h,he,c,o,ne,mg,si,fe radloss_8el.dat
set -e
ELS=${1:-h,he}
OUT=${2:-radloss_h_he.dat}
CH=${3:-/media/snow/store21/CHIANTI_11}
here=$(cd "$(dirname "$0")" && pwd)
export XUVTOP=$CH/dbase
cd "$here"
if [ "$ELS" = all ]; then IDLELS="'all'"; else IDLELS="['$(echo $ELS | sed "s/,/','/g")']"; fi
GREV=$CH/dbase/abundance/archive/sun_photospheric_2007_grevesse.abund
# !ioneq_file and !abund_file are set to real files so that CHIANTI never opens its
# file-selection widgets (the abundance file used is written by make_radloss.pro)
IDL_PATH="+$here:+$CH/pro:<IDL_DEFAULT>" idl -quiet -e "defsysv,'!xuvtop',getenv('XUVTOP') & defsysv,'!ioneq_file','$CH/dbase/ioneq/chianti.ioneq' & defsysv,'!abund_file','$GREV' & make_radloss,elements=$IDLELS,outfile='$OUT'"
