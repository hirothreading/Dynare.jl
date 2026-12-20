#!/bin/bash
# Runs one of this folder's MATLAB scripts with MATLAB Dynare 7.2, on copies in a temporary
# folder and in batch mode with output redirected (CLAUDE.md §6). Override paths with
# DYNARE_REF / MATLAB / SOURCE_DIR.
# Usage: run_matlab.sh make_inputs         (writes usmodel_data.csv, usmodel_mode_point.csv,
#                                           make_inputs_check.txt; copies usmodel_mode.mat here;
#                                           needs the snapshot folder SOURCE_DIR)
#        run_matlab.sh make_fixtures       (writes fixtures_*.csv; a few minutes)
#        MODE_COMPUTE=4 run_matlab.sh make_mode_fixtures   (writes fixtures_mode.csv and mode_search.txt:
#        MODE_COMPUTE=5 APPEND=1 run_matlab.sh make_mode_fixtures   one mode search from the initial values per run;
#                                           APPEND=1 adds to the files of the earlier run)
set -u
SCRIPT=${1:?usage: run_matlab.sh make_inputs|make_fixtures|make_mode_fixtures}
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
SOURCE_DIR=${SOURCE_DIR:-$HERE/../../models/DSGE_mod/Smets_Wouters_2007}
TMP=$(mktemp -d)
cp "$HERE"/*.m "$HERE"/*.inc "$HERE"/sw2007_*.mod "$TMP/"
if [ "$SCRIPT" = make_inputs ]; then
    # the snapshot of the original model (read-only; Smets_Wouters_2007_45.mod and the 2 mode files, the data)
    cp "$SOURCE_DIR/Smets_Wouters_2007_45.mod" "$SOURCE_DIR/usmodel_data.mat" "$SOURCE_DIR/usmodel_mode.mat" \
       "$SOURCE_DIR/usmodel_shock_decomp_mode.mat" "$TMP/"
else
    cp "$HERE/usmodel_data.csv" "$HERE/usmodel_mode.mat" "$TMP/"
fi
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="$HERE" MODE_COMPUTE="${MODE_COMPUTE:-}" APPEND="${APPEND:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
