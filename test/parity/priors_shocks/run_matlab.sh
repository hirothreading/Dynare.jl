#!/bin/bash
# Runs one of this folder's MATLAB scripts with MATLAB Dynare 7.2, on copies in a temporary folder and in
# batch mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB.
# Usage: run_matlab.sh make_fixtures      (writes fixtures.csv here; about a minute)
#        run_matlab.sh record_behaviour   (writes behaviour.txt here: the #418 and #983 runs)
set -u
SCRIPT=${1:?usage: run_matlab.sh make_fixtures|record_behaviour}
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d "${TMPDIR:-/tmp}/priors_shocks.XXXXXX")
cp "$HERE"/*.m "$HERE"/*.inc "$HERE"/*.mod "$HERE"/../sw2007/usmodel_data.csv "$HERE"/../occbin_nkm/NKM_common.inc "$HERE"/../occbin_nkm/nkm_data.csv "$TMP/"
cp "$HERE/../_common/use_stock_dynare72.m" "$TMP/"   # the fixture script runs stock Dynare 7.2 (PORTING_STATUS.md, "Local patches")
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="$HERE" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
