#!/bin/bash
# Runs make_fixtures.m with MATLAB Dynare 7.2, on copies in a temporary folder and in batch mode with
# output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB. Fourteen short MCMC runs,
# about 10 minutes.
# Usage: run_matlab.sh   (writes <case>.csv, stock_<case>.csv and checks.txt)
set -u
SCRIPT=${1:-make_fixtures}
HERE=$(cd "$(dirname "$0")" && pwd)
N="$HERE/../occbin_nkm"
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d)
cp "$HERE/$SCRIPT.m" "$HERE/nkm_forecast_mcmc.mod" "$N/NKM_common.inc" "$N/nkm_data.csv" "$N/full_7.2/NKM_mh_mode_saved.mat" \
   "$HERE/../_common/fx.m" "$HERE/../_common/use_stock_dynare72.m" "$HERE/../_common/use_replaced_dynare72.m" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
# waits for any other working MATLAB session; the idle sessions of a MATLAB MCP server don't count
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 5; done
OUT_DIR="$HERE" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
