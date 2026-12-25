#!/bin/bash
# Regenerates the fixtures of this folder with MATLAB Dynare 7.2, on copies in a temporary folder and
# in batch mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB.
# Usage: run_matlab.sh                       (all cases, about 5 minutes)
#        MO_ONLY=mo_tune_a,mo_load run_matlab.sh   (some cases)
# MATLAB R2026a usually crashes at exit with status 137 after the outputs are complete (known).
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
if ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d)
cp "$HERE"/make_fixtures.m "$HERE"/*.mod "$HERE/../_common/fx.m" "$TMP/"
cp "$HERE/../forecast/fs2000_common.inc" "$HERE/../fs2000_likelihood/fs2000_data.csv" "$HERE/../mode_file/fs2000_rho005_mode.mat" "$TMP/"
cp "$HERE/../_common/use_stock_dynare72.m" "$TMP/"   # the fixture script runs stock Dynare 7.2 (PORTING_STATUS.md, "Local patches")
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" MO_ONLY="${MO_ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
