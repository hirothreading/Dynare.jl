#!/bin/bash
# Runs make_fixtures.m of this folder with MATLAB Dynare 7.2, on copies in a temporary folder and in batch mode with output
# redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB. Usage: run_matlab.sh   (a few minutes)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
if ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d)
cp "$HERE"/*.m "$HERE"/*.mod "$HERE"/cases.txt "$HERE"/*.mat "$HERE"/bvar_sample.csv "$HERE"/with_missing.csv \
   "$HERE/../sw2007/usmodel_data.csv" "$HERE/../_common/fx.m" "$HERE/../_common/use_stock_dynare72.m" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
