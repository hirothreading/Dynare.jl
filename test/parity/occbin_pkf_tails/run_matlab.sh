#!/bin/bash
# Runs a MATLAB script of this folder with MATLAB Dynare 7.2, on copies in a temporary folder and in batch mode with output redirected (CLAUDE.md section 6).
# Override paths with DYNARE_REF / MATLAB / OUT_DIR.
# Usage: run_matlab.sh                          writes fixtures.csv and regimes.csv (about 12 minutes on the Mac Pro)
#        run_matlab.sh diagnose/make_stages     writes stages.mat into OUT_DIR (needed, not kept in the repository; README.md)
set -u
SCRIPT=${1:-make_fixtures}
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
if [ "$SCRIPT" != make_fixtures ] && [ -z "${OUT_DIR:-}" ]; then echo "set OUT_DIR" >&2; exit 2; fi
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
if ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d)
cp "$HERE/$SCRIPT.m" "$HERE/../_common/fx.m" "$HERE/../_common/use_stock_dynare72.m" "$HERE"/../occbin_nkm/{NKM_common.inc,nkm_data.csv,nkm_pkf.mod,nkm_ivf.mod} "$TMP/"
[ -f "$HERE/fixtures.csv" ] && [ "$SCRIPT" != make_fixtures ] && cp "$HERE/fixtures.csv" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" "$MATLAB" -singleCompThread -batch "addpath('$DYNARE_REF/matlab'); $(basename "$SCRIPT")" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
grep -E "^===|Error|error|done" "$TMP/run.log" | tail -40
echo "exit status $status"
exit $status
