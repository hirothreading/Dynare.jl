#!/bin/bash
# Runs make_fixtures_smoother_diffuse.m of this folder with MATLAB Dynare 7.2, on copies in a temporary folder, in batch
# mode with output redirected (CLAUDE.md section 6). Override paths with DYNARE_REF / MATLAB; OUT_DIR changes where
# the fixtures go, ONLY=<case>,<case> runs some cases.
# Usage: run_matlab_smoother_diffuse.sh   (waits for any other MATLAB session: one at a time)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d "${TMPDIR:-/tmp}/covariance_checks_smoother_diffuse.XXXXXX")
cp "$HERE"/make_fixtures_smoother_diffuse.m "$HERE"/*.inc "$HERE"/cases_smoother_diffuse.txt "$HERE"/ccs_diffuse.csv \
   "$HERE"/ccs_diffuse_missing.csv "$HERE"/../_common/use_stock_dynare72.m "$HERE"/../_common/fx.m "$TMP/"
cd "$TMP"
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 5; done
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures_smoother_diffuse" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
grep -E "^(CASE|COMPLEX|TIMING|Dynare files)" "$TMP/run.log"
echo "exit status $status"
exit $status
