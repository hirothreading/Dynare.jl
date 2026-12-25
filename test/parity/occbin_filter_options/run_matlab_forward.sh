#!/bin/bash
# Runs make_fixtures_forward.m of this folder with MATLAB Dynare 7.2, on copies in a temporary folder, in batch mode with output
# redirected (CLAUDE.md section 6). Override paths with DYNARE_REF / MATLAB; OUT_DIR changes where the fixture goes.
# Usage: run_matlab_forward.sh   (waits for any other MATLAB session: one at a time)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d "${TMPDIR:-/tmp}/occbin_filter_forward.XXXXXX")
cp "$HERE"/make_fixtures_forward.m "$HERE"/unit_forward.inc "$HERE"/cases_forward.txt "$HERE"/occopt_rw_full.csv \
   "$HERE"/../_common/use_stock_dynare72.m "$HERE"/../_common/fx.m "$TMP/"
cd "$TMP"
echo "MATLAB will run in $TMP (log: $TMP/run.log)"
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 5; done
OUT_DIR="${OUT_DIR:-$HERE}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures_forward" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
grep -E "^(CASE|POINT|Dynare files|make_fixtures|Error|\{)" "$TMP/run.log"
echo "exit status $status"
exit $status
