#!/bin/bash
# Runs make_fixtures_smoother_diffuse_fixed.m of this folder with MATLAB Dynare 7.2, stock and with the lines of
# ../_common/use_fixed_diffuse_smoother72.m corrected, on copies in a temporary folder, in batch mode with output redirected
# (CLAUDE.md section 6). Override paths with DYNARE_REF / MATLAB; OUT_DIR changes where the fixtures go.
# Usage: run_matlab_smoother_diffuse_fixed.sh   (waits for any other working MATLAB session; the idle sessions of a MATLAB
# MCP server don't count)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d "${TMPDIR:-/tmp}/covariance_checks_smoother_diffuse_fixed.XXXXXX")
cp "$HERE"/make_fixtures_smoother_diffuse_fixed.m "$HERE"/*.inc "$HERE"/cases_smoother_diffuse.txt "$HERE"/ccs_diffuse.csv \
   "$HERE"/ccs_diffuse_missing.csv "$HERE"/ccsd_gaps.csv "$HERE"/ccsd_sum.csv "$HERE"/../_common/use_stock_dynare72.m \
   "$HERE"/../_common/use_fixed_diffuse_smoother72.m "$HERE"/../_common/fx.m "$TMP/"
cd "$TMP"
echo "MATLAB will run in $TMP (log: $TMP/run.log)"
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 5; done
OUT_DIR="${OUT_DIR:-$HERE}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures_smoother_diffuse_fixed" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
grep -E "^(CASE|RESULT|Dynare files|make_fixtures)" "$TMP/run.log"
tail -5 "$TMP/run.log"
echo "exit status $status"
exit $status
