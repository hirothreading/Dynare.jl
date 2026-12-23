#!/bin/bash
# Regenerates the fixtures_*.csv files with MATLAB Dynare 7.2, on copies in a temporary folder
# and in batch mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB.
# Usage: run_matlab.sh
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d)
cp "$HERE"/*.mod "$HERE/NKM_common.inc" "$HERE/make_fixtures.m" "$TMP/"
cp "$HERE/../_common/use_stock_dynare72.m" "$TMP/"   # the fixture script runs stock Dynare 7.2 (PORTING_STATUS.md, "Local patches")
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
FIXTURE_DIR="$HERE" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" \
    > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -2 "$TMP/run.log"
echo "exit status $status"
exit $status
