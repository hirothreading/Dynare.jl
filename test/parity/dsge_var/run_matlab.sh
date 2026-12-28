#!/bin/bash
# Runs a MATLAB script of this folder (make_inputs, make_fixtures, make_noise or make_behaviour) with MATLAB Dynare 7.2, on copies in a temporary folder and in
# batch mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB / OUT_DIR.
# Usage: run_matlab.sh [make_fixtures]   (ONLY=case1,case2 for some cases; checks that no other MATLAB runs: one session at a time)
set -u
SCRIPT=${1:-make_fixtures}
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
if ps -axo command | grep "MacOS/[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d)
cp "$HERE"/*.m "$HERE"/*.mod "$HERE/cases.txt" "$HERE/behaviour_cases.txt" "$HERE/../sw2007/sw2007_common.inc" "$HERE/../sw2007/usmodel_data.csv" \
   "$HERE/../_common/fx.m" "$HERE/../_common/use_stock_dynare72.m" "$TMP/"
if [ "$SCRIPT" != make_inputs ]; then cp "$HERE/growth_data.csv" "$HERE/datarabanal_hybrid.csv" "$TMP/"; fi
if [ "$SCRIPT" = make_noise ]; then cp "$HERE"/fixtures_*.csv "$HERE"/points_*.csv "$TMP/"; fi
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" ONLY="${ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
