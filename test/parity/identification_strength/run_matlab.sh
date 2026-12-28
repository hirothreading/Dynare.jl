#!/bin/bash
# Runs a MATLAB script of this folder with MATLAB Dynare 7.2, on copies in a temporary folder and in batch mode with output redirected (CLAUDE.md section 6).
# Override paths with DYNARE_REF / MATLAB / OUT_DIR.
# Usage: run_matlab.sh [make_fixtures]   (ONLY=case1,case2 for some cases; it waits until no other MATLAB runs: one session at a time)
set -u
SCRIPT=${1:-make_fixtures}
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d)
mkdir "$TMP/identification_strength" "$TMP/identification" "$TMP/sw2007" "$TMP/params_derivs"
cp "$HERE/../sw2007/sw2007_common.inc" "$TMP/sw2007/"
cp "$HERE/../params_derivs/nkm.mod" "$TMP/params_derivs/"
cp "$HERE"/../identification/*.mod "$TMP/identification/"
cp "$HERE"/*.m "$HERE"/*.mod "$HERE/cases.txt" "$HERE/../_common/fx.m" "$HERE/../_common/use_stock_dynare72.m" "$HERE/../_common/use_replaced_dynare72.m" "$TMP/identification_strength/"
cd "$TMP/identification_strength"
echo "running MATLAB in $TMP/identification_strength (log: $TMP/identification_strength/run.log)"
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
while ps -axo command | grep "^/[^ ]*/MATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 5; done
OUT_DIR="${OUT_DIR:-$HERE}" ONLY="${ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > run.log 2>&1 < /dev/null
status=$?
tail -3 run.log
echo "exit status $status"
exit $status
