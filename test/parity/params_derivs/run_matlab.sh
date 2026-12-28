#!/bin/bash
# Runs the MATLAB script make_fixtures.m (or check_faults.m) of this folder with MATLAB Dynare 7.2, on copies in a temporary
# folder and in batch mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB.
# Usage: run_matlab.sh [make_fixtures | check_faults]   (about a minute; ONLY=case1,case2 for some cases; checks that no other MATLAB runs: one session at a time)
set -u
SCRIPT=${1:-make_fixtures}
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
if ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d)
# the models that include or name a file of another parity folder find it at the same relative path
mkdir "$TMP/params_derivs" "$TMP/sw2007" "$TMP/no_lags"
cp "$HERE/../sw2007/sw2007_common.inc" "$TMP/sw2007/"
cp "$HERE"/../no_lags/{fwd,bwd}.mod "$TMP/no_lags/"
cp "$HERE"/*.m "$HERE"/*.mod "$HERE"/cases.txt "$HERE/../_common/fx.m" "$HERE/../_common/use_stock_dynare72.m" "$TMP/params_derivs/"
cd "$TMP/params_derivs"
echo "running MATLAB in $TMP/params_derivs (log: $TMP/params_derivs/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" ONLY="${ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/params_derivs/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/params_derivs/run.log"
echo "exit status $status"
exit $status
