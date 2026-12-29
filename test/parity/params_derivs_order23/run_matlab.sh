#!/bin/bash
# Runs the MATLAB script make_fixtures.m of this folder with MATLAB Dynare 7.2, on copies in a temporary folder and in batch mode with output redirected
# (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB / OUT_DIR.
# Usage: run_matlab.sh [make_fixtures]   (about two minutes; ONLY=case1,case2 for some cases; waits until no other MATLAB runs: one session at a time)
set -u
SCRIPT=${1:-make_fixtures}
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
while ps -axo command | grep "^/[^ ]*/MATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 5; done
TMP=$(mktemp -d)
# the models of the other parity folders are at the same relative path
mkdir "$TMP/params_derivs_order23" "$TMP/params_derivs" "$TMP/identification"
cp "$HERE/../params_derivs/nkm.mod" "$TMP/params_derivs/"
cp "$HERE"/../identification/{kim2,BrockMirman,fs2000_corr}.mod "$TMP/identification/"
cp "$HERE"/*.m "$HERE"/*.mod "$HERE/cases.txt" "$HERE"/../_common/{fx,use_stock_dynare72,use_replaced_dynare72}.m "$TMP/params_derivs_order23/"
cd "$TMP/params_derivs_order23"
echo "running MATLAB in $TMP/params_derivs_order23 (log: $TMP/params_derivs_order23/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" ONLY="${ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > run.log 2>&1 < /dev/null
status=$?
grep "^$SCRIPT: done" run.log || tail -30 run.log
echo "exit status $status"
exit $status
