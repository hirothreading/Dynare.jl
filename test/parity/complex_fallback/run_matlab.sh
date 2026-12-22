#!/bin/bash
# Runs make_fixtures.m with MATLAB Dynare 7.2 on copies in a temporary folder, in batch mode with
# output redirected (CLAUDE.md section 6). One MATLAB session at a time on the Mac mini.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
while pgrep -x MATLAB_maca64 > /dev/null; do echo "another MATLAB session is running; waiting"; sleep 20; done
TMP=$(mktemp -d)
cp "$HERE"/*.m "$HERE"/*.mod "$TMP/"
cd "$TMP"
echo "temporary folder: $TMP"
OUT_DIR="$HERE" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?; tail -3 "$TMP/run.log"; echo "exit status $status (full log: $TMP/run.log)"; exit $status
