#!/bin/bash
# Runs make_fixtures.m of this folder with MATLAB Dynare 7.2, on copies in a temporary folder, in batch mode
# with output redirected (CLAUDE.md section 6). Override paths with DYNARE_REF / MATLAB; the output folder
# with OUT_DIR (default: this folder, which replaces the committed fixtures.csv).
# Usage: run_matlab.sh   (under a minute; waits for any other MATLAB session: one at a time)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 5; done
TMP=$(mktemp -d "${TMPDIR:-/tmp}/ur.XXXXXX")
cp "$HERE"/*.m "$HERE"/*.mod "$HERE"/*.inc "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
grep POINT "$TMP/run.log"
echo "exit status $status"
exit $status
