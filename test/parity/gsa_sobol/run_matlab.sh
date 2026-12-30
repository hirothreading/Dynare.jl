#!/bin/bash
# Runs make_fixtures.m with MATLAB Dynare 7.2 on a copy in a temporary folder, in batch mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB,
# the folder of the output with OUT_DIR. Usage: run_matlab.sh   (under a minute)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
if ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d)
cp "$HERE"/*.m "$TMP/"
cd "$TMP"
OUT_DIR="${OUT_DIR:-$HERE}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); dynare_config(); make_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
grep -q "make_fixtures: done" "$TMP/run.log"; status=$?
tail -3 "$TMP/run.log"
echo "log: $TMP/run.log, exit status $status"
exit $status
