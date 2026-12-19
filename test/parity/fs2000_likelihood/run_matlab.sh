#!/bin/bash
# Regenerates fixtures.csv with MATLAB Dynare 7.2, on copies in a temporary folder and in
# batch mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d)
cp "$HERE/fs2000.mod" "$HERE/fs2000_data.csv" "$HERE/make_fixtures.m" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
FIXTURE_OUT="$HERE/fixtures.csv" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" \
    > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -5 "$TMP/run.log"
exit $status
