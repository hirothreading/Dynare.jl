#!/bin/bash
# Regenerates the fixtures with MATLAB Dynare 7.2, on copies in a temporary folder and in
# batch mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB.
# Usage: run_matlab.sh [MODEL]   MODEL = fs2000 (default, writes fixtures.csv) or
#                                fs2000_rho005 (writes fixtures_fs2000_rho005.csv)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
MODEL=${1:-fs2000}
if [ "$MODEL" = fs2000 ]; then OUT=fixtures.csv; else OUT=fixtures_$MODEL.csv; fi
TMP=$(mktemp -d)
cp "$HERE/$MODEL.mod" "$HERE/fs2000_data.csv" "$HERE/make_fixtures.m" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
MODEL="$MODEL" FIXTURE_OUT="$HERE/$OUT" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" \
    > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -5 "$TMP/run.log"
exit $status
