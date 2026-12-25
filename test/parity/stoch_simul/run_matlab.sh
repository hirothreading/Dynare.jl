#!/bin/bash
# Runs make_fixtures.m for one model with MATLAB Dynare 7.2, on copies in a temporary folder and in
# batch mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB / OUT_DIR.
# Usage: run_matlab.sh example1|example2|caldara2012     (writes fixtures_<model>_*.csv, shocks_<model>.csv,
#                                                        checks_<model>.txt, printed_<model>.txt here and the
#                                                        generated <model>/<case>.mod files and <model>/cases.csv)
#        ONLY=a_o1,c_o2 run_matlab.sh example1           (a few cases for debugging: use OUT_DIR=<scratch>,
#                                                        the fixtures are incomplete)
# Before starting, it waits while another MATLAB session runs on this machine (CLAUDE.md §6: one at a time).
set -u
MODEL=${1:?usage: run_matlab.sh example1|example2|caldara2012}
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
OUT_DIR=${OUT_DIR:-$HERE}
mkdir -p "$OUT_DIR/$MODEL"
TMP=$(mktemp -d)
cp "$HERE"/*.m "$TMP/"
cp "$HERE/$MODEL/common.inc" "$TMP/"
cd "$TMP"
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 2; done
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="$OUT_DIR" MODEL="$MODEL" ONLY="${ONLY:-}" DYNARE_ROOT="$DYNARE_REF/matlab" \
  "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
# MATLAB R2026a sometimes crashes (SIGKILL, "fatal error" in a pthread cleanup) when it exits, after the script has
# finished; success = the script reached its last line
if grep -q "^make_fixtures: done" "$TMP/run.log"; then
  echo "make_fixtures finished (MATLAB exit status $status); the full log is $TMP/run.log"
  exit 0
fi
echo "make_fixtures did NOT finish (MATLAB exit status $status); the full log is $TMP/run.log"
exit 1
