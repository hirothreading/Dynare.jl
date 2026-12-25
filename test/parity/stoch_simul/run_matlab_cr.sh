#!/bin/bash
# Runs make_fixtures_cr.m (stoch_simul with dr = cycle_reduction, README.md "Cycle reduction") with
# MATLAB Dynare 7.2, on copies in a temporary folder and in batch mode with output redirected
# (CLAUDE.md section 6). Override paths with DYNARE_REF / MATLAB / OUT_DIR.
# Usage: ./run_matlab_cr.sh      (writes fixtures_cr.csv, fixtures_cr_dr.csv and <model>/cr_*.mod here)
# Before starting, it waits while another MATLAB session runs on this machine (one at a time).
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
OUT_DIR=${OUT_DIR:-$HERE}
TMP=$(mktemp -d)
cp "$HERE/make_fixtures_cr.m" "$TMP/"
for m in example1 fs2000 sw2007 nocurrent; do
  mkdir -p "$TMP/models/$m"
  cp "$HERE/$m/common.inc" "$TMP/models/$m/"
done
cd "$TMP"
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 2; done
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="$OUT_DIR" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures_cr" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
grep "^CASE" "$TMP/run.log"
tail -2 "$TMP/run.log"
if grep -q "^make_fixtures_cr: done" "$TMP/run.log"; then
  echo "make_fixtures_cr finished (MATLAB exit status $status); the full log is $TMP/run.log"
  exit 0
fi
echo "make_fixtures_cr did not finish (MATLAB exit status $status); see $TMP/run.log"
exit 1
