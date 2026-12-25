#!/bin/bash
# Runs make_fallback_fixtures.m with MATLAB Dynare 7.2 on copies of fallback/*.mod in a temporary
# folder (batch mode, output redirected; CLAUDE.md §6). Writes fixtures_fallback.csv here.
# Override paths with DYNARE_REF / MATLAB / OUT_DIR.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
OUT_DIR=${OUT_DIR:-$HERE}
TMP=$(mktemp -d "${TMPDIR:-/tmp}/fallback.XXXXXX")
cp "$HERE/make_fallback_fixtures.m" "$HERE"/fallback/*.mod "$HERE"/fallback/*.inc "$TMP/"
cp "$HERE/linear/common.inc" "$TMP/common.inc"
cp "$HERE/sw2007/common.inc" "$TMP/sw2007_ss.inc"
cd "$TMP"
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 2; done
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="$OUT_DIR" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fallback_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -6 "$TMP/run.log"
if grep -q "^make_fallback_fixtures: done" "$TMP/run.log"; then
  echo "make_fallback_fixtures finished (MATLAB exit status $status); the full log is $TMP/run.log"
  exit 0
fi
echo "make_fallback_fixtures did NOT finish (MATLAB exit status $status); the full log is $TMP/run.log"
exit 1
