#!/bin/bash
# Runs make_fixtures.m of this folder with MATLAB Dynare 7.2, on copies in a temporary folder, in
# batch mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB / OUT_DIR.
# Usage: run_matlab.sh             (about 4 minutes)
#        ONLY=se_cf,se_ref run_matlab.sh   (some runs only, for debugging: use OUT_DIR=<scratch>)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d "${TMPDIR:-/tmp}/side_effects.XXXXXX")
cp "$HERE"/*.m "$HERE"/*.mod "$TMP/"
# inputs of ../sw2007 and ../occbin_nkm (not copied into this folder)
cp "$HERE/../sw2007/sw2007_common.inc" "$HERE/../sw2007/usmodel_data.csv" "$HERE/../sw2007/usmodel_mode.mat" "$TMP/"
cp "$HERE/../occbin_nkm/NKM_common.inc" "$HERE/../occbin_nkm/nkm_data.csv" "$TMP/"
cp "$HERE/../_common/use_stock_dynare72.m" "$TMP/"   # the fixture script runs stock Dynare 7.2 (PORTING_STATUS.md, "Local patches")
cd "$TMP"
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 2; done
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" ONLY="${ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
if grep -q "^make_fixtures: done" "$TMP/run.log"; then
  echo "make_fixtures finished (MATLAB exit status $status); the full log is $TMP/run.log"
  exit 0
fi
echo "make_fixtures did NOT finish (MATLAB exit status $status); the full log is $TMP/run.log"
exit 1
