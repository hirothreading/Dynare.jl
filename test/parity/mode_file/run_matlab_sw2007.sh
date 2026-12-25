#!/bin/bash
# Regenerates the Smets and Wouters (2007) mode_file fixtures (sw_*) with MATLAB Dynare 7.2, on copies in a
# temporary folder and in batch mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF /
# MATLAB. About 4 minutes (most of it the newrat search). MATLAB may crash at exit (status 137) after the
# outputs are complete (known).
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
if ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d)
cp "$HERE/make_fixtures_sw2007.m" "$HERE/../_common/fx.m" "$HERE/../sw2007/eval_point.m" "$TMP/"
cp "$HERE/../sw2007/sw2007_common.inc" "$HERE/../sw2007/usmodel_data.csv" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures_sw2007" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
