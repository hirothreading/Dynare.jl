#!/bin/bash
# Runs make_fixtures.m of this folder with MATLAB Dynare 7.2, on copies in a temporary folder, in batch mode with
# output redirected (CLAUDE.md section 6). Override paths with DYNARE_REF / MATLAB.
# julia_sv_steady.txt and julia_sw_saved.txt (inputs) are written by make_julia_files.jl.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
if ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d "${TMPDIR:-/tmp}/small2.XXXXXX")
cp "$HERE"/*.m "$HERE"/*.mod "$HERE"/*.inc "$HERE"/*_in.txt "$HERE"/julia_*.txt "$HERE/../_common/fx.m" "$TMP/"
cp "$HERE/../_common/use_stock_dynare72.m" "$HERE/../sw2007/sw2007_common.inc" "$HERE/../sw2007/usmodel_data.csv" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
grep -E "ERROR|missing|make_fixtures: done" "$TMP/run.log"
echo "exit status $status"
