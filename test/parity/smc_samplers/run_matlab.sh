#!/bin/bash
# Runs make_fixtures.m with MATLAB Dynare 7.2, on copies in a temporary folder and in batch mode with output redirected (CLAUDE.md section 6).
# Override paths with DYNARE_REF / MATLAB / OUT_DIR.
# Usage: run_matlab.sh   (ONLY=hs_four,few for some cases, 'statistics' for the independent runs, with another OUT_DIR)
set -u
SCRIPT=${1:-make_fixtures}
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
if ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d)
cp "$HERE"/*.m "$HERE"/*.mod "$HERE"/*.txt "$HERE/../_common/fx.m" "$HERE/../_common/use_stock_dynare72.m" "$TMP/"
cp "$HERE"/../sw2007/{sw2007_common.inc,usmodel_data.csv} "$HERE"/../occbin_nkm/{NKM_common.inc,nkm_data.csv} "$HERE"/../gmm_smm/nkm_unconstrained.inc "$TMP/"
sed '/^estimated_params;/,$d' "$TMP/sw2007_common.inc" > "$TMP/sw2007_model.inc"
sed '/estimated_params;/,$d' "$TMP/NKM_common.inc" > "$TMP/nkm_model.inc"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" ONLY="${ONLY:-}" "$MATLAB" -singleCompThread -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
grep -E "^===|^make_fixtures|Error|error" "$TMP/run.log" | tail -60
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
