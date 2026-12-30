#!/bin/bash
# Runs a MATLAB script of this folder (make_fixtures or make_point) with MATLAB Dynare 7.2, on copies in a temporary folder and in batch mode with output redirected
# (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB, the folder of the output with OUT_DIR. Usage: run_matlab.sh [make_fixtures]   (about two minutes; ONLY=toy,nkm: some models)
set -u
SCRIPT=${1:-make_fixtures}
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
if ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
ROOT=$(mktemp -d); TMP=$ROOT/gsa_stability; mkdir -p "$TMP" "$ROOT/sw2007" "$ROOT/params_derivs"
cp "$HERE"/*.m "$HERE"/*.mod "$HERE"/*.csv "$HERE"/*.txt "$HERE"/*.mat "$HERE/../_common/use_stock_dynare72.m" "$HERE/../_common/use_replaced_dynare72.m" "$TMP/" 2>/dev/null
cp "$HERE/../sw2007/sw2007_common.inc" "$ROOT/sw2007/"; cp "$HERE/../params_derivs/nkm.mod" "$ROOT/params_derivs/"
cd "$TMP"
OUT_DIR="${OUT_DIR:-$HERE}" ONLY="${ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/run.log" 2>&1 < /dev/null
# (MATLAB can crash at exit, after the script: the last line counts)
grep -q "$SCRIPT: done" "$TMP/run.log"; status=$?
[ $status -eq 0 ] || tail -40 "$TMP/run.log"
echo "log: $TMP/run.log, exit status $status"
exit $status
