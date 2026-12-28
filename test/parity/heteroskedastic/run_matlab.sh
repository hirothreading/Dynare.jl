#!/bin/bash
# Runs a MATLAB script of this folder (make_fixtures by default) with MATLAB Dynare 7.2, on copies in a temporary folder and in
# batch mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB.
# Usage: run_matlab.sh [make_fixtures]   (ONLY=run1,run2 for some runs; one MATLAB session at a time)
set -u
SCRIPT=${1:-make_fixtures}
HERE=$(cd "$(dirname "$0")" && pwd)
P="$HERE/.."
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
if ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d)
cp "$HERE"/*.m "$HERE"/*.inc "$HERE"/*.csv "$HERE"/cases*.txt "$P/_common/fx.m" "$P/_common/use_stock_dynare72.m" "$TMP/"
cp "$P/sw2007/sw2007_common.inc" "$P/sw2007/usmodel_data.csv" "$P/estimation_options2/fs2000_common.inc" \
   "$P/fs2000_likelihood/fs2000_data.csv" "$P/likelihood_filters/tr_common.inc" "$P/likelihood_filters/data.csv" \
   "$P/likelihood_filters/tr_data_missing.csv" "$P/occbin_nkm/NKM_common.inc" "$P/occbin_nkm/nkm_data.csv" \
   "$P/occbin_filter_options/nkm_rw.inc" "$P/occbin_filter_options/occopt_rw_full.csv" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" ONLY="${ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
