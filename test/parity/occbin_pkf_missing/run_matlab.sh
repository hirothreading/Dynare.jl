#!/bin/bash
# Runs one of this folder's MATLAB scripts with MATLAB Dynare 7.2, on copies in a temporary folder and in
# batch mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB.
# Usage: run_matlab.sh [make_fixtures]  (the likelihood fixtures; PKF_ME_ESTIMATED=1 for fixtures_estimated.csv, me folder only)
#        run_matlab.sh make_smoother_fixtures   (the smoother fixtures, see README.md)
#        run_matlab.sh scan_smoother_branches   (me folder: SCAN_MOD=nkm_pkf_me_smoother SCAN_EXTRA=<n>; writes smoother_branch_scan.csv/.txt)
set -u
SCRIPT=${1:-make_fixtures}
HERE=$(cd "$(dirname "$0")" && pwd)
N="$HERE/../occbin_nkm"
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d)
for f in "$HERE"/*.m "$HERE"/*.mod "$HERE"/*.inc "$HERE"/*.mat; do [ -f "$f" ] && cp "$f" "$TMP/"; done
[ -f "$HERE/nkm_data_missing.csv" ] && cp "$HERE/nkm_data_missing.csv" "$TMP/"
[ -f "$HERE/smoother_branch_scan.csv" ] && cp "$HERE/smoother_branch_scan.csv" "$TMP/"
cp "$N/nkm_mode_file_point.csv" "$N/pkf_branch_scan.csv" "$N/NKM_common.inc" "$N/nkm_data.csv" "$N/fixtures_mode.csv" "$TMP/"
cp "$N/smoother_lib.m" "$N/smoother_fixture_set.m" "$N/smoother_instrument.m" "$N/smoother_uninstrument.m" "$N/scan_smoother_branches.m" "$TMP/"
[ -f "$HERE/$SCRIPT.m" ] && cp "$HERE/$SCRIPT.m" "$TMP/"
cp "$HERE/../_common/use_stock_dynare72.m" "$TMP/"   # the fixture script runs stock Dynare 7.2 (PORTING_STATUS.md, "Local patches")
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="$HERE" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
