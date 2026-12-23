#!/bin/bash
# Runs one of this folder's MATLAB scripts with MATLAB Dynare 7.2, on copies in a temporary folder
# and in batch mode with output redirected (CLAUDE.md §6). The scripts select the stock or the
# locally patched files of the install with ../_common/use_stock_dynare72.m (see README.md).
# Override paths with DYNARE_REF / MATLAB.
# Usage: run_matlab.sh scan_stock      (writes scan_stock.csv, scan_stock.txt; about 10 minutes)
#        run_matlab.sh make_fixtures   (writes fixtures_trap.csv, fixtures_solver_flag.csv, stock_switch_check.txt)
#        run_matlab.sh trace_stock_points (writes stock_trace.csv from fixtures_trap.csv)
#        run_matlab.sh make_trap_noise (writes trap_noise.csv from fixtures_trap.csv)
set -u
SCRIPT=${1:?usage: run_matlab.sh scan_stock|make_fixtures|trace_stock_points|make_trap_noise}
HERE=$(cd "$(dirname "$0")" && pwd)
NKM="$HERE/../occbin_nkm"
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d)
cp "$NKM/NKM_common.inc" "$NKM/nkm_pkf.mod" "$NKM/nkm_data.csv" "$NKM/nkm_mode_file_point.csv" \
   "$NKM/full_7.2/NKM_mh_mode_saved.mat" "$HERE"/*.mod "$HERE/$SCRIPT.m" \
   "$HERE/../_common/use_stock_dynare72.m" "$HERE/../_common/fx.m" "$TMP/"
[ -f "$HERE/scan_stock.csv" ] && cp "$HERE/scan_stock.csv" "$TMP/"
[ -f "$HERE/fixtures_trap.csv" ] && cp "$HERE/fixtures_trap.csv" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="$HERE" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
