#!/bin/bash
# Regenerates the IVF fixtures with MATLAB Dynare 7.2, on copies in a temporary folder and in
# batch mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB.
# Usage: run_matlab.sh (about 1 minute); IVF_MISSING=1 run_matlab.sh for the case with missing
#        observations only
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d)
cp "$HERE/make_fixtures.m" "$HERE/nkm_ivf_missing.mod" "$HERE/nkm_data_missing_ivf.csv" "$TMP/"
N="$HERE/../occbin_nkm"; cp "$N/nkm_ivf.mod" "$N/nkm_mode_file_point.csv" "$N/points_to_evaluate.csv" "$N/pkf_branch_scan.csv" "$TMP/"
cp "$HERE/../occbin_nkm/NKM_common.inc" "$HERE/../occbin_nkm/nkm_data.csv" "$HERE/../occbin_nkm/fixtures_mode.csv" "$TMP/"
cp "$HERE/../_common/use_stock_dynare72.m" "$TMP/"   # the fixture script runs stock Dynare 7.2 (PORTING_STATUS.md, "Local patches")
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="$HERE" IVF_MISSING="${IVF_MISSING:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
