#!/bin/bash
# Runs make_fixtures.m of this folder with MATLAB Dynare 7.2, on copies in a temporary folder, in batch mode with output
# redirected (CLAUDE.md section 6). Override paths with DYNARE_REF / MATLAB; PART = a, b or c runs one part, OUT_DIR
# changes where the fixtures go. Usage: run_matlab.sh   (waits for any other MATLAB session: one at a time)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
N="$HERE/../occbin_nkm"
TMP=$(mktemp -d "${TMPDIR:-/tmp}/occbin_filter_options.XXXXXX")
cp "$HERE"/make_fixtures.m "$HERE"/nkm_rw.inc "$HERE"/cases_*.txt "$N"/NKM_common.inc "$N"/nkm_data.csv "$N"/nkm_mode_file_point.csv \
   "$N"/fixtures_mode.csv "$N"/pkf_branch_scan.csv "$N"/full_7.2/NKM_mh_mode_saved.mat "$HERE"/../occbin_ivf/nkm_data_missing_ivf.csv \
   "$HERE"/../_common/use_stock_dynare72.m "$TMP/"
cd "$TMP"
echo "MATLAB will run in $TMP (log: $TMP/run.log)"
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 5; done
OUT_DIR="${OUT_DIR:-$HERE}" PART="${PART:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
grep -E "^(CASE|POINT|DIFF|TIMING|Dynare files|make_fixtures)" "$TMP/run.log"
tail -5 "$TMP/run.log"
echo "exit status $status"
exit $status
