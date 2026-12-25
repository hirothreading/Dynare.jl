#!/bin/bash
# Runs make_fixtures.m of this folder with MATLAB Dynare 7.2, on copies in a temporary folder, in batch mode with output
# redirected (CLAUDE.md section 6). Override paths with DYNARE_REF / MATLAB; PART = a, b or c runs one part, ONLY some cases
# of part c; OUT_DIR changes where the fixtures go (a partial run overwrites both files: give it another folder).
# Usage: run_matlab.sh   (waits for any other MATLAB session: one at a time)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
P="$HERE/.."; N="$P/occbin_nkm"
TMP=$(mktemp -d "${TMPDIR:-/tmp}/lik_init45.XXXXXX")
cp "$HERE"/make_fixtures.m "$HERE"/*.inc "$HERE"/cases_*.txt "$P"/_common/*.m "$P"/likelihood_filters/tr_common.inc \
   "$P"/likelihood_filters/data.csv "$P"/likelihood_filters/tr_data_missing.csv "$P"/sw2007/sw2007_common.inc "$P"/sw2007/usmodel_data.csv \
   "$P"/sw2007/usmodel_mode.mat "$P"/covariance_checks/ccs_diffuse.csv "$P"/covariance_checks/ccs_diffuse_missing.csv \
   "$N"/NKM_common.inc "$N"/nkm_data.csv "$N"/nkm_mode_file_point.csv "$N"/fixtures_mode.csv "$N"/pkf_branch_scan.csv \
   "$N"/full_7.2/NKM_mh_mode_saved.mat "$P"/occbin_ivf/nkm_data_missing_ivf.csv "$P"/occbin_filter_options/nkm_rw.inc \
   "$P"/occbin_filter_options/occopt_rw_*.csv "$TMP/"
cd "$TMP"
echo "MATLAB will run in $TMP (log: $TMP/run.log)"
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 5; done
OUT_DIR="${OUT_DIR:-$HERE}" PART="${PART:-}" ONLY="${ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
grep -E "^(CASE|POINT|PSTAR|NOISE|Dynare files|make_fixtures|Error|\{)" "$TMP/run.log"
echo "exit status $status"
exit $status
