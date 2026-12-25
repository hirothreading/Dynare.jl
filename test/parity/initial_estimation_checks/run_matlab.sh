#!/bin/bash
# Runs make_fixtures.m of this folder with MATLAB Dynare 7.2, on copies in a temporary folder, in batch mode
# with output redirected (CLAUDE.md section 6). Inputs of other folders: ../covariance_checks/cc_model.inc and
# cc_data.csv, cc_diffuse.inc and ccs_diffuse*.csv (written by its make_fixtures_smoother.m), ../occbin_nkm/NKM_common.inc and nkm_data.csv, ../_common/use_stock_dynare72.m. Override paths
# with DYNARE_REF / MATLAB; PART=a, b, c, d or e runs one part, OUT_DIR changes where the fixtures go.
# Usage: run_matlab.sh   (waits for any other MATLAB session: one at a time)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 5; done
TMP=$(mktemp -d "${TMPDIR:-/tmp}/initial_estimation_checks.XXXXXX")
cp "$HERE"/*.m "$HERE"/*.inc "$HERE"/cases_*.txt "$HERE"/../covariance_checks/cc_model.inc "$HERE"/../covariance_checks/cc_data.csv \
   "$HERE"/../covariance_checks/cc_diffuse.inc "$HERE"/../covariance_checks/ccs_diffuse*.csv \
   "$HERE"/../occbin_nkm/NKM_common.inc "$HERE"/../occbin_nkm/nkm_data.csv "$HERE"/../_common/use_stock_dynare72.m "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
grep -E "^(CASE|POINT|TIMING|Dynare files)" "$TMP/run.log"
echo "exit status $status"
exit $status
