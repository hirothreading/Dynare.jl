#!/bin/bash
# Runs make_fixtures.m with MATLAB Dynare 7.2, on copies in a temporary folder and in batch mode with output
# redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB; ONLY=run1,run2 selects runs, OUT_DIR
# the output folder.
# Usage: run_matlab.sh   (writes usmodel_data_missing.csv, fixtures_values.csv, fixtures_info.csv,
#                         matlab_sw_cov_hv.mat)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
S="$HERE/../sw2007"
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d "${TMPDIR:-/tmp}/sw_cov.XXXXXX")
cp "$HERE"/make_fixtures.m "$HERE"/sw_cov_*.mod "$S/sw2007_common.inc" "$S/usmodel_data.csv" "$S/usmodel_mode.mat" \
   "$HERE/../_common/fx.m" "$HERE/../_common/use_stock_dynare72.m" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
# waits for any other working MATLAB session; the idle sessions of a MATLAB MCP server don't count
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 5; done
OUT_DIR="${OUT_DIR:-$HERE}" ONLY="${ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
