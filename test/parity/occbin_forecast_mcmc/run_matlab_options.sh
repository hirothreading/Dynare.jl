#!/bin/bash
# Runs make_fixtures_options.m with MATLAB Dynare 7.2, on copies in a temporary folder and in batch mode with output
# redirected (CLAUDE.md section 6). Override paths with DYNARE_REF / MATLAB; OUT_DIR changes where the fixtures go, ONLY (a
# regular expression of the cases) runs some of them, for exploration. Fourteen short MCMC runs, about 10 minutes.
# Usage: run_matlab_options.sh   (waits for any other working MATLAB session; the idle sessions of a MATLAB MCP server don't
# count)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
N="$HERE/../occbin_nkm"; O="$HERE/../occbin_filter_options"; C="$HERE/../_common"
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d "${TMPDIR:-/tmp}/occbin_forecast_options.XXXXXX")
cp "$HERE/make_fixtures_options.m" "$HERE/nkm_forecast_mcmc_options.mod" "$N/NKM_common.inc" "$N/nkm_data.csv" \
   "$N/full_7.2/NKM_mh_mode_saved.mat" "$O/nkm_rw.inc" "$O/occopt_rw_full.csv" "$O/record_initial_state72.m" \
   "$O/write_initial_state72.m" "$C/fx.m" "$C/use_stock_dynare72.m" "$C/use_replaced_dynare72.m" "$C/use_fixed_diffuse_smoother72.m" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 5; done
OUT_DIR="${OUT_DIR:-$HERE}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures_options" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
grep -E "^(####|RESULT|make_fixtures)" "$TMP/run.log"
tail -5 "$TMP/run.log"
echo "exit status $status"
exit $status
