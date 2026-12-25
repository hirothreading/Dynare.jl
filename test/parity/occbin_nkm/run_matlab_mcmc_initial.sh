#!/bin/bash
# Runs make_mcmc_initial_fixtures.m of this folder with MATLAB Dynare 7.2, on copies in a temporary folder, in batch mode with
# output redirected (CLAUDE.md section 6). Override paths with DYNARE_REF / MATLAB; OUT_DIR changes where the fixture goes.
# One MCMC run, about 1 minute. Usage: run_matlab_mcmc_initial.sh   (waits for any other working MATLAB session; the idle
# sessions of a MATLAB MCP server don't count)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
O="$HERE/../occbin_filter_options"
TMP=$(mktemp -d "${TMPDIR:-/tmp}/nkm_mcmc_initial.XXXXXX")
cp "$HERE"/make_mcmc_initial_fixtures.m "$HERE"/nkm_pkf_smoother_mcmc.mod "$HERE"/NKM_common.inc "$HERE"/nkm_data.csv \
   "$HERE"/fixtures_smoother_mcmc_pkf_*.csv "$HERE"/full_7.2/NKM_mh_mode_saved.mat "$O"/record_initial_state72.m "$O"/write_initial_state72.m \
   "$HERE"/../_common/use_stock_dynare72.m "$HERE"/../_common/use_replaced_dynare72.m "$HERE"/../_common/fx.m "$TMP/"
cd "$TMP"
echo "MATLAB will run in $TMP (log: $TMP/run.log)"
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 5; done
OUT_DIR="${OUT_DIR:-$HERE}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_mcmc_initial_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
grep -E "^(RESULT|make_mcmc)" "$TMP/run.log"
tail -5 "$TMP/run.log"
echo "exit status $status"
exit $status
