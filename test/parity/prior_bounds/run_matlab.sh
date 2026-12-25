#!/bin/bash
# Runs make_fixtures.m of this folder with MATLAB Dynare 7.2, on copies in a temporary folder, in batch mode
# with output redirected (CLAUDE.md section 6). Override paths with DYNARE_REF / MATLAB; PART=priors, errors,
# models or mode runs one part, OUT_DIR changes where the fixtures go. PART=noise runs make_noise.m instead (the
# measured noise of prior i8, after the fixtures: it reads fixtures_priors.csv of OUT_DIR), PART=trunc runs
# make_fixtures_trunc.m (the option prior_trunc, README_trunc.md).
# Usage: run_matlab.sh   (waits for any other MATLAB session: one at a time)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 5; done
TMP=$(mktemp -d "${TMPDIR:-/tmp}/prior_bounds.XXXXXX")
cp "$HERE"/*.m "$HERE"/*.inc "$HERE"/*.mod "$HERE"/cases_errors.txt "$HERE"/cases_trunc.txt "$HERE"/../priors_shocks/ps_model.inc \
   "$HERE"/../sw2007/usmodel_data.csv "$HERE"/../covariance_checks/cc_data.csv "$HERE"/../occbin_nkm/NKM_common.inc \
   "$HERE"/../occbin_nkm/nkm_data.csv "$HERE"/../_common/use_stock_dynare72.m "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
SCRIPT=make_fixtures
[ "${PART:-}" = noise ] && SCRIPT=make_noise
[ "${PART:-}" = trunc ] && SCRIPT=make_fixtures_trunc
OUT_DIR="${OUT_DIR:-$HERE}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
grep -E "^(CASE|POINT|TIMING|BASE|RUN|MODE|REPLAY|Dynare files)" "$TMP/run.log"
echo "exit status $status"
exit $status
