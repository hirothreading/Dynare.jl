#!/bin/bash
# Regenerates the MCMC fixtures with MATLAB Dynare 7.2, on copies in a temporary folder and in
# batch mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB.
# Usage: run_matlab.sh                         (all cases)
#        MCMC_ONLY=fs2000_replay run_matlab.sh  (one case: fs2000_replay, fs2000_default, nkm_replay)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d)
cp "$HERE/make_fixtures.m" "$HERE/nkm_pkf_mcmc.mod" "$TMP/"
cp "$HERE/../fs2000_likelihood/fs2000_rho005.mod" "$HERE/../fs2000_likelihood/fs2000_data.csv" "$TMP/"
cp "$HERE/../occbin_nkm/NKM_common.inc" "$HERE/../occbin_nkm/nkm_data.csv" "$HERE/../occbin_nkm/fixtures_mode.csv" "$TMP/"
cp "$HERE/../_common/use_stock_dynare72.m" "$TMP/"   # the fixture script runs stock Dynare 7.2 (PORTING_STATUS.md, "Local patches")
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="$HERE" MCMC_ONLY="${MCMC_ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
