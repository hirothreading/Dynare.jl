#!/bin/bash
# Runs time_matlab.m with MATLAB Dynare 7.2 on copies in a temporary folder, in batch mode with
# output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d)
N="$HERE/../../test/parity/occbin_nkm"
cp "$HERE/time_matlab.m" "$HERE/../../test/parity/mcmc/nkm_pkf_mcmc.mod" "$N/NKM_common.inc" "$N/nkm_data.csv" "$N/fixtures_mode.csv" \
   "$HERE/../../test/parity/_common/use_stock_dynare72.m" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 5; done
OUT_DIR="$HERE" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); time_matlab" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
