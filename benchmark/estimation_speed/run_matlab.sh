#!/bin/bash
# Runs time_matlab_newrat.m with MATLAB Dynare 7.2 on copies in a temporary folder, in batch mode
# with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB.
# Usage: ONE_THREAD=1 REPS=5 run_matlab.sh   (ONE_THREAD=1: maxNumCompThreads(1))
# Mac Pro: DYNARE_REF=/Applications/Dynare/7.2-x86_64 MATLAB=/Applications/MATLAB_R2025b.app/bin/matlab
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d)
cp "$HERE/time_matlab_newrat.m" "$TMP/"
cp "$HERE/../../test/parity/occbin_nkm/NKM_common.inc" "$HERE/../../test/parity/occbin_nkm/nkm_pkf.mod" \
   "$HERE/../../test/parity/occbin_nkm/nkm_ivf.mod" "$HERE/../../test/parity/occbin_nkm/nkm_data.csv" "$TMP/"
cp "$HERE/../../test/parity/sw2007/sw2007_common.inc" "$HERE/../../test/parity/sw2007/sw2007_default.mod" \
   "$HERE/../../test/parity/sw2007/usmodel_data.csv" "$HERE/../../test/parity/sw2007/usmodel_mode.mat" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="$HERE" REPS="${REPS:-5}" ONE_THREAD="${ONE_THREAD:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); time_matlab_newrat" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -5 "$TMP/run.log"
echo "exit status $status"
exit $status
