#!/bin/bash
# Regenerates the fixtures of the PKF with measurement errors with MATLAB Dynare 7.2, on copies in a temporary folder and in
# batch mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB.
# Usage: run_matlab.sh (under a minute); PKF_ME_ESTIMATED=1 run_matlab.sh for the case with an
#        estimated measurement error only (fixtures_estimated.csv)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d)
cp "$HERE/make_fixtures.m" "$HERE/nkm_pkf_me.mod" "$HERE/nkm_pkf_me_est.mod" "$HERE/NKM_common_me_est.inc" "$TMP/"
N="$HERE/../occbin_nkm"; cp "$N/nkm_mode_file_point.csv" "$N/pkf_branch_scan.csv" "$TMP/"
cp "$HERE/../occbin_nkm/NKM_common.inc" "$HERE/../occbin_nkm/nkm_data.csv" "$HERE/../occbin_nkm/fixtures_mode.csv" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="$HERE" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
