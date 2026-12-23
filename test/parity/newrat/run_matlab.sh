#!/bin/bash
# Regenerates the newrat fixtures with MATLAB Dynare 7.2, on copies in a temporary folder and in
# batch mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB.
# Usage: run_matlab.sh   (about 15 minutes: the NKM search takes most of it)
#        NEWRAT_ONLY_TOY=1 run_matlab.sh   (only the closed-form layer, seconds)
#        NEWRAT_ONLY_IVF=1 run_matlab.sh   (only the NKM run with the inversion filter, a prefix)
#        NEWRAT_ONLY_IVF_RESTART=1 run_matlab.sh   (only newrat restarted twice from the end of that run, and
#                                                   the estimation command from the second start; about 4 minutes)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d)
cp "$HERE/make_fixtures.m" "$HERE/toy_objective.m" "$TMP/"
cp "$HERE/../fs2000_likelihood/fs2000_rho005.mod" "$HERE/../fs2000_likelihood/fs2000_data.csv" "$TMP/"
cp "$HERE/../occbin_nkm/NKM_common.inc" "$HERE/../occbin_nkm/nkm_pkf.mod" "$HERE/../occbin_nkm/nkm_ivf.mod" "$HERE/../occbin_nkm/nkm_data.csv" "$TMP/"
cp "$HERE/../_common/use_stock_dynare72.m" "$TMP/"   # the fixture script runs stock Dynare 7.2 (PORTING_STATUS.md, "Local patches")
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="$HERE" NEWRAT_ONLY_IVF="${NEWRAT_ONLY_IVF:-}" NEWRAT_ONLY_IVF_RESTART="${NEWRAT_ONLY_IVF_RESTART:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
