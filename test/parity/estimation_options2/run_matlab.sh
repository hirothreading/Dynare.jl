#!/bin/bash
# Runs make_fixtures.m of this folder with MATLAB Dynare 7.2, on copies in a temporary folder and in batch mode with
# output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB; ONLY=run1,run2 limits the runs.
# Usage: run_matlab.sh [make_fixtures]   (about 2 minutes; one MATLAB session at a time)
#        run_matlab.sh make_noise        (fixtures_mode_check_noise.csv, from the committed fixtures; about 1 minute)
set -u
SCRIPT=${1:-make_fixtures}
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
if ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d)
cp "$HERE"/*.m "$HERE"/*.mod "$HERE"/*.inc "$HERE/../_common/fx.m" "$TMP/"
# inputs of the other parity folders (not copied into this folder)
cp "$HERE/../sw2007/sw2007_common.inc" "$HERE/../sw2007/usmodel_data.csv" "$HERE/../sw2007/usmodel_mode.mat" \
   "$HERE/../sw2007/eval_point.m" "$TMP/"
cp "$HERE/../fs2000_likelihood/fs2000_data.csv" "$HERE/../mode_file/fs2000_rho005_mode.mat" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" ONLY="${ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
