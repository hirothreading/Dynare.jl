#!/bin/bash
# Runs a MATLAB script of this folder (make_fixtures, make_behaviour, make_behaviour_noise, make_noise or make_replay_noise) with MATLAB Dynare 7.2, on copies in a temporary folder and in batch mode
# with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB.
# Usage: run_matlab.sh [make_fixtures]   (a few minutes; ONLY=case1,case2 for some cases; checks that no other MATLAB runs: one session at a time)
set -u
SCRIPT=${1:-make_fixtures}
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
if ps -axo command | grep "^/[^ ]*/MATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d)
# the data and the common parts of the models are those of ../gmm_smm
G="$HERE/../gmm_smm"
cp "$HERE"/*.m "$HERE"/*.mod "$G"/*.inc "$G"/ansch_data.mat "$G"/rbc_data.mat "$G"/sw_data.csv "$G"/nkm_data.csv "$G"/nudge_start.m "$HERE/../sw2007/sw2007_common.inc" "$TMP/"
ls "$HERE"/*.csv > /dev/null 2>&1 && cp "$HERE"/*.csv "$TMP/"
[ -f "$HERE/matlab_behaviour.txt" ] && cp "$HERE/matlab_behaviour.txt" "$TMP/"
cp "$HERE/../_common/fx.m" "$HERE/../_common/use_stock_dynare72.m" "$HERE/../_common/use_replaced_dynare72.m" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" ONLY="${ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
