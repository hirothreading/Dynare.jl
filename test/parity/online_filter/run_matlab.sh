#!/bin/bash
# Runs a MATLAB script of this folder (make_fixtures, make_noise or make_behaviour) with MATLAB Dynare 7.2, on copies in a temporary folder and in batch mode with
# output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB / OUT_DIR. The models are those of ../particle_filters.
# Usage: run_matlab.sh [make_fixtures]   (a few minutes; ONLY=case1,case2 for some cases; one MATLAB session at a time)
set -u
SCRIPT=${1:-make_fixtures}
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session on the Mac mini; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
if ps -axo command | grep "^/[^ ]*/MATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d)
PF="$HERE/../particle_filters"
cp -R "$HERE"/{online_lib,online_recorder,$SCRIPT}.m "$HERE"/*.inc "$HERE"/*.txt "$PF"/{nkm,nkm_states,sw,sw_growth,dsge,small}.inc "$PF"/{dsge_data,small_data,nkm_missing}.csv "$PF/recorder" \
   "$HERE/../_common/fx.m" "$HERE/../_common/use_stock_dynare72.m" "$HERE"/../sw2007/{sw2007_common.inc,usmodel_data.csv} "$HERE/../occbin_nkm/nkm_data.csv" "$TMP/"
ls "$HERE"/clouds.mat "$HERE"/values.csv > /dev/null 2>&1 && cp "$HERE"/clouds.mat "$HERE"/values.csv "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" ONLY="${ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
grep -a -E "^(CASE|MOVE)" "$TMP/run.log"
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
