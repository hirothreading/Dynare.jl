#!/bin/bash
# Runs make_fixtures.m (or make_noise.m) with MATLAB Dynare 7.2, on copies in a temporary folder and in batch mode with output redirected
# (CLAUDE.md section 6). Override paths with DYNARE_REF / MATLAB / OUT_DIR.
# Usage: run_matlab.sh [make_fixtures|make_noise]   (SECTIONS=replays,osr,estimation for some sections; ONLY=case1,case2 for some cases, with another OUT_DIR)
set -u
SCRIPT=${1:-make_fixtures}
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
if ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d)
cp "$HERE"/*.m "$HERE"/*.mod "$HERE"/*.txt "$HERE/../osr/nudge_parameters.m" "$HERE/../cmaes_commands/nudge_estimation.m" "$HERE/../_common/fx.m" "$HERE/../_common/use_stock_dynare72.m" "$TMP/"
cp "$HERE"/../osr/{osr_example,taylor_rule}.mod "$HERE"/../simplex/{sw_four,sw_few,sw_all,nkm}.mod "$HERE"/../sw2007/{sw2007_common.inc,usmodel_data.csv} \
   "$HERE"/../occbin_nkm/{NKM_common.inc,nkm_data.csv} "$TMP/"
sed '/^estimated_params;/,$d' "$TMP/sw2007_common.inc" > "$TMP/sw2007_model.inc"
for f in replays {osr,est}_fixtures; do [ -f "$HERE/$f.csv" ] && cp "$HERE/$f.csv" "$TMP/"; done   # read by make_noise.m
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" SECTIONS="${SECTIONS:-}" ONLY="${ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
