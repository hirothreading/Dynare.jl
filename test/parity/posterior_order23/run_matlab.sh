#!/bin/bash
# Runs a MATLAB script of this folder (make_fixtures, make_noise or make_behaviour) with MATLAB Dynare 7.2, on copies in a temporary folder and in batch mode with output redirected
# (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB / OUT_DIR. The fixtures here are from the Mac Pro (x86_64, MATLAB R2025b).
# Usage: run_matlab.sh [make_fixtures]   (a few minutes; ONLY=case1,case2 for some cases)
set -u
SCRIPT=${1:-make_fixtures}
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-x86_64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2025b.app/bin/matlab}
# on the Mac mini one working MATLAB session at a time; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
if ps -axo command | grep "^/[^ ]*/MATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d "${TMPDIR:-/tmp}/posterior_order23.XXXXXX")
cp "$HERE"/*.m "$HERE"/unit_root.inc "$HERE"/*_cases.txt "$HERE"/cases.txt "$HERE"/../particle_filters/{nkm,nkm_states,sw,sw_growth,dsge,small}.inc "$HERE"/../particle_filters/{dsge,small}_data.csv \
   "$HERE/../_common/fx.m" "$HERE/../_common/use_stock_dynare72.m" "$HERE"/../sw2007/{sw2007_common.inc,usmodel_data.csv} "$HERE/../occbin_nkm/nkm_data.csv" "$TMP/"
# make_noise.m reads the fixtures of make_fixtures.m
for f in "$HERE"/*.f64; do [ -f "$f" ] && cp "$f" "${f%.f64}.csv" "$TMP/"; done
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" ONLY="${ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
