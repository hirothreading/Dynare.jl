#!/bin/bash
# Runs make_fixtures.m (or make_noise.m) with MATLAB Dynare 7.2, on copies in a temporary folder and in batch mode with output redirected
# (CLAUDE.md section 6). Override paths with DYNARE_REF / MATLAB / OUT_DIR.
# Usage: run_matlab.sh [make_fixtures|make_noise]   (SECTIONS=replays,osr,estimation,mom for some sections; ONLY=case1,case2 for some cases, with another OUT_DIR)
set -u
SCRIPT=${1:-make_fixtures}
HERE=$(cd "$(dirname "$0")" && pwd)
P="$HERE/.."
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session on the Mac mini; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
if ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d)
# the .mod files of ../analytic_derivation include ../sw2007 and ../params_derivs
W="$TMP/work"
mkdir "$W" "$TMP/sw2007" "$TMP/params_derivs"
cp "$P/sw2007/sw2007_common.inc" "$TMP/sw2007/"
cp "$P/params_derivs/nkm.mod" "$TMP/params_derivs/"
cp "$P"/osr/{osr_example,taylor_rule}.mod "$P"/analytic_derivation/{osr_level,sw2007,nkm}.mod "$P/simplex/sw_four.mod" "$P/solvopt/sw_one.mod" \
   "$P/solvopt/solvopt_objective.m" "$P/osr/nudge_parameters.m" "$P/cmaes_commands/nudge_estimation.m" "$P/gmm_smm/nudge_start.m" \
   "$P"/sw2007/{sw2007_common.inc,usmodel_data.csv} "$P/occbin_nkm/nkm_data.csv" "$P/_common/fx.m" "$P/_common/use_stock_dynare72.m" "$W/"
# GMM: the models of ../mom_analytic with the data and common parts of ../gmm_smm (whose nkm_data.csv is another one)
sed 's/nkm_data\.csv/nkm_gmm_data.csv/' "$P/mom_analytic/nkm_gmm.mod" > "$W/nkm_gmm.mod"
cp "$P/gmm_smm/nkm_data.csv" "$W/nkm_gmm_data.csv"
cp "$P"/mom_analytic/{ansch_prior,ansch_stages,sw_gmm}.mod "$P"/gmm_smm/*.inc "$P/gmm_smm/ansch_data.mat" "$P/gmm_smm/sw_data.csv" "$W/"
cp "$P/mom_analytic/behaviour_data.csv" "$W/small_data.csv"
cp "$HERE"/*.m "$HERE"/*.mod "$HERE"/*.txt "$W/"
sed '/^estimated_params;/,$d' "$W/sw2007_common.inc" > "$W/sw2007_model.inc"
for f in replay_fixtures osr_fixtures est_fixtures mom_fixtures est_traces; do [ -f "$HERE/$f.csv" ] && cp "$HERE/$f.csv" "$W/"; done   # read by make_noise.m
cd "$W"
echo "running MATLAB in $W (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" SECTIONS="${SECTIONS:-}" ONLY="${ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
grep -E "^#####|iterations,|make_|Error|error" "$TMP/run.log" | tail -${LINES_SHOWN:-15}
echo "exit status $status"
exit $status
