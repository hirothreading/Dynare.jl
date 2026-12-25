#!/bin/bash
# Runs make_fixtures_commands.m with MATLAB Dynare 7.2, on copies in a temporary folder and in batch mode with
# output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB; ONLY=run1,run2 selects runs, OUT_DIR
# the output folder.
# Usage: run_matlab_commands.sh   (writes commands_fixtures_values.csv, commands_fixtures_info.csv,
#                                  commands_fixtures_noise.csv, commands_cf_draws.csv)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
S="$HERE/../sw2007"
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TMP=$(mktemp -d "${TMPDIR:-/tmp}/sw_cmd.XXXXXX")
cp "$HERE"/make_fixtures_commands.m "$HERE"/sw_cmd_*.mod "$S/sw2007_common.inc" "$S/usmodel_data.csv" \
   "$S/usmodel_mode.mat" "$HERE/../_common/fx.m" "$HERE/../_common/use_stock_dynare72.m" \
   "$HERE/../posterior_graphs2/pg2_record_figure.m" "$HERE/../conditional_forecast/cf_randn.m" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
# waits for any other working MATLAB session; the idle sessions of a MATLAB MCP server don't count
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 5; done
OUT_DIR="${OUT_DIR:-$HERE}" ONLY="${ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures_commands" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
grep -e TIMING -e ERROR -e 'done$' "$TMP/run.log"
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
