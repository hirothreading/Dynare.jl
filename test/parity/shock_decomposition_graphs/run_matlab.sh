#!/bin/bash
# Regenerates the fixtures of this folder with MATLAB Dynare 7.2, on copies in a temporary folder and in batch
# mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB; ONLY=<case,case> runs
# some cases (files.csv then lists only those). MATLAB R2026a may crash at exit after the outputs are complete
# (known): judge the run by the last line of the log ("make_fixtures: done").
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
if ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d "${TMPDIR:-/tmp}/shock_decomposition_graphs.XXXXXX")
cp "$HERE"/*.m "$HERE"/*.mod "$HERE/../_common/fx.m" "$HERE/../_common/use_stock_dynare72.m" \
   "$HERE/../occbin_smoother_plots/osp_run_cases.m" "$HERE/../occbin_smoother_plots/osp_record_figure.m" "$TMP/"
cp "$HERE/../sw2007/sw2007_common.inc" "$HERE/../sw2007/usmodel_data.csv" "$HERE/../sw2007/usmodel_mode.mat" "$TMP/"
cp "$HERE/../occbin_nkm/NKM_common.inc" "$HERE/../occbin_nkm/nkm_data.csv" "$HERE/../occbin_nkm/full_7.2/NKM_mh_mode_saved.mat" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" ONLY="${ONLY:-}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
