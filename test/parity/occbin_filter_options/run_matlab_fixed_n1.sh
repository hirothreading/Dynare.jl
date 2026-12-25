#!/bin/bash
# Runs make_fixtures_fixed_n1.m of this folder with MATLAB Dynare 7.2, stock and with one line corrected, on copies in a
# temporary folder, in batch mode with output redirected (CLAUDE.md section 6). Override paths with DYNARE_REF / MATLAB;
# OUT_DIR changes where the fixtures go. Usage: run_matlab_fixed_n1.sh   (waits for any other working MATLAB session; the
# idle sessions of a MATLAB MCP server don't count)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
N="$HERE/../occbin_nkm"
TMP=$(mktemp -d "${TMPDIR:-/tmp}/occbin_fixed_n1.XXXXXX")
cp "$HERE"/make_fixtures_fixed_n1.m "$HERE"/nkm_rw.inc "$HERE"/cases_smoother.txt "$HERE"/cases_fixed_n1.txt "$HERE"/occopt_rw_*.csv \
   "$N"/full_7.2/NKM_mh_mode_saved.mat "$HERE"/../_common/use_stock_dynare72.m "$HERE"/../_common/use_fixed_diffuse_smoother72.m \
   "$HERE"/../_common/fx.m "$TMP/"
cd "$TMP"
echo "MATLAB will run in $TMP (log: $TMP/run.log)"
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do sleep 5; done
OUT_DIR="${OUT_DIR:-$HERE}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures_fixed_n1" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
grep -E "^(CASE|RESULT|Dynare files|make_fixtures)" "$TMP/run.log"
tail -5 "$TMP/run.log"
echo "exit status $status"
exit $status
