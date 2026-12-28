#!/bin/bash
# Runs make_fixtures.m with MATLAB Dynare 7.2, on copies in a temporary folder and in batch mode with output redirected
# (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB; OUT_DIR: where the fixtures go (default: this folder).
# Usage: run_matlab.sh   (about two minutes; checks that no other MATLAB runs: one session at a time)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
if ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d)
cp "$HERE"/make_fixtures.m "$HERE"/*.mod "$HERE"/cases.txt "$HERE"/cmp_data.mat "$HERE/../_common/fx.m" "$HERE/../_common/use_stock_dynare72.m" "$TMP/"
cp "$HERE/../sw2007/usmodel_data.csv" "$HERE/../occbin_nkm/nkm_data.csv" "$HERE/../occbin_nkm/NKM_common.inc" "$HERE/../occbin_nkm/full_7.2/NKM_mh_mode_saved.mat" "$TMP/"
sed '/^estimated_params;/,$d' "$HERE/../sw2007/sw2007_common.inc" > "$TMP/sw2007_model.inc"
# without the two lines of the bound's equation, the tag of the other one and the occbin_constraints block
sed -e "/bind='zlb'/,/inomlb\*exp(mp);/d" -e "s/, relax='zlb'//" -e '/^occbin_constraints;/,/^end;/d' "$HERE/../occbin_nkm/NKM_common.inc" > "$TMP/NKM_linear.inc"
cd "$TMP"
echo "running MATLAB in $TMP (log: $TMP/run.log)"
OUT_DIR="${OUT_DIR:-$HERE}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" > "$TMP/run.log" 2>&1 < /dev/null
status=$?
tail -3 "$TMP/run.log"
echo "exit status $status"
exit $status
