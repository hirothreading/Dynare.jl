#!/bin/bash
# Runs one of this folder's MATLAB scripts with MATLAB Dynare 7.2, on copies in a temporary
# folder and in batch mode with output redirected (CLAUDE.md section 6).
# Usage: ./run_matlab.sh make_fixtures
# Override paths with DYNARE_REF / MATLAB. Only one MATLAB session at a time on the Mac mini:
# the script waits while another MATLAB is running.
set -u
SCRIPT=${1:?usage: run_matlab.sh <script name without .m>}
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; do echo "another MATLAB session is running; waiting"; sleep 20; done
TMP=$(mktemp -d)
cp "$HERE"/*.m "$HERE"/*.mod "$TMP/" 2>/dev/null
cd "$TMP"
echo "temporary folder: $TMP"
OUT_DIR="$HERE" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "$TMP/run.log" 2>&1 < /dev/null
status=$?; tail -3 "$TMP/run.log"; echo "exit status $status (full log: $TMP/run.log)"; exit $status
