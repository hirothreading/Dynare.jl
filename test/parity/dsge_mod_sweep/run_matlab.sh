#!/bin/bash
# Runs make_fixtures.m with MATLAB Dynare 7.2 for every comparable model of models.csv (or the ids in
# ONLY=id1,id2), one MATLAB session per model, in a temporary folder (mktemp -d), never inside
# DYNARE_REF. Writes fixtures/<id>.csv next to this script and appends one line per model to
# fixtures/run_log.csv (id, outcome, seconds, machine). A model that fails or exceeds TIME_LIMIT
# seconds is logged and skipped; the run goes on.
#
# Environment (defaults: the M4 Mac mini):
#   DYNARE_REF  Dynare 7.2 folder        (/Applications/Dynare/7.2-arm64; Mac Pro: /Applications/Dynare/7.2-x86_64)
#   MATLAB      MATLAB executable        (/Applications/MATLAB_R2026a.app/bin/matlab; Mac Pro: /Applications/MATLAB_R2025b.app/bin/matlab)
#   TIME_LIMIT  seconds per model        (1800)
#   ONLY        comma-separated ids      (all comparable models)
#   WAIT_FOR_MATLAB=1                    wait until no other MATLAB runs before each model (default 1)
# Usage: ./run_matlab.sh                 (from any folder; a fresh git checkout is enough)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
TIME_LIMIT=${TIME_LIMIT:-1800}
WAIT_FOR_MATLAB=${WAIT_FOR_MATLAB:-1}
OUT="$HERE/fixtures"
mkdir -p "$OUT"
[ -x "$MATLAB" ] || { echo "MATLAB not found: $MATLAB"; exit 1; }
[ -d "$DYNARE_REF/matlab" ] || { echo "Dynare not found: $DYNARE_REF"; exit 1; }
if [ -n "${ONLY:-}" ]; then
  IDS=$(echo "$ONLY" | tr ',' ' ')
else
  IDS=$(awk -F, 'NR > 1 && $3 == "yes" {print $1}' "$HERE/models.csv")
fi
[ -f "$OUT/run_log.csv" ] || echo "id,outcome,seconds,machine" > "$OUT/run_log.csv"
MACHINE="$(uname -m) macOS $(sw_vers -productVersion 2>/dev/null)"
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
other_matlab() { ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid || pgrep -x MATLAB > /dev/null; }
for id in $IDS; do
  [ -d "$HERE/models/$id" ] || { echo "$id,no such model,0,$MACHINE" >> "$OUT/run_log.csv"; continue; }
  if [ "$WAIT_FOR_MATLAB" = 1 ]; then while other_matlab; do sleep 5; done; fi
  TMP=$(mktemp -d)
  cp "$HERE/models/$id/"* "$TMP/"
  cp "$HERE/make_fixtures.m" "$HERE/../_common/fx.m" "$TMP/"
  # a fixture counts only if this run wrote it (an older file of the same model stays in place
  # until MATLAB overwrites it)
  touch "$TMP/.start"
  start=$(date +%s)
  # own process group, so that the time limit can stop MATLAB and its children
  set -m
  ( cd "$TMP" && MODEL="$id" OUT_DIR="$OUT" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_fixtures" \
      > "$TMP/run.log" 2>&1 < /dev/null ) &
  pid=$!
  set +m
  outcome=""
  while kill -0 $pid 2> /dev/null; do
    if [ $(( $(date +%s) - start )) -gt "$TIME_LIMIT" ]; then
      kill -TERM -- -$pid 2> /dev/null; sleep 5; kill -KILL -- -$pid 2> /dev/null
      outcome="time limit ($TIME_LIMIT s)"
      break
    fi
    sleep 2
  done
  wait $pid 2> /dev/null
  sec=$(( $(date +%s) - start ))
  # MATLAB R2026a sometimes crashes at exit after the script has finished: success = the fixture exists
  if [ -z "$outcome" ]; then
    if [ "$OUT/$id.csv" -nt "$TMP/.start" ] && grep -q "make_fixtures: done $id" "$TMP/run.log"; then
      outcome="ok ($(grep -c ',status,ok' "$OUT/$id.csv") cases ok, $(grep -c ',status,error' "$OUT/$id.csv") failed)"
    else
      outcome="no complete fixture: $(grep -m1 -i 'error' "$TMP/run.log" | tr ',' ' ' | cut -c1-200)"
    fi
  fi
  echo "$id,$outcome,$sec,$MACHINE" >> "$OUT/run_log.csv"
  echo "$id: $outcome ($sec s); log $TMP/run.log"
done
echo "run_matlab.sh: done"
