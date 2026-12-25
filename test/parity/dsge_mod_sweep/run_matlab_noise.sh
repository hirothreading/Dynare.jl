#!/bin/bash
# Runs make_noise.m (measured noise of the decision rules, ../measured_noise.jl) with MATLAB Dynare 7.2 for
# the models whose cases test_dsge_mod_sweep.jl lists as ill conditioned (or the ids in ONLY=id1,id2), one
# MATLAB session per model, in a temporary folder (mktemp -d), never inside DYNARE_REF. Writes
# fixtures/noise/<id>.csv. Must run on the machine that made fixtures/<id>.csv (its header): the base solve
# is checked bit for bit against it. A model that exceeds TIME_LIMIT seconds is reported and skipped.
#
# Environment (defaults: the 2013 Mac Pro, where the sweep fixtures were made):
#   DYNARE_REF  Dynare 7.2 folder        (/Applications/Dynare/7.2-x86_64; M4: /Applications/Dynare/7.2-arm64)
#   MATLAB      MATLAB executable        (/Applications/MATLAB_R2025b.app/bin/matlab; M4: /Applications/MATLAB_R2026a.app/bin/matlab)
#   TIME_LIMIT  seconds per model        (1200)
#   ONLY        comma-separated ids      (the listed models below)
#   OUT         output folder            (fixtures/noise)
#   DRYRUN=1    on another platform than the fixtures': report base mismatches instead of stopping (the output
#               is then not a fixture; put it outside the checkout with OUT)
# Usage: ./run_matlab_noise.sh
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-x86_64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2025b.app/bin/matlab}
TIME_LIMIT=${TIME_LIMIT:-1200}
OUT=${OUT:-$HERE/fixtures/noise}
DRYRUN=${DRYRUN:-}
mkdir -p "$OUT"
[ -x "$MATLAB" ] || { echo "MATLAB not found: $MATLAB"; exit 1; }
[ -d "$DYNARE_REF/matlab" ] || { echo "Dynare not found: $DYNARE_REF"; exit 1; }
IDS=${ONLY:-Caldara_et_al_2012__Caldara_et_al_2012,Kiyotaki_Moore_1997__Kiyotaki_Moore_1997,GarciaCicco_et_al_2010__GarciaCicco_et_al_2010,Andreasen_2012__Andreasen_2012_rare_disasters,Guerrieri_Iacoviello_2015__Guerrieri_Iacoviello_2015_nk}
for id in $(echo "$IDS" | tr ',' ' '); do
  [ -d "$HERE/models/$id" ] || { echo "$id: no such model"; continue; }
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
  while ps -axo command | grep "[M]ATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid || pgrep -x MATLAB > /dev/null; do sleep 5; done
  TMP=$(mktemp -d)
  cp "$HERE/models/$id/"* "$TMP/"
  cp "$HERE/make_noise.m" "$HERE/../_common/fx.m" "$TMP/"
  touch "$TMP/.start"
  start=$(date +%s)
  set -m
  ( cd "$TMP" && MODEL="$id" OUT_DIR="$OUT" FIXTURE="$HERE/fixtures/$id.csv" DRYRUN="$DRYRUN" \
      "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); make_noise" > "$TMP/run.log" 2>&1 < /dev/null ) &
  pid=$!
  set +m
  outcome=""
  while kill -0 $pid 2> /dev/null; do
    if [ $(( $(date +%s) - start )) -gt "$TIME_LIMIT" ]; then
      kill -TERM -- -$pid 2> /dev/null; sleep 5; kill -KILL -- -$pid 2> /dev/null
      outcome="time limit ($TIME_LIMIT s): skipped"
      break
    fi
    sleep 2
  done
  wait $pid 2> /dev/null
  sec=$(( $(date +%s) - start ))
  # MATLAB sometimes crashes at exit after the script has finished: success = the script's last line
  if [ -z "$outcome" ]; then
    if [ "$OUT/$id.csv" -nt "$TMP/.start" ] && grep -q "make_noise: done $id" "$TMP/run.log"; then
      outcome="ok: $(grep ',noise_status,' "$OUT/$id.csv" | cut -d, -f1,3 | tr '\n' ' ')"
    else
      outcome="no output: $(grep -m1 -i 'error' "$TMP/run.log" | cut -c1-300)"
    fi
  fi
  echo "$id: $outcome ($sec s); log $TMP/run.log"
done
echo "run_matlab_noise.sh: done"
