#!/bin/bash
# Runs a MATLAB script of this folder (make_fixtures, make_behaviour, make_replay_noise, make_noise or make_behaviour_noise) with MATLAB Dynare 7.2, on copies in a temporary folder and in batch
# mode with output redirected (CLAUDE.md §6). Override paths with DYNARE_REF / MATLAB / OUT_DIR.
# Usage: run_matlab.sh [make_fixtures]   (ONLY=case1,case2 for some cases of make_fixtures; checks that no other MATLAB runs on an M-series Mac: one session at a time)
# Several MATLAB processes one after the other, one for each kind of Dynare's files (corrected_moments.m). MATLAB can crash at exit, after the last line of a script: each process is judged by that line.
set -u
SCRIPT=${1:-make_fixtures}
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
MATLAB=${MATLAB:-/Applications/MATLAB_R2026a.app/bin/matlab}
OUT=${OUT_DIR:-$HERE}
# a working MATLAB session; the idle sessions of a MATLAB MCP server (initializeMCP, mpasessionid) do not count
if ps -axo command | grep "^/[^ ]*/MATLAB_maca64" | grep -qv -e initializeMCP -e mpasessionid; then echo "another MATLAB is running; wait" >&2; exit 2; fi
TMP=$(mktemp -d)
# the data and the common parts of the models are those of ../gmm_smm
G="$HERE/../gmm_smm"
cp "$HERE"/*.m "$HERE"/*.mod "$G"/*.inc "$G"/ansch_data.mat "$G"/rbc_data.mat "$G"/sw_data.csv "$G"/nkm_data.csv "$G"/nudge_start.m "$HERE/../particle_filters/sw_growth.inc" "$TMP/"
# the results of the earlier scripts, which the noise scripts read
ls "$HERE"/*.csv > /dev/null 2>&1 && cp "$HERE"/*.csv "$TMP/"
[ -f "$HERE/matlab_behaviour.txt" ] && cp "$HERE/matlab_behaviour.txt" "$TMP/"
cp "$HERE/../_common/fx.m" "$HERE/../_common/use_stock_dynare72.m" "$HERE/../_common/use_replaced_dynare72.m" "$TMP/"
cd "$TMP"
echo "running MATLAB in $TMP (logs: $TMP/run*.log)"
N=0
# one MATLAB process: OUT_DIR, then VARIABLE=value ...
run() {
    N=$((N + 1))
    env OUT_DIR="$1" "${@:2}" "$MATLAB" -batch "addpath('$DYNARE_REF/matlab'); $SCRIPT" > "run$N.log" 2>&1 < /dev/null
    if grep -aq "^$SCRIPT: done" "run$N.log"; then echo "process $N (${*:2}): done"; else tail -30 "run$N.log"; echo "process $N (${*:2}): FAILED"; exit 1; fi
}
# the cases of make_fixtures with the same files; of each group those in ONLY
CASE_GROUPS="ansch_stages2,ansch_prior2,sw_growth2,rbc_order2 nkm_order2 ansch_stages3,nkm_order3,rbc_order3"
chosen() {
    local out=""
    for c in ${1//,/ }; do case ",${ONLY:-$1}," in *",$c,"*) out="$out,$c";; esac; done
    echo "${out#,}"
}
case $SCRIPT in
make_fixtures)
    for g in $CASE_GROUPS; do
        c=$(chosen "$g")
        [ -z "$c" ] && continue
        run "$OUT" ONLY="$c" STAGE=reference
        run "$OUT" ONLY="$c" STAGE=others
    done;;
make_behaviour)
    for k in stock verbosity corrected; do run "$OUT" ONLY= FILES=$k; done;;
make_noise | make_behaviour_noise)
    for q in 0 1 2 3 4; do
        mkdir "nudge$q"
        if [ "$SCRIPT" = make_noise ]; then
            for g in $CASE_GROUPS; do run "$TMP/nudge$q" NUDGE=$q ONLY="${g/sw_growth2,/}" STAGE=reference; done
        else
            run "$TMP/nudge$q" NUDGE=$q ONLY=csminwel,csminwel_analytic,csminwel_jacobian,csminwel_standard_errors FILES=stock
        fi
    done
    run "$OUT" NUDGE=;;
*)
    run "$OUT" ONLY=;;
esac
echo "$SCRIPT: all processes done"
