#!/bin/bash
# Runs the survey: one Julia process per model, at most $JOBS at a time. Usage: orchestrate.sh <TMP> <list file> <jobs>
TMP=$1; LIST=$2; JOBS=${3:-6}
export TMP
export OPENBLAS_NUM_THREADS=2 JULIA_NUM_THREADS=1
mkdir -p "$TMP/logs" "$TMP/results" "$TMP/status"
run_one() {
  rel=$1                                   # e.g. Gali_2015/Gali_2015_chapter_2.mod
  id=$(echo "$rel" | sed 's|/|__|g; s|\.mod$||')
  dir=$TMP/DSGE_mod/$(dirname "$rel"); file=$(basename "$rel")
  s=$(date +%s)
  ( cd "$dir" && perl -e 'alarm 600; exec @ARGV' $HOME/.juliaup/bin/julia --project=$HOME/projects/Dynare.jl \
      "$TMP/driver.jl" "$id" "$file" "$TMP/results" < /dev/null > "$TMP/logs/$id.log" 2>&1 )
  rc=$?
  echo "$id rc=$rc wall=$(( $(date +%s) - s ))" > "$TMP/status/$id.txt"
}
export -f run_one
cat "$LIST" | xargs -P "$JOBS" -I{} bash -c 'run_one {}'
echo ALLDONE > "$TMP/ALLDONE"
