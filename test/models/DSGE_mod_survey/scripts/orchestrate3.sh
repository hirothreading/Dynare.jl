#!/bin/bash
# Pass 2 (continue after failing statements): one Julia process per model, at most $JOBS at a time.
# Usage: PROJ=<Dynare.jl project dir> orchestrate3.sh <TMP> <list file> <jobs>
TMP=$1; LIST=$2; JOBS=${3:-6}
export TMP PROJ
export OPENBLAS_NUM_THREADS=2 JULIA_NUM_THREADS=1
mkdir -p "$TMP/logs3" "$TMP/status3"
run_one() {
  rel=$1                                   # e.g. Gali_2015/Gali_2015_chapter_2.mod
  id=$(echo "$rel" | sed 's|/|__|g; s|\.mod$||')
  dir=$TMP/DSGE_mod/$(dirname "$rel"); file=$(basename "$rel")
  s=$(date +%s)
  ( cd "$dir" && perl -e 'alarm 600; exec @ARGV' $HOME/.juliaup/bin/julia --project="${PROJ:-$HOME/projects/Dynare.jl}" \
      "$TMP/driver2.jl" "$id" "$file" "$TMP/results3" < /dev/null > "$TMP/logs3/$id.log" 2>&1 )
  rc=$?
  echo "$id rc=$rc wall=$(( $(date +%s) - s ))" > "$TMP/status3/$id.txt"
}
export -f run_one
cat "$LIST" | xargs -P "$JOBS" -I{} bash -c 'run_one {}'
echo ALLDONE > "$TMP/ALLDONE3"
