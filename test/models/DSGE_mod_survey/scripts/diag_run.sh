#!/bin/bash
# usage: diag_run.sh <TMP> <rel .mod path>...  (sequential, one process each)
TMP=$1; shift
export OPENBLAS_NUM_THREADS=2 JULIA_NUM_THREADS=1
mkdir -p $TMP/diag
for rel in "$@"; do
  id=$(echo "$rel" | sed 's|/|__|g; s|\.mod$||')
  ( cd "$TMP/DSGE_mod/$(dirname $rel)" && perl -e 'alarm 300; exec @ARGV' $HOME/.juliaup/bin/julia --project=$TMP/Dynare.jl_head $TMP/diag.jl $id $(basename $rel) < /dev/null > $TMP/diag/$id.log 2>&1 )
done
