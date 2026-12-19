#!/bin/bash
# Reproduce the step-0 preprocessor comparison: DynarePreprocessor_jll (pinned ~7.0.0)
# vs the Dynare 7.2 binary, on copies of test models in a temporary folder.
# Usage: baseline/json_diff.sh [DYNARE_REF]   (run from the repository root)
set -u
REPO=$(pwd)
REF_BIN=${1:-/Applications/Dynare/7.2-arm64}/preprocessor/dynare-preprocessor
OUT=$(mktemp -d)
echo "Output in $OUT"
MODELS="$REPO/test/models/fs2000/fs2000.mod $REPO/test/models/example1/example1.mod"
[ -f "${1:-/Applications/Dynare/7.2-arm64}/examples/occbin/rbc_occbin.mod" ] && \
  MODELS="$MODELS ${1:-/Applications/Dynare/7.2-arm64}/examples/occbin/rbc_occbin.mod"
mkdir -p "$OUT/jll" "$OUT/ref"
for m in $MODELS; do cp "$m" "$OUT/jll/"; cp "$m" "$OUT/ref/"; done
# 7.2 binary
for m in $MODELS; do f=$(basename "$m"); (cd "$OUT/ref" && "$REF_BIN" "$f" language=julia json=compute > "${f%.mod}.pp.log" 2>&1; echo "7.2 $f exit=$?"); done
# jll binary: must be run through the JLL wrapper (it needs the jll's libstdc++ on the library path)
julia --project="$REPO" --startup-file=no -e '
using DynarePreprocessor_jll
cd(ARGS[1]) do
  for f in ARGS[2:end]
    p = run(pipeline(ignorestatus(`$(dynare_preprocessor()) $f language=julia json=compute`), stdout=f[1:end-4]*".pp.log", stderr=f[1:end-4]*".pp.log"))
    println("jll $f exit=", p.exitcode)
  end
end' "$OUT/jll" $(for m in $MODELS; do basename "$m"; done)
for m in $MODELS; do
  f=$(basename "$m" .mod)
  echo; echo "######## $f: files"
  diff -rq "$OUT/jll/$f" "$OUT/ref/$f"
  for j in modfile modfile-original; do
    echo "== $f $j.json: key structure"; python3 -I "$REPO/baseline/schema.py" "$OUT/jll/$f/model/json/$j.json" "$OUT/ref/$f/model/json/$j.json"
  done
  for j in dynamic static; do
    echo "== $f $j.json: key structure"; python3 -I "$REPO/baseline/schema.py" "$OUT/jll/$f/model/json/$j.json" "$OUT/ref/$f/model/json/$j.json"
    echo "== $f $j.json: contents by name/value"; python3 -I "$REPO/baseline/derivs.py" "$OUT/jll/$f/model/json/$j.json" "$OUT/ref/$f/model/json/$j.json" "${j}_model"
  done
done
