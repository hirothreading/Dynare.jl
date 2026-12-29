#!/bin/bash
# What the preprocessor does with julia_params.mod for four sets of options.
# Usage: run_preprocessor.sh <Dynare folder>
here=$(cd "$(dirname "$0")" && pwd)
preprocessor=$1/preprocessor/dynare-preprocessor
dir=$(mktemp -d); cd "$dir"; cp "$here/julia_params.mod" .
for options in "-DSTEADY=1" "-DSTEADY=1 language=julia" "-DSTEADY=1 language=julia params_derivs_order=0" "language=julia"; do
    bash -c "\"$preprocessor\" julia_params.mod $options > run.log 2>&1; exit \$?" 2> /dev/null
    echo "== $options: exit status $?"
done
f=$(find . -name "DynamicParamsDerivs.jl")
echo "== the lines that mention T first in DynamicParamsDerivs.jl (language=julia)"
grep -n -E "^function|^T|T *= " "$f"
