#!/bin/bash
# Runs the reproducer in new temporary folders: with Dynare as installed, and with the patch applied to copies of
# the files that precede Dynare's own on the MATLAB path. Nothing is written into the installation.
# Usage: run_fixed.sh <Dynare folder> <matlab executable>
set -eu
here=$(cd "$(dirname "$0")" && pwd)
dynare_dir=$1; matlab=$2
for command in 'dynare likelihood noclearall' 'dynare likelihood noclearall -DCASE=2' 'dynare gmm noclearall'; do
    for variant in stock fixed; do
        dir=$(mktemp -d); cd "$dir"
        cp "$here"/*.mod "$here"/*.m . 2>/dev/null || true
        if [ $variant = fixed ]; then
            mkdir patched
            mkdir -p "patched/matlab/+identification"; cp "$dynare_dir/matlab/+identification/get_perturbation_params_derivs.m" "patched/matlab/+identification/get_perturbation_params_derivs.m"
            mkdir -p "patched/matlab/estimation"; cp "$dynare_dir/matlab/estimation/dsge_likelihood.m" "patched/matlab/estimation/dsge_likelihood.m"
            (cd patched && patch -s -p1 < "$here/fix.patch")
            mkdir -p "+identification"; cp "patched/matlab/+identification/get_perturbation_params_derivs.m" "+identification/get_perturbation_params_derivs.m"
            cp "patched/matlab/estimation/dsge_likelihood.m" "dsge_likelihood.m"
        fi
        "$matlab" -batch "addpath('$dynare_dir/matlab'); $command" > run.log 2>&1 < /dev/null || true
        echo "== $variant: $command"
        grep -a -E "CHECK|^Error|Error using|Unrecognized|Index exceeds" run.log | sed -e "s|$dynare_dir|<dynare>|g" || true
    done
done
