#!/bin/bash
# Runs the reproducer in new temporary folders: with Dynare as installed, and with the patch applied to copies of
# the files that precede Dynare's own on the MATLAB path. Nothing is written into the installation.
# Usage: run_fixed.sh <Dynare folder> <matlab executable>
set -eu
here=$(cd "$(dirname "$0")" && pwd)
dynare_dir=$1; matlab=$2
for command in 'dynare spectrum3 noclearall'; do
    for variant in stock fixed; do
        dir=$(mktemp -d); cd "$dir"
        cp "$here"/*.mod "$here"/*.m . 2>/dev/null || true
        if [ $variant = fixed ]; then
            mkdir patched
            mkdir -p "patched/matlab/+pruned_SS"; cp "$dynare_dir/matlab/+pruned_SS/pruned_state_space_system.m" "patched/matlab/+pruned_SS/pruned_state_space_system.m"
            mkdir -p "patched/matlab/+identification"; cp "$dynare_dir/matlab/+identification/numerical_objective.m" "patched/matlab/+identification/numerical_objective.m"
            mkdir -p "patched/matlab/+identification"; cp "$dynare_dir/matlab/+identification/get_jacobians.m" "patched/matlab/+identification/get_jacobians.m"
            (cd patched && patch -s -p1 < "$here/fix.patch")
            mkdir -p "+pruned_SS"; cp "patched/matlab/+pruned_SS/pruned_state_space_system.m" "+pruned_SS/pruned_state_space_system.m"
            mkdir -p "+identification"; cp "patched/matlab/+identification/numerical_objective.m" "+identification/numerical_objective.m"
            mkdir -p "+identification"; cp "patched/matlab/+identification/get_jacobians.m" "+identification/get_jacobians.m"
        fi
        "$matlab" -batch "addpath('$dynare_dir/matlab'); $command" > run.log 2>&1 < /dev/null || true
        echo "== $variant: $command"
        grep -a -E "CHECK|^Error|Error using|Unrecognized|Index exceeds" run.log | sed -e "s|$dynare_dir|<dynare>|g" || true
    done
done
