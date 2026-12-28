#!/bin/bash
# Runs the reproducer in new temporary folders: with Dynare as installed, and with the patch applied to copies of
# the files that precede Dynare's own on the MATLAB path. Nothing is written into the installation.
# Usage: run_fixed.sh <Dynare folder> <matlab executable>
set -eu
here=$(cd "$(dirname "$0")" && pwd)
dynare_dir=$1; matlab=$2
for command in "dynare ramsey_order noclearall" "dynare ramsey_order noclearall -DZFIRST=0"; do
    for variant in stock fixed; do
        dir=$(mktemp -d); cd "$dir"
        cp "$here"/*.mod "$here"/*.m . 2>/dev/null || true
        if [ $variant = fixed ]; then
            cp "$dynare_dir/matlab/optimal_policy/dyn_ramsey_static.m" "dyn_ramsey_static.m"
            patch -s "dyn_ramsey_static.m" "$here/fix.patch"
        fi
        "$matlab" -batch "addpath('$dynare_dir/matlab'); $command" > run.log 2>&1 < /dev/null || true
        echo "== $variant: $command"
        grep -E "CHECK|^Error|Error using|Ramsey:|Unrecognized|Index exceeds|Blanchard" run.log | sed -e "s|$dynare_dir|<dynare>|g" || true
    done
done
