#!/bin/bash
# Runs the reproducer in new temporary folders with the patch only (the stock version never ends): the patch is applied to copies of
# the files that precede Dynare's own on the MATLAB path. Nothing is written into the installation.
# Usage: run_fixed.sh <Dynare folder> <matlab executable>
set -eu
here=$(cd "$(dirname "$0")" && pwd)
dynare_dir=$1; matlab=$2
for command in 'dynare prior_range noclearall' 'dynare prior_range noclearall -DCASE=2'; do
    for variant in fixed; do
        dir=$(mktemp -d); cd "$dir"
        cp "$here"/*.mod "$here"/*.m . 2>/dev/null || true
        if [ $variant = fixed ]; then
            mkdir patched
            mkdir -p "patched/matlab/@dprior"; cp "$dynare_dir/matlab/@dprior/draw.m" "patched/matlab/@dprior/draw.m"
            (cd patched && patch -s -p1 < "$here/fix.patch")
            cp -R "$dynare_dir/matlab/@dprior" .
            mkdir -p "@dprior"; cp "patched/matlab/@dprior/draw.m" "@dprior/draw.m"
        fi
        "$matlab" -batch "addpath('$dynare_dir/matlab'); $command" > run.log 2>&1 < /dev/null || true
        echo "== $variant: $command"
        grep -a -E "CHECK|^Error|Error using|Unrecognized|Index exceeds" run.log | sed -e "s|$dynare_dir|<dynare>|g" || true
    done
done
