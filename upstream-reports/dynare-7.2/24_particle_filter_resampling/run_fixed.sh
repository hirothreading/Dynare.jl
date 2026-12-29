#!/bin/bash
# Runs the reproducer in new temporary folders: with Dynare as installed, and with the patch applied to copies of
# the files that precede Dynare's own on the MATLAB path. Nothing is written into the installation.
# Usage: run_fixed.sh <Dynare folder> <matlab executable>
set -eu
here=$(cd "$(dirname "$0")" && pwd)
dynare_dir=$1; matlab=$2
for command in 'dynare resampling noclearall'; do
    for variant in stock fixed; do
        dir=$(mktemp -d); cd "$dir"
        cp "$here"/*.mod "$here"/*.m . 2>/dev/null || true
        if [ $variant = fixed ]; then
            mkdir patched
            mkdir -p "patched/matlab/nonlinear-filters"; cp "$dynare_dir/matlab/nonlinear-filters/traditional_resampling.m" "patched/matlab/nonlinear-filters/traditional_resampling.m"
            mkdir -p "patched/matlab/nonlinear-filters"; cp "$dynare_dir/matlab/nonlinear-filters/sequential_importance_particle_filter.m" "patched/matlab/nonlinear-filters/sequential_importance_particle_filter.m"
            mkdir -p "patched/matlab/nonlinear-filters"; cp "$dynare_dir/matlab/nonlinear-filters/gaussian_filter.m" "patched/matlab/nonlinear-filters/gaussian_filter.m"
            (cd patched && patch -s -p1 < "$here/fix.patch")
            cp "patched/matlab/nonlinear-filters/traditional_resampling.m" "traditional_resampling.m"
            cp "patched/matlab/nonlinear-filters/sequential_importance_particle_filter.m" "sequential_importance_particle_filter.m"
            cp "patched/matlab/nonlinear-filters/gaussian_filter.m" "gaussian_filter.m"
        fi
        "$matlab" -batch "addpath('$dynare_dir/matlab'); $command" > run.log 2>&1 < /dev/null || true
        echo "== $variant: $command"
        grep -a -E "CHECK|^Error|Error using|Unrecognized|Index exceeds" run.log | sed -e "s|$dynare_dir|<dynare>|g" || true
    done
done
