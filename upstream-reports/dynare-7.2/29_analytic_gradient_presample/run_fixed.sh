#!/bin/bash
# Runs the reproducer in new temporary folders: with Dynare as installed, and with the patch applied to copies of
# the files that precede Dynare's own on the MATLAB path. Nothing is written into the installation.
# Usage: run_fixed.sh <Dynare folder> <matlab executable>
set -eu
here=$(cd "$(dirname "$0")" && pwd)
dynare_dir=$1; matlab=$2
for command in 'dynare presample noclearall'; do
    for variant in stock fixed; do
        dir=$(mktemp -d); cd "$dir"
        cp "$here"/*.mod "$here"/*.m . 2>/dev/null || true
        if [ $variant = fixed ]; then
            mkdir patched
            mkdir -p "patched/matlab/kalman/likelihood"; cp "$dynare_dir/matlab/kalman/likelihood/kalman_filter.m" "patched/matlab/kalman/likelihood/kalman_filter.m"
            mkdir -p "patched/matlab/kalman/likelihood"; cp "$dynare_dir/matlab/kalman/likelihood/univariate_kalman_filter.m" "patched/matlab/kalman/likelihood/univariate_kalman_filter.m"
            (cd patched && patch -s -p1 < "$here/fix.patch")
            cp "patched/matlab/kalman/likelihood/kalman_filter.m" "kalman_filter.m"
            cp "patched/matlab/kalman/likelihood/univariate_kalman_filter.m" "univariate_kalman_filter.m"
        fi
        "$matlab" -batch "addpath('$dynare_dir/matlab'); $command" > run.log 2>&1 < /dev/null || true
        echo "== $variant: $command"
        grep -a -E "CHECK|^Error|Error using|Unrecognized|Index exceeds" run.log | sed -e "s|$dynare_dir|<dynare>|g" || true
    done
done
