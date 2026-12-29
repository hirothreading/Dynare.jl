#!/bin/bash
# Runs the reproducer in new temporary folders: with Dynare as installed, and with the patch applied to copies of
# the files that precede Dynare's own on the MATLAB path. Nothing is written into the installation.
# Usage: run_fixed.sh <Dynare folder> <matlab executable>
set -eu
here=$(cd "$(dirname "$0")" && pwd)
dynare_dir=$1; matlab=$2
for command in 'dynare controlled_paths noclearall -DCASE=1' 'dynare controlled_paths noclearall -DCASE=2' 'dynare controlled_paths noclearall -DCASE=3' 'dynare controlled_paths noclearall -DCASE=4' 'dynare controlled_paths noclearall -DCASE=5' 'dynare controlled_paths noclearall -DCASE=6'; do
    for variant in stock fixed; do
        dir=$(mktemp -d); cd "$dir"
        cp "$here"/*.mod "$here"/*.m . 2>/dev/null || true
        if [ $variant = fixed ]; then
            mkdir patched
            mkdir -p "patched/matlab/perfect-foresight-models"; cp "$dynare_dir/matlab/perfect-foresight-models/lin_solve.m" "patched/matlab/perfect-foresight-models/lin_solve.m"
            mkdir -p "patched/matlab/perfect-foresight-models"; cp "$dynare_dir/matlab/perfect-foresight-models/sim1_linear.m" "patched/matlab/perfect-foresight-models/sim1_linear.m"
            mkdir -p "patched/matlab/perfect-foresight-models"; cp "$dynare_dir/matlab/perfect-foresight-models/controlled_paths_substitute_stacked_jacobian.m" "patched/matlab/perfect-foresight-models/controlled_paths_substitute_stacked_jacobian.m"
            mkdir -p "patched/matlab/perfect-foresight-models"; cp "$dynare_dir/matlab/perfect-foresight-models/controlled_paths_by_period.m" "patched/matlab/perfect-foresight-models/controlled_paths_by_period.m"
            mkdir -p "patched/matlab/perfect-foresight-models"; cp "$dynare_dir/matlab/perfect-foresight-models/perfect_foresight_solver.m" "patched/matlab/perfect-foresight-models/perfect_foresight_solver.m"
            (cd patched && patch -s -p1 < "$here/fix.patch")
            cp "patched/matlab/perfect-foresight-models/lin_solve.m" "lin_solve.m"
            cp "patched/matlab/perfect-foresight-models/sim1_linear.m" "sim1_linear.m"
            cp "patched/matlab/perfect-foresight-models/controlled_paths_substitute_stacked_jacobian.m" "controlled_paths_substitute_stacked_jacobian.m"
            cp "patched/matlab/perfect-foresight-models/controlled_paths_by_period.m" "controlled_paths_by_period.m"
            cp "patched/matlab/perfect-foresight-models/perfect_foresight_solver.m" "perfect_foresight_solver.m"
        fi
        "$matlab" -batch "addpath('$dynare_dir/matlab'); $command" > run.log 2>&1 < /dev/null || true
        echo "== $variant: $command"
        grep -a -E "CHECK|^Error|Error using|Unrecognized|Index exceeds" run.log | sed -e "s|$dynare_dir|<dynare>|g" || true
    done
done
