#!/bin/bash
# Runs occbin_fcast.mod twice in new temporary folders: with Dynare as installed, and with fix.patch applied to a
# copy of estimation/prior_posterior_statistics_core.m that precedes Dynare's own on the MATLAB path. Nothing is written into the installation.
# Usage: run_fixed.sh <Dynare folder> <matlab executable> [extra folder] [arguments of the dynare command]
# The extra folder (or "") holds files that must also precede Dynare's own.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
dynare_dir=$1; matlab=$2; extra=${3:-}; args=${4:-}
for variant in stock fixed; do
    dir=$(mktemp -d); cd "$dir"
    if [ -n "$extra" ]; then cp -R "$extra"/. .; fi
    cp "$here/occbin_fcast.mod" .
    if [ $variant = fixed ]; then
        cp "$dynare_dir/matlab/estimation/prior_posterior_statistics_core.m" .
        patch -s prior_posterior_statistics_core.m "$here/fix.patch"
    fi
    "$matlab" -batch "addpath('$dynare_dir/matlab'); dynare occbin_fcast noclearall $args" > run.log 2>&1 < /dev/null || true
    echo "== $variant $args"
    grep -E "CHECK|Switching to univariate|only successful" run.log | sed -e "s|$dynare_dir|<dynare>|g"
done
