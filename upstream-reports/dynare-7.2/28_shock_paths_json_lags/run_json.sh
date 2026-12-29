#!/bin/bash
# What the preprocessor writes for the expressions of the second shock_paths block: in the function for MATLAB and in the JSON.
# Usage: run_json.sh <Dynare folder>
set -eu
here=$(cd "$(dirname "$0")" && pwd)
preprocessor=$1/preprocessor/dynare-preprocessor
dir=$(mktemp -d); cd "$dir"
cp "$here/json_lags.mod" .
"$preprocessor" json_lags.mod > run.log
echo "== the function for MATLAB, +json_lags/shock_paths_2.m"
grep "^exo_paths" +json_lags/shock_paths_2.m
"$preprocessor" json_lags.mod json=compute > run.log
echo "== the values in the JSON, json_lags/model/json/modfile.json"
grep -o '"value": "[^"]*"' json_lags/model/json/modfile.json
