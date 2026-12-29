# Preprocessor: the JSON output drops the leads and lags of `prev.x(k)` and `learnt_in(p).x(k)` in a `shock_paths` block

## Summary
With `json=compute` (or another JSON output) the expression `prev.x(-1)` is written `prev.x`, and `learnt_in(1).x(+2)` is written `learnt_in(1).x`. The result is a valid expression with another meaning. `self.x(-1)` is right, and so are the files for MATLAB.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`run_json.sh <Dynare folder>` runs the preprocessor on this file, once for MATLAB and once with `json=compute`. No MATLAB is needed.

```
// The JSON of the preprocessor for the leads and lags of prev.x(k) and learnt_in(p).x(k) in a shock_paths block.
var y;
varexo x;
model;
y = 0.5*y(-1) + 0.2*y(+1) + x;
end;
initval;
y = 0; x = 0;
end;
steady;
shock_paths(learnt_in=1);
var x; periods 1:4; values 0.1;
end;
shock_paths(learnt_in=2);
var x; periods 3, 4, 5; values prev.x(-1) + 0.01, learnt_in(1).x(+2)*2, self.x(-1);
end;
perfect_foresight_with_expectation_errors_setup(periods=10);
perfect_foresight_with_expectation_errors_solver;
```

```bash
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
```

Output:

```
== the function for MATLAB, +json_lags/shock_paths_2.m
exo_paths(1,p,info_period) = exo_paths(1,p+-1,info_period-1)+0.01;
exo_paths(1,p,info_period) = 2*exo_paths(1,p+2,1);
exo_paths(1,p,info_period) = exo_paths(1,p+-1,info_period);
== the values in the JSON, json_lags/model/json/modfile.json
"value": "0"
"value": "0"
"value": "0.1"
"value": "prev.x+0.01"
"value": "2*learnt_in(1).x"
"value": "self.x(-1)"
```

## Analysis
The third, fourth and fifth values in the JSON after the zeros and `0.1` are the expressions of the second block. The function for MATLAB has the lag `p+-1`, the lead `p+2` and the lag `p+-1`. By reading `preprocessor/src/ExprNode.cc`: `NamespaceQualifiedVariableNode::writeJsonOutput` writes the lead or lag for the scopes `self` and `database` only.

## Suggested fix
Write the lead or lag, when it is not zero, for `prev` and `learnt_in` too. No patch (I didn't build the preprocessor).
