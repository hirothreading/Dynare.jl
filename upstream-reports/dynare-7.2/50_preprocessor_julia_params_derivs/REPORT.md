# Preprocessor with `language=julia`: the files with the derivatives with respect to the parameters make it abort on `STEADY_STATE()`, and are not valid code with temporary terms

## Summary
With `language=julia` and a command that needs the derivatives of the model with respect to the parameters (`identification`, `analytic_derivation`), the preprocessor aborts (exit status 134) if the model contains `STEADY_STATE()`. Without it, the file `DynamicParamsDerivs.jl` uses the array `T` of the temporary terms without creating it.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`run_preprocessor.sh <Dynare folder>`. No MATLAB or Julia is needed.

```
// identification with language=julia. STEADY=1 uses STEADY_STATE() in the model.
@#ifndef STEADY
@#define STEADY = 0
@#endif
var y c;
varexo e;
parameters rho a;
rho = 0.8; a = 0.5;
model;
@#if STEADY
y = rho*y(-1) + a*(c - STEADY_STATE(c)) + e;
@#else
y = rho*y(-1) + a*c + e;
@#endif
c = exp(rho*y) + exp(rho*y)*a*c(+1);
end;
initval;
y = 0; c = 2;
end;
shocks;
var e; stderr 1;
end;
varobs y;
identification(order=1);
```

```bash
#!/bin/bash
# What the preprocessor does with julia_params.mod for four sets of options.
# Usage: run_preprocessor.sh <Dynare folder>
here=$(cd "$(dirname "$0")" && pwd)
preprocessor=$1/preprocessor/dynare-preprocessor
dir=$(mktemp -d); cd "$dir"; cp "$here/julia_params.mod" .
for options in "-DSTEADY=1" "-DSTEADY=1 language=julia" "-DSTEADY=1 language=julia params_derivs_order=0" "language=julia"; do
    bash -c "\"$preprocessor\" julia_params.mod $options > run.log 2>&1; exit \$?" 2> /dev/null
    echo "== $options: exit status $?"
done
f=$(find . -name "DynamicParamsDerivs.jl")
echo "== the lines that mention T first in DynamicParamsDerivs.jl (language=julia)"
grep -n -E "^function|^T|T *= " "$f"
```

Output:

```
== -DSTEADY=1: exit status 0
== -DSTEADY=1 language=julia: exit status 134
== -DSTEADY=1 language=julia params_derivs_order=0: exit status 0
== language=julia: exit status 0
== the lines that mention T first in DynamicParamsDerivs.jl (language=julia)
4:function dynamic_params_derivs(y, x, params, steady_state, ss_param_deriv, ss_param_2nd_deriv)
6:T[1] = exp(y[3]*params[1])+params[1]*y[3]*exp(y[3]*params[1])
7:T[2] = y[3]*exp(y[3]*params[1])+y[3]*exp(y[3]*params[1])+params[1]*y[3]*y[3]*exp(y[3]*params[1])
```

## Analysis
The same file is accepted for MATLAB, and for Julia with `params_derivs_order=0`, so the abort comes from writing the derivatives with respect to the parameters in Julia. In the second case the function assigns `T[1]` in its second line; no argument is called `T` and nothing creates it. The other `.jl` files of the model get `T` as an argument.

## Suggested fix
None tested. For the second point, create the array at the top of the function (`T = zeros(...)`) as the file for MATLAB does implicitly.
