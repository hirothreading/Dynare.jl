# Installation and configuration

## Software requirements
Dynare is available for all plateforms supported by the current
stable version of Julia
(https://julialang.org/downloads/#supported_platforms). It should also
work with older versions of Julia starting with version 1.10.

## Installation of Dynare

In Julia, install the Dynare.jl package:
```
using Pkg
pkg"add Dynare"
```

## Using Dynare
In order to start using Dynare in Julia, type
```
using Dynare
```

## Choosing the Dynare preprocessor

Dynare.jl reads `.mod` files with the C++ Dynare preprocessor. By default it runs the binary of
the `DynarePreprocessor_jll` package, installed with Dynare.jl. The environment variable
`DYNARE_PREPROCESSOR` selects another binary instead, for example the one of a MATLAB Dynare 7.2
installation:

```
ENV["DYNARE_PREPROCESSOR"] = "/Applications/Dynare/7.2-arm64/preprocessor/dynare-preprocessor"
context = @dynare "mymodel"
```

The variable is read at every `dynare` call; unset it (`delete!(ENV, "DYNARE_PREPROCESSOR")`) to go
back to `DynarePreprocessor_jll`. A path that is not an executable file raises an error. The
log says which binary ran, and when preprocessing fails the error shows the preprocessor's own
message (with the line and columns in the `.mod` file) and the binary
(`Dynare.last_preprocessor_error()` returns it). `Dynare.preprocessor_path()` gives the binary in
use.

In a MATLAB Dynare installation the binary is `<dynare>/preprocessor/dynare-preprocessor`
(`dynare-preprocessor.exe` on Windows), where `<dynare>` is the folder that holds the `matlab`
folder of Dynare: on macOS, for example, `/Applications/Dynare/7.2-arm64` (Apple silicon) or
`/Applications/Dynare/7.2-x86_64` (Intel).

What changes with the preprocessor of Dynare 7.2:

- **Gained:** the options that the `DynarePreprocessor_jll` build (made from a development version
  of the preprocessor older than Dynare 7.0) rejects, among them `skew` in `shocks` and in the
  `estimated_params` blocks (Dynare.jl then raises an error: skewed shocks are not supported), `endval_steady_nocheck` of
  `perfect_foresight_setup`, `allow_nonfinite_values` and the preconditioner options of
  `perfect_foresight_solver`, the options `integration`, `tree`, `number_of_quadrature_nodes` and
  `hybrid` of `extended_path`, `frequentist_smoother` of `estimation`, `kalman_algo`, `kalman_tol`,
  `use_univariate_filters_if_singularity_is_detected` and `forecast_type` of
  `shock_decomposition`, `use_univariate_smoother_if_singularity_is_detected` of
  `calib_smoother`, `dr = aim` of `stoch_simul` (Dynare.jl then raises an error), and newer
  `occbin_setup` options. An option that Dynare.jl does not support raises an error.
- **Lost:** the syntax that only the `DynarePreprocessor_jll` build accepts:
  - the option `nonstationary` of `stoch_simul`;
  - an `initval` block after an `endval` block;
  - a `steady_state_model` block that uses a symbol it does not define (the 7.2 preprocessor
    also warns about a block that leaves variables out).

  `.mod` files that use them must keep the default preprocessor.

Both preprocessors write invalid JSON for a few inputs (for example `mh_jscale = .3`,
`mode_check_neighbourhood_size = Inf`, or an expression as a bound in `estimated_params_bounds`);
Dynare.jl repairs those cases when it reads the preprocessor's output.

## Optional extensions

### Pardiso
If you want the solution of very large perfect foresight models and
reduce the memory consumption, use the Pardiso package
(https://github.com/JuliaSparse/Pardiso.jl) and type

```
pkg"add Pardiso"
using Pardiso
```

Dynare.jl uses MKL Pardiso, which needs MKL. MKL is not available on Apple silicon, and
recent MKL_jll versions only support x86_64 Linux and Windows. Where MKL is missing, loading
Pardiso still works, but asking for the Pardiso linear solver raises an error.

### PATHSolver
If you want to solve perfect foresight models with occasionally
binding constraints use the PATHSolver package
(https://github.com/chkwon/PATHSolver.jl) and type
```
pkg"add PATHSolver"
using PATHSolver
```

