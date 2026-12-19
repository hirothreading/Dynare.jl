# Step 0 baseline (2026-12-19)

Baseline required by CLAUDE.md §2 step 0, recorded before any change to the code.
Nothing in `src/`, `ext/` or `test/` was modified. The scripts used are in `baseline/`.

**Key labels.** *Observed* means it was run in this session and the output is quoted.
*By inspection* means it was read from the code and not run. *Inference* means a conclusion
drawn from the evidence given.

## Summary

| Item | Result |
|---|---|
| Package environment (`Project.toml`) | Resolves and precompiles (observed). |
| `Pkg.test()` | **Errors before any test runs.** The `Dynare → PardisoSolver` extension fails to precompile: `MKL is not available` (observed). |
| Test code, run outside `Pkg.test()` (diagnostic) | 82 `@test` pass, 0 fail. 5 of 19 units error. Two causes are specific to Apple silicon (aarch64). Details below. |
| Pardiso | `using Pardiso` works. MKL and Panua are both unavailable. Dynare's `PardisoSolver` extension **does not load** (observed). |
| PATHSolver | Loads and solves a toy MCP. Dynare's `PathSolver` extension loads (observed). |
| Preprocessor JSON, jll vs 7.2 | Same statements and same derivative expressions. **Schema differs:** 7.2 drops `NNZDerivatives`, so Dynare.jl fails with `KeyError` on 7.2 output. The pinned jll rejects 7.0 syntax (`skew`) (observed). |
| `occbin_constraints` in JSON | Present and identical in jll and 7.2 output for `rbc_occbin.mod` (observed). |

## Machine and versions

- Apple M4 Mac mini (10 cores, 16 GB), macOS 27.3.
- Julia 1.12.5, the juliaup `release` channel. `/opt/homebrew/bin/julia` is the launcher from
  Homebrew's `juliaup` formula (1.20.7). juliaup also has **Julia 1.10.11** (`julia +1.10`)
  and 1.12.7 installed. *Correction:* the first version of this file said no Julia 1.10 was
  installed, which was wrong (CLAUDE.md §6 also says "no juliaup, no Julia 1.10"). The
  baseline test runs used 1.12.5 only; the 1.10 compat floor was not run for Dynare.jl.
- Julia threads: 1 (default). BLAS threads: default. These were not timing runs.
- Load average during the runs: 2.6 to 4.1. Other user processes were running, including a
  MATLAB MCP server process; no MATLAB computation was started for this baseline.
- Dynare.jl 0.10.4 at commit `ff999db`. `DynarePreprocessor_jll` v7.0.0+0, built from
  preprocessor git revision `e4ba46115a6d896b1cdec043bd5612628f7c43a5` (from the jll README).
- Reference: `/Applications/Dynare/7.2-arm64/preprocessor/dynare-preprocessor` (Dynare 7.2).
- Key resolved versions (main env): KOrderPerturbations 0.1.2, KalmanFilterTools 0.1.6,
  LinearRationalExpectations 0.5.7, PolynomialMatrixEquations 0.2.2, FastLapackInterface 2.1.1,
  NonlinearSolve 4.21.0, LinearSolve 3.87.0, JSON 1.13.4, PrettyTables 2.4.0.
  Test env adds Pardiso 1.1.2, PATHSolver 1.7.9 and MKL_jll 2025.2.0+0.
  The scratch test environment used for the diagnostic run resolved to the same 369 package
  versions as the `Pkg.test()` sandbox (manifests compared, observed).

## 1. Environment and `Pkg.test()`

`julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'` succeeded (2 min 45 s, no
Manifest committed, so it resolved fresh).

`julia --project=. -e 'using Pkg; Pkg.test()'` resolved the test environment, precompiled 381
dependencies, then **stopped with exit code 1 before running any test** (212 s wall):

```
              ✗ Dynare → PardisoSolver
   8174.7 ms  ✓ Dynare → PathSolver
  381 dependencies successfully precompiled in 204 seconds. 103 already precompiled.

ERROR: The following 1 direct dependency failed to precompile:

Dynare → PardisoSolver ...
Failed to precompile PardisoSolver [82c284a2-dcfc-5694-9874-4a03fb371ca4] to "~/.julia/compiled/v1.12/PardisoSolver/...".
ERROR: LoadError: MKL is not available
Stacktrace:
  [1] error(s::String)
  [2] Pardiso.MKLPardisoSolver()
    @ Pardiso ~/.julia/packages/Pardiso/GVB44/src/mkl_pardiso.jl:17
  [3] top-level scope
    @ ~/GitHub/Dynare.jl/ext/PardisoSolver.jl:6
```

Cause (by inspection): `ext/PardisoSolver.jl:6` builds `ps = MKLPardisoSolver()` at module top
level. On Apple silicon there is no MKL, so loading the extension throws. `runtests.jl` starts
with `using Pardiso`, so the extension is always triggered.

## 2. Test code run outside `Pkg.test()` (diagnostic)

To see what the tests do once past the Pardiso problem, I ran the unmodified test code in a copy of
the test environment (`Pkg.develop(path=".")` plus `test/Project.toml`), with the same flags as
`Pkg.test()` (`--check-bounds=yes --depwarn=yes --warn-overwrite=yes`), from `test/`.
**This is not `Pkg.test()`.** Outside `Pkg.test()`, the failed extension is only logged
(`Error during loading of extension PardisoSolver of Dynare`) and the script goes on.

**Direct `julia runtests.jl` (37 s):** `test_steadystate.jl`, `test_scenario.jl` (48/48 pass) and
`test_deterministic_trends.jl` (12/12 + 12/12 pass) ran. Then `test_sparsegrids.jl` line 4 threw,
which ends the script: `runtests.jl` has no enclosing `@testset`, so the first error stops
everything after it.

**Per-unit run (49 s):** run from `test/` as
`julia --project=<test env> --check-bounds=yes --depwarn=yes --warn-overwrite=yes ../baseline/diag_runtests.jl`,
where `<test env>` is a folder holding a copy of `test/Project.toml` plus `Pkg.develop(path="<repo>")`.
`baseline/diag_runtests.jl` reads the unmodified test files, splits them
by line range and runs each unit in its own `@testset`, in the same order and in one process.
"Ran" means no exception was raised. Many units have no `@test` and only check that the model runs.

| Unit | Pass | Fail | Error | Notes |
|---|---|---|---|---|
| `test_steadystate.jl` | 2 | 0 | 0 | |
| `test_scenario.jl` | 48 | 0 | 0 | |
| `test_deterministic_trends.jl` | 24 | 0 | 0 | |
| `test_sparsegrids.jl` L4 `irbc` N=2 NewtonRaphson (`stoponerror`) | 0 | 0 | **1** | Error A |
| `test_sparsegrids.jl` L5 `irbc` TrustRegion | 0 | 0 | 0 | Prints the same "Unrecognized statement native" error, which is swallowed: no `stoponerror`, so it can't fail. Underlying error not recovered |
| `test_sparsegrids.jl` L6 `irbc_irr` NLsolver | 0 | 0 | 0 | Same wrapper message, swallowed. Uses `mcp = true` (a different path); underlying error not recovered |
| `test_sparsegrids.jl` L7 `irbc_irr` PATHSolver | 0 | 0 | 0 | Same as L6 |
| `runtests.jl` L14-31 `example1` + `irf` | 0 | 0 | **1** | Error B. The 3 `irf` tests never run |
| `runtests.jl` L32 `example2` | 0 | 0 | **1** | Error B |
| `runtests.jl` L35 `example3ss` | 0 | 0 | 0 | ran |
| `runtests.jl` L36 `example3ss_analytical` | 0 | 0 | 0 | ran |
| `runtests.jl` L37 `example3ss_partial` | 0 | 0 | 0 | ran |
| `runtests.jl` L38 `example3report` | 0 | 0 | **1** | Error B |
| `runtests.jl` L39 `cgg_ramsey` | 0 | 0 | **1** | Error C |
| `runtests.jl` L42-55 `example1pf` + `simulation` | 6 | 0 | 0 | |
| `runtests.jl` L57-58 `example1pf_endval` | 1 | 0 | 0 | |
| `runtests.jl` L59 `neoclassical1` | 0 | 0 | 0 | ran |
| `runtests.jl` L60 `neoclassical5` | 0 | 0 | 0 | ran |
| `runtests.jl` L61-63 `irbc2a` (PATH) | 1 | 0 | 0 | |
| **Total** | **82** | **0** | **5** | |

Not part of `runtests.jl`, so not run: `test_block_decomposition.jl`, `test_homotopy.jl`,
`test_model_analysis.jl`, `test_smc.jl`, `unit_tests_sparsegrids.jl`; also the already
commented-out `test_initialization.jl`, `test_nonlinear_initialization.jl`, `example3`, `trend1`.

### Error A: sparse-grid models (`models/global/irbc`, `irbc_irr`)

What the test reports:
```
LoadError: Unrecognized statement native (grid, ws) = sparsegridapproximation(scaleCorrExclude=["lambda"], method=NewtonRaphson(), tol_ti=0.0005);
  [2] parse_statements!(context::Context, statements::Vector{Any})
    @ Dynare ~/GitHub/Dynare.jl/src/DynareParser.jl:289
```
This message is misleading. `src/DynareParser.jl:285-290` catches *any* exception raised while
evaluating a `native` line and re-raises it as "Unrecognized statement" (by inspection).
Calling the same line directly with the parser's context gives the real error (observed):
```
No matching function wrapper was found!
  [1] _call(...) @ FunctionWrappersWrappers ~/.julia/packages/FunctionWrappersWrappers/7CPBX/src/FunctionWrappersWrappers.jl:435
  ...
  [7] (::NonlinearSolveBase.AutoSpecializeCallable{...}) @ NonlinearSolveBase .../autospecialize.jl:45
  ...
 [10] __init(...) @ NonlinearSolveFirstOrder .../solve.jl:188
```
The nonlinear solver's function wrapper gets a `SubArray` argument it was not specialised for.
This looks like an incompatibility with the resolved NonlinearSolve 4.21 / NonlinearSolveBase
stack rather than an Apple silicon issue (inference, not yet confirmed on another machine).

### Error B: Schur decomposition with `select` on aarch64 (`example1`, `example2`, `example3report`)

```
LoadError: ArgumentError: gees: using a select function is not possible on aarch64 architecture
  [1] gees!(ws::FastLapackInterface.SchurWs{Float64}, ...; select::Function, ...)
    @ FastLapackInterface ~/.julia/packages/FastLapackInterface/KTkhv/src/schur.jl:252
  [2] decompose!(...; kwargs::@Kwargs{select::LinearRationalExpectations.var"#extended_lyapd!##0#..."})
  [3] extended_lyapd!(...) @ LinearRationalExpectations .../src/extended_lyapunov.jl:109
  [4] compute_variance!(...) @ LinearRationalExpectations .../src/variance.jl:193
  [5] compute_variance!(...) @ LinearRationalExpectations .../src/variance.jl:278
  [6] compute_first_order_solution!(...) @ Dynare ~/GitHub/Dynare.jl/src/perturbations.jl:666
  [8] compute_stoch_simul!(...) @ Dynare ~/GitHub/Dynare.jl/src/perturbations.jl:551
 [10] stoch_simul!(...) @ Dynare ~/GitHub/Dynare.jl/src/perturbations.jl:405
```
FastLapackInterface refuses `gees`/`gges` with a `select` function on aarch64
(`schur.jl:251-252` and `465-466`), because it would pass a closure to `@cfunction`.
LinearRationalExpectations' `extended_lyapd!` passes exactly such a closure
(`extended_lyapunov.jl:109`). The result: **order-1 `stoch_simul` fails on this machine
whenever it computes theoretical moments.**

By inspection, the same call sits on the paths both tracks need:
- Track A: `stoch_simul` (`src/perturbations.jl:666`).
- Track B: estimation (`src/estimation/estimation.jl:630` calls `compute_variance!`;
  `src/filters/kalman/kalman.jl:278` calls `extended_lyapd!`). Not run: fs2000 estimation is
  not in the test suite.

`PolynomialMatrixEquations`' GSD solver also passes `select` to `gges!`, but its value is
`FastLapackInterface.id`, a `SCHURORDER` enum and not a `Function` (observed), so the guard does
not apply there.

The fix belongs in a sibling package (LinearRationalExpectations and/or FastLapackInterface),
so per CLAUDE.md §3 it needs your decision on how to host it.

### Error C: `cgg_ramsey` steady state

*Later finding:* this error depends on run order. Run on its own in a fresh process,
`cgg_ramsey` stops with Error B (the aarch64 `gees` error) instead. With the fixed LRE it runs
both alone and in sequence (branch `fix/lre-aarch64-schur`).

```
Dynare couldn't compute the steady state.
Either there is no solution or the guess values
are too far from the solution
  [1] solve_ramsey_steady_state!(context::Context, x0::Vector{Float64}; tolf::Float64)
    @ Dynare ~/GitHub/Dynare.jl/src/steady_state/SteadyState.jl:471
  [3] compute_steady_state!(...) @ Dynare ~/GitHub/Dynare.jl/src/steady_state/SteadyState.jl:214
  [5] compute_stoch_simul!(...) @ Dynare ~/GitHub/Dynare.jl/src/perturbations.jl:546
```
Cause not investigated (step 0 records only). Possibly the same NonlinearSolve version issue as
Error A, or a numerical difference on aarch64.

### Side effects of running the tests

The runs write `*.jls` result files under `test/models/*/*/output/`, and `example3report` writes
`test/report.tex`. None of these are covered by `.gitignore`, so they show as untracked. They were left in place and not committed.

## 3. Pardiso and PATHSolver

Observed, in the test environment:
```
Pardiso.mkl_is_available() = false
Pardiso.panua_is_available() = false
MKLPardisoSolver(): MKL is not available
PATHSolver.c_api_Path_CheckLicense(1, 1) = 1
st = PATHSolver.MCP_Solved     # 1-variable LCP solved by PATH 5.1.99 (free licence)
z = [1.0]
PardisoSolver extension loaded: false
PathSolver extension loaded: true
```
- **Pardiso:** the package loads, but no Pardiso back end exists on this machine. MKL_jll is
  installed but MKL does not support Apple silicon, and Panua Pardiso is not installed (it is
  commercial). The extension fails at load time, which also breaks `Pkg.test()` (section 1).
  The dependency is left in place, as CLAUDE.md §6 requires.
- **PATHSolver:** works, including through Dynare (the `irbc2a` test passes). The free licence
  limits problem size. That limit may matter for large MCPs, but none of the current tests hit it.

## 4. Preprocessor JSON: DynarePreprocessor_jll 7.0.0 vs Dynare 7.2

Reproduce with `baseline/json_diff.sh` (from the repository root). It preprocesses copies of
`test/models/fs2000/fs2000.mod`, `test/models/example1/example1.mod` and
`<DYNARE_REF>/examples/occbin/rbc_occbin.mod` with both binaries
(`language=julia json=compute`, the arguments Dynare.jl uses) in a temporary folder.
The jll binary has to be run through its JLL wrapper (`dynare_preprocessor()`). Run bare, it
fails with a `dyld` symbol error because it needs the jll's `libstdc++`. Dynare.jl already uses
the wrapper.

Observed on all three models (console logs compared by hand for fs2000 and example1 only;
`json_diff.sh` does not diff them):

| Output | Result |
|---|---|
| Preprocessor console log | Identical (fs2000, example1) |
| `model/julia/*.jl` (the files Dynare.jl loads) | Identical, except 7.2 no longer writes `DynamicParamsDerivs.jl` and `StaticParamsDerivs.jl` |
| `model/json/params_derivs.json`, `static_params_derivs.json` | Written by the jll only |
| `modfile.json` | Same statements and values. The jll has `model_info.NNZDerivatives`; 7.2 does not. 7.2 adds `skewness: []` to every `shocks` statement |
| `modfile-original.json` | Only the `skewness: []` addition |
| `dynamic.json`, `static.json` | Same equations and same derivative entries (compared by equation, variable, lag and expression). The index layout changed: the jll gives `nrows`/`ncols` plus `row`/`col` per entry (columns over the lead-lag incidence, e.g. 14 for example1); 7.2 gives `dims` plus `indices` (columns over 3n+exo, e.g. 20) |
| `bytecode/*.bin` | Identical. `bytecode/*.cod` differs (not read by Dynare.jl) |
| `steady_state_model.json` | Identical |
| `occbin_constraints` statement (`rbc_occbin`) | Present in both and identical (2 constraints, with `bind`, `relax`, `error_bind`, `error_relax`) |

Consequences:
- Dynare.jl reads only `modfile.json` (`src/DynareParser.jl:12`) and the `model/julia/*.jl`
  files (by inspection).
- **Dynare.jl fails on 7.2 output** (observed). A scratch copy of
  `test/models/example1pf/example1pf.mod`, preprocessed with the 7.2 binary and run with
  `dynare(path, "nopreprocessing", "stoponerror")`, gives:
  ```
  KeyError: key "NNZDerivatives" not found
    get_model_info(field::Dict{String, Any}) at DynareParser.jl:426
    make_context(...) at DynareParser.jl:182
  ```
- The missing `*ParamsDerivs.jl` files are harmless today. `load_dynare_function` returns a
  no-op for a missing file (`src/dynare_functions.jl:304-310`), and
  `SparseDynamicParametersDerivatives!` / `SparseStaticParametersDerivatives!` are never called
  in `src/`.
- The `skewness` key is ignored by the `shocks` handler (not checked in detail).

**The jll is older than Dynare 7.0** (inference). NEWS.md lists the `skew` keyword in `shocks`
and `estimated_params` as new in 7.0 (released 2026-03-19). The pinned jll rejects it (observed),
while 7.2 accepts it:
```
7.2: exit 0; shocks JSON: [{"name":"e","name2":"e","name3":"e","skewness":"0.5"}]
jll: ERROR: skewtest.mod: line 48, cols 1-4: syntax error, unexpected NAME, expecting CORR or END or VAR
```
(`skewtest.mod` is `example1.mod` with `skew e = 0.5;` added to its `shocks` block.)
So the jll labelled 7.0.0 was built from an earlier preprocessor revision (`e4ba461`) than the
one in the Dynare 7.0 release. CLAUDE.md §3 expects "the JSON should match" between 7.0 and
7.2. It does not quite match, and the jll also does not accept all 7.0 syntax.

## Addendum: after the LinearRationalExpectations fix (branch `fix/lre-aarch64-schur`)

LRE fork `hirothreading/LinearRationalExpectations.jl`, branch `aarch64-lyapd-select` (commit
`fc57bbc`; the later `8476730` changes only a test), used through `Pkg.develop`. Same diagnostic driver, same flags, Julia 1.12.5:

| Unit | Before | After |
|---|---|---|
| `runtests.jl` L14-31 `example1` + `irf` | 1 error | 3 pass |
| `runtests.jl` L32 `example2` | 1 error | ran |
| `runtests.jl` L38 `example3report` | 1 error | ran |
| `runtests.jl` L39 `cgg_ramsey` | 1 error | ran |
| `test_sparsegrids.jl` L4 | 1 error | 1 error (Error A, unrelated) |
| All other units | as before | as before |
| **Total** | 82 pass, 5 errors | **85 pass, 0 fail, 1 error** |

`Pkg.test()` is still blocked by the Pardiso extension (section 1).

Variance check (observed, `baseline/variance_check.jl`): for example1 and example2, the `endogenous_variance` from the fixed
code was compared with `vec(Σ) = (I - A⊗A) \ vec(B Σe B')`, built from the decision rule
(A with nonzero columns at the backward variables). Max relative difference: 1.5e-15
(example1) and 9.3e-14 (example2). This only checks that the code solves the Lyapunov
equation. Parity with MATLAB's theoretical moments comes with Track A.
