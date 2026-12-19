# Dynare.jl port: rules for every agent

Read this whole file and `PORTING_STATUS.md` before starting any task.
Below, `<DYNARE_REF>` means the Dynare 7.2 install folder of the machine you are on
(section 6). Edit this file only when the user asks.

## 1. Goal and definition of done

We extend this fork of Dynare.jl (fork-only for now; nothing goes upstream) until it runs
the same `.mod` files as MATLAB Dynare **7.2** and gives the same results, and is faster
where it matters. This is a behavioural port inside the existing architecture, not a
line-by-line translation of MATLAB code.

A feature counts as **ported** only when a parity test passes: the same `.mod` run in MATLAB
Dynare 7.2 and in Dynare.jl agrees within a stated tolerance. "It runs" is not "it's ported".

## 2. Priorities (in this order unless the user says otherwise)

0. **Baseline.** Get `Pkg.test()` running and record what passes and fails before changing
   anything (see section 6). Nothing else starts until a baseline is recorded.
   The baseline also records whether Pardiso and PATHSolver load on this machine, and which
   Julia versions are installed (the 1.10 floor can't be tested without 1.10; ask before
   installing it).
1. **Track A: `stoch_simul` at order 2 and 3.** `src/perturbations.jl` already calls
   KOrderPerturbations.jl and has order-2 display code, but IRFs are computed only at
   order 1 and nothing is tested against MATLAB. The work is completing the Dynare.jl side,
   the options, and parity tests.
2. **Track B: OccBin, aimed at fast estimation of piecewise-linear models.** This is the
   user's main interest. OccBin does not depend on Track A; the user may swap the order.
   Steps: (a) parity of the existing linear estimation path first: log likelihood at fixed
   parameters and posterior mode for `test/models/fs2000`, because OccBin estimation is built
   on it; (b) a MATLAB timing baseline for OccBin estimation. The installed example
   `<DYNARE_REF>/examples/occbin/rbc_occbin.mod` covers only `occbin_solver`, so ask the user for an
   estimation model, or take one from the Dynare 7.2 test suite; (c) `occbin_constraints`, `occbin_setup`, `occbin_solver` (with
   parity tests), then `estimation` with OccBin: the inversion filter and the piecewise
   Kalman filter, with parity and benchmarks (MATLAB: `matlab/+occbin/`, `matlab/kalman/`, `matlab/estimation/`). First
   check that the preprocessor's JSON output contains the `occbin_constraints` block; if not,
   report it to the user before writing a workaround.
3. Everything else, in the order recorded in `PORTING_STATUS.md`.

## 3. Architecture: do not rebuild what exists

- Parsing is done by the C++ Dynare preprocessor (`DynarePreprocessor_jll`, pinned `~7.0.0`;
  no 7.2 build is registered). It emits JSON, which `src/DynareParser.jl` dispatches
  statement by statement. Add a command by adding a handler there. Never write a `.mod`
  parser in Julia. Dynare 7.1 and 7.2 are maintenance (bug-fix) releases of 7.0 (see
  `<DYNARE_REF>/NEWS.md`), so the JSON should match. Check this once in step 0 by diffing
  the JSON that the 7.2 binary (`<DYNARE_REF>/preprocessor/dynare-preprocessor`) and the
  jll produce for one model.
  Where the 7.0 and 7.2 behaviour differs, record it in `PORTING_STATUS.md` and tell the
  user. Do not bump the jll pin yourself.
- Numerical kernels live in sibling DynareJulia packages: LinearRationalExpectations,
  KOrderPerturbations, KalmanFilterTools, PolynomialMatrixEquations, FastLapackInterface.
  Put fixes and extensions in the package that owns the code. Do not copy that code into
  `src/`. If a sibling package needs changing, ask the user how to host it (fork plus
  `Pkg.develop`) before starting.
- Follow the existing code style and data structures (`Context`, `results`,
  AxisArrayTables). Read the nearest existing feature before writing a new one.
- Keep compatibility with `julia = "1.10"` (the compat floor in Project.toml): don't use
  syntax or Base functions newer than 1.10, even if a newer Julia is installed.

## 4. Source of truth

- The reference is the installed MATLAB Dynare 7.2: `<DYNARE_REF>/matlab/` (source) and
  `<DYNARE_REF>/doc/dynare-manual.html/` (reference manual).
  Get behaviour from these files, not from memory.
- Before porting a routine, read its `.m` file(s). Name them in the docstring and the commit
  message: "Ported from matlab/<path>.m (Dynare 7.2)".
- If the MATLAB code and the manual disagree, follow the code and record the discrepancy in
  `PORTING_STATUS.md`.
- Dynare and this repo are both GPL-3: keep the Dynare Team attribution. Never reproduce
  MathWorks toolbox source.

## 5. Parity testing (the core discipline)

- Expected values come from a script that runs MATLAB Dynare 7.2 and writes fixtures. Commit
  the script, the fixtures, and a note of the Dynare version and tolerance together. Put them
  under `test/parity/<feature>/`.
- `.gitignore` ignores `*.csv`, `*.json` and `*.mat`. Add a negation rule for
  `test/parity/**` (or use another format) so fixtures are actually committed. Check with
  `git status` that they are tracked.
- Never type expected values by hand. Never loosen a tolerance, comment out a test, or drop a
  model to get green. `runtests.jl` already has commented-out tests; don't add to them. If a
  test can't pass yet, use `@test_broken` with a comment saying why.
- Deterministic objects are compared directly: steady state, decision-rule matrices,
  theoretical moments, the log likelihood at fixed parameters, the posterior mode.
- Random output (simulations, MCMC, SMC) cannot match draw for draw: MATLAB and Julia use
  different random number generators. Either compare it statistically (state the test and
  the sample size) or feed both sides the same shock draws from a file.
- Report test results as they are, with the failing output. Never say a suite passes
  without having run it in this session.

## 6. Machine and tools

- **Use the M4 Mac mini only, for now.** Do not use the Mac Pro (`macpro`) or the iMac
  (`imac`) for this project until the user says so: the Mac Pro is busy with long DynareOBC
  runs. When a machine is added, the user will add its paths here.
- **M4 Mac mini:** checkout `/Users/hiro/GitHub/Dynare.jl`. Apple M4, 10 cores, 16 GB RAM.
  - `<DYNARE_REF>` = `/Applications/Dynare/7.2-arm64`
  - MATLAB: `/Applications/MATLAB_R2026a.app/bin/matlab`. Example:
    `/Applications/MATLAB_R2026a.app/bin/matlab -batch "addpath('/Applications/Dynare/7.2-arm64/matlab'); dynare model noclearall nograph" > run.log 2>&1 < /dev/null`
    Tested 2026-12-19: `rbc_occbin.mod` ran in 11 s (33 s including MATLAB start-up).
  - Julia 1.12 (Homebrew, `/opt/homebrew/bin/julia`). No juliaup, no Julia 1.10.
  - GPU: the M4's, usable through Metal.jl (see section 7).
- Work in the main checkout listed above. Don't create other clones or worktrees in the
  user's GitHub folder. Only one agent writes in a checkout at a time.
- Run MATLAB in batch mode with output redirected to a file and stdin from `/dev/null`
  (`matlab -batch "..." > run.log 2>&1 < /dev/null`); don't pipe its output. Add
  `noclearall` and `nograph` to `dynare` calls when timing. Run MATLAB on copies of `.mod`
  files in a temporary folder, never inside `<DYNARE_REF>`.
- On the Mac mini (16 GB), don't run more than one MATLAB session and one heavy Julia
  process at the same time. Check the load before a long run.
- Tests load Pardiso and PATHSolver. If one can't run on this machine (Pardiso relies on
  MKL, which Apple silicon lacks), record it in the baseline and ask the user. Don't delete
  the dependency.
- Ask before installing anything (Homebrew packages, juliaup, other Julia versions).

## 7. Performance (a main goal, especially for OccBin estimation)

- Correctness first: optimise a feature only after its parity tests pass, and rerun them
  after every optimisation.
- Benchmark protocol: same machine, same `.mod`, same options and data on both sides. Time
  MATLAB with a warm-up run excluded and Julia after compilation (BenchmarkTools or a timed
  second call). Report time-to-first-result (including compilation) separately. Record the
  median of several runs, machine load, thread counts and versions in
  `benchmark/RESULTS.md`. Never quote a speedup that isn't in that file.
- Profile before optimising. The usual wins are type stability (`@code_warntype`), no
  allocations inside the likelihood and filter loops (preallocated workspaces, in-place
  linear algebra), and reusing regime-specific matrices across periods and draws.
- Use CPU parallelism for independent work: multiple MCMC chains, SMC particles, and
  likelihood evaluations in tempering steps, via `Threads`. Set the Julia and BLAS thread
  counts explicitly, so together they don't exceed the machine's cores, and record them.
- GPU (Metal.jl) only as a separate experiment on its own branch, after a CPU baseline
  exists, and only with the user's go-ahead. Apple GPUs compute in Float32 only, which can
  break Kalman-filter likelihoods; validate against the Float64 result. Metal.jl needs an
  M-series Mac on macOS 15+. AMD GPUs in Intel Macs can't be used from Julia on macOS:
  AMDGPU.jl uses ROCm, which doesn't run on macOS.

## 8. Status tracking and scope

- `PORTING_STATUS.md` lists every command and block in the Dynare 7.2 manual. For each one
  it records the status, the parity test, and notes. Read it at the start of each task.
  Update it in the same commit as the work.
- Unsupported commands already raise an error in `DynareParser.jl`. Unsupported **options**
  of a supported command must also raise a clear error, never be silently ignored.
- One feature or option per branch, with small commits. Don't refactor unrelated code in the
  same branch. Before coding, write in the task notes which MATLAB files are involved, which
  test models exercise them, and what tolerance applies.

## 9. Git and asking first

- Branch from `main` in this checkout. Never force-push `main`. Push only to `origin` (the
  fork), only when the user asks. Never push to, or open PRs, issues or comments on,
  `DynareJulia` repositories.
- Ask the user before: adding a dependency; changing compat bounds or the preprocessor pin;
  breaking or renaming public API (`@dynare`, `irf`, `simulation`, `Context` fields);
  deleting or weakening any test; long runs (over ~30 minutes); any GPU work.
- The fork is public. Never commit emails, passwords, tokens, keys or full network
  hostnames.
