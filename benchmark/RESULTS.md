# Benchmark results

Protocol: CLAUDE.md §7. Same machine, `.mod`, options and data on both sides; warm-up excluded;
medians of repeated runs; load, thread counts and versions recorded. A speedup may only be quoted
if both sides are recorded here.

## OccBin estimation, NKM model: MATLAB baseline (2026-12-19)

Model, data and scripts: `test/parity/occbin_nkm/` (Dynare 7.2's `tests/occbin/filter/NKM`, one
ZLB constraint, 3 observables, 120 observations, 9 estimated parameters).

What is timed: one evaluation of the estimation objective (minus log posterior), the unit that
drives both the mode search and MCMC. Piecewise Kalman filter (PKF): `dsge_likelihood`;
inversion filter (IVF): `occbin.IVF_posterior`. Both are set up as
`matlab/estimation/evaluate_likelihood.m` does and called directly with `tic`/`toc`; 5 warm-up
calls excluded, then 50 timed calls. Three separate MATLAB sessions: two with MATLAB's default
thread count and one with `maxNumCompThreads(1)` (`benchmark/occbin_nkm/matlab_timings_run1.csv`,
`_run2.csv`, `_1thread.csv`; `time_matlab.m` writes `matlab_timings.csv`, renamed after each run).
The ZLB binds in these evaluations: in 28 of 120 periods with the IVF, and the PKF log
likelihood is 278–377 above the linear filter's (`test/parity/occbin_nkm/check_zlb.txt`).

| Filter | Point | Objective | Median, run 1 | Median, run 2 | Median, 1 thread | IQR, run 1 |
|---|---|---|---|---|---|---|
| PKF | prior mean | −1615.0006 | 63.0 ms | 63.2 ms | 61.8 ms | 61.1–67.5 ms |
| PKF | mode-file point | −1663.9454 | 59.3 ms | 59.4 ms | 60.0 ms | 58.5–60.9 ms |
| IVF | prior mean | −1610.3669 | 95.3 ms | 96.1 ms | 94.0 ms | 94.5–96.0 ms |
| IVF | mode-file point | −1660.9589 | 96.2 ms | 97.8 ms | 94.3 ms | 95.5–97.7 ms |

One thread is as fast as ten: at this model size the time isn't spent in multithreaded linear
algebra. The 1-thread figures are the fair comparison for a Julia run pinned to one thread.

Setup: Apple M4 (10 cores), 16 GB, macOS 27.3; MATLAB R2026a Update 3 (26.1.0.3276743),
`maxNumCompThreads` 10 (runs 1 and 2) or 1; Dynare 7.2 (`/Applications/Dynare/7.2-arm64`).
1-minute load averages before the runs: 2.15, 2.25 and 3.96 (1 thread). Running at the same time: the two idle MATLAB MCP server
processes, and macOS's `biomesyncd` at about 97% of one core.

### Julia (2026-12-19)

`benchmark/occbin_nkm/time_julia.jl`, same protocol: one evaluation of the objective
(`Dynare.occbin_pkf_loglikelihood` plus the log prior; like MATLAB's `dsge_likelihood`, it
recomputes the steady state, the first-order solution and the regime matrices), 5 warm-up calls
excluded, then 50 timed calls; Julia 1.12.5, 1 Julia thread, 1 BLAS thread (OpenBLAS). Two
sessions (`julia_timings_run1.csv`, `_run2.csv`). Same objective values as MATLAB (to 1e-11).
No optimisation has been done yet.

| Filter | Point | Median, run 1 | Median, run 2 | IQR, run 1 | MATLAB median, 1 thread | MATLAB / Julia |
|---|---|---|---|---|---|---|
| PKF | prior mean | 28.6 ms | 28.8 ms | 28.3–29.1 ms | 61.8 ms | 2.2 |
| PKF | mode-file point | 33.0 ms | 33.3 ms | 32.8–33.4 ms | 60.0 ms | 1.8 |

Time to the first objective value, including loading and compiling: 53.2 s in the first session
(which also precompiled the changed Dynare.jl), 10.4 s in the second. 1-minute load averages
before the runs: 2.11 and 1.87. The IVF is not ported yet.

### Julia, PKF and IVF (2026-12-20)

The same script, extended to the inversion filter (`occbin_ivf_loglikelihood` plus the log prior;
like MATLAB's `occbin.IVF_posterior`, it recomputes the steady state, the first-order solution
and the regime matrices), branch `occbin/ivf`. Two sessions (`julia_timings_run3.csv`,
`_run4.csv`); Julia 1.12.5, 1 Julia thread, 1 BLAS thread (OpenBLAS). Same objective values as
MATLAB (IVF: −1610.3668706595 and −1660.9588540382, MATLAB −1610.3669 and −1660.9589; parity
test in `test/parity/occbin_ivf`). No optimisation has been done.

| Filter | Point | Median, run 3 | Median, run 4 | IQR, run 3 | MATLAB median, 1 thread | MATLAB / Julia |
|---|---|---|---|---|---|---|
| PKF | prior mean | 29.1 ms | 29.1 ms | 28.6–29.4 ms | 61.8 ms | 2.1 |
| PKF | mode-file point | 33.7 ms | 33.6 ms | 33.0–34.1 ms | 60.0 ms | 1.8 |
| IVF | prior mean | 50.1 ms | 50.1 ms | 49.6–50.6 ms | 94.0 ms | 1.9 |
| IVF | mode-file point | 51.7 ms | 51.9 ms | 51.2–52.4 ms | 94.3 ms | 1.8 |

Time to the first objective value, including loading and compiling: 57.9 s in the first session
(which also precompiled the changed Dynare.jl), 8.8 s in the second. 1-minute load averages
before the runs: 2.80 and 2.32 (no other heavy process; MATLAB idle).

### Julia, after the first optimisation (2026-12-20)

Branch `perf/occbin-likelihood`, guided by profiling (one evaluation allocated 210 MiB, and most
of the time went to the OccBin solver):

- the solver caches each period's solution matrices under a regime sequence, as MATLAB's
  persistent cache does (`OccbinDM.ss_cache`): the matrices of periods i..T_max depend only on
  the regimes of those periods, and the PKF and IVF call the solver many times per period;
- the simulation over the look-ahead horizon runs in place (`mul!` into views), with the same
  operations in the same order.

The results are bit-identical: every parity suite gives the same figures as before (for
example newrat on NKM still takes 4169 evaluations to 1696.158423, a path that changes with any
difference in the last bits). Same script and protocol, two sessions (`julia_timings_run5.csv`,
`_run6.csv`), 1 Julia thread, 1 BLAS thread.

| Filter | Point | Median, run 5 | Median, run 6 | IQR, run 5 | Before (run 3) | MATLAB median, 1 thread | MATLAB / Julia |
|---|---|---|---|---|---|---|---|
| PKF | prior mean | 16.4 ms | 16.3 ms | 16.2–16.5 ms | 29.1 ms | 61.8 ms | 3.8 |
| PKF | mode-file point | 17.9 ms | 18.0 ms | 17.8–18.0 ms | 33.7 ms | 60.0 ms | 3.3 |
| IVF | prior mean | 30.1 ms | 30.1 ms | 30.0–30.3 ms | 50.1 ms | 94.0 ms | 3.1 |
| IVF | mode-file point | 30.8 ms | 30.9 ms | 30.5–31.0 ms | 51.7 ms | 94.3 ms | 3.1 |

Allocations per evaluation (single `@time` at the mode-file point): PKF 210 → 99 MiB, IVF
281 → 147 MiB. Time to the first objective value: 9.8 s and 9.1 s (Dynare.jl already
precompiled). 1-minute load averages before the runs: 3.89 and 3.28 (macOS's `biomesyncd` at
about one core; no other heavy process).

### Julia, second optimisation pass (2026-12-20)

Branch `perf/occbin-likelihood-2`, bit-identical again (all parity suites give the same figures;
newrat on NKM: 4169 evaluations to 1696.158423): the solver shifts the path in place for shock
periods without shocks (the PKF passes 3 shock periods, the last two zero), and reuses one work
array per parameter vector for the path. Allocations per evaluation: PKF 99 → 59 MiB, IVF
147 → 104 MiB. Two sessions (`julia_timings_run7.csv`, `_run8.csv`), 1 Julia thread, 1 BLAS
thread; 1-minute load averages before the runs 3.90 and 3.42 (higher than for runs 5 and 6).

| Filter | Point | Median, run 7 | Median, run 8 | IQR, run 7 | Before (run 5) | MATLAB median, 1 thread | MATLAB / Julia |
|---|---|---|---|---|---|---|---|
| PKF | prior mean | 15.2 ms | 15.4 ms | 15.0–15.4 ms | 16.4 ms | 61.8 ms | 4.1 |
| PKF | mode-file point | 16.7 ms | 16.8 ms | 16.4–16.9 ms | 17.9 ms | 60.0 ms | 3.6 |
| IVF | prior mean | 29.5 ms | 29.2 ms | 29.2–29.9 ms | 30.1 ms | 94.0 ms | 3.2 |
| IVF | mode-file point | 30.1 ms | 30.0 ms | 29.9–30.8 ms | 30.8 ms | 94.3 ms | 3.1 |

The MCMC benchmark below was run before this pass.

## MCMC of the estimation command, NKM model with the OccBin PKF (2026-12-20)

Scripts: `benchmark/occbin_nkm_mcmc/time_matlab.m` (through `run_matlab.sh`) and
`time_julia.jl`. Random-walk Metropolis-Hastings, 2 chains of 2000 draws, from MATLAB's newrat
end point (`test/parity/occbin_nkm/fixtures_mode.csv`), proposal covariance from the prior
variances (`mcmc_jumping_covariance = prior_variance`), `mh_jscale = 0.05`: the settings of the
`nkm_replay` parity case (`test/parity/mcmc`), whose replay shows the two samplers make the same
draws from the same random numbers. Timed: the sampling stage only (MATLAB's `posterior_sampler`,
called directly after an `estimation` run that set everything up; Dynare.jl's `rwmh_sampler`,
including the per-chain copies of the context when Julia has several threads); one warm-up of
2 chains of 50 draws excluded, then 3 timed runs. MATLAB's chains run one after the other
(its parallel sampler switched off); Dynare.jl's run one after the other on 1 Julia thread and in
parallel on 2. The random numbers differ between the two programs, so the chains differ
(acceptance ratios 0.31–0.38 on both sides); each evaluation solves the model at a new point, so
no cache carries over between draws on either side.

| Program | Threads | Run 1 | Run 2 | Run 3 | Median | Per draw | MATLAB / Dynare.jl |
|---|---|---|---|---|---|---|---|
| MATLAB R2026a, Dynare 7.2 | `maxNumCompThreads` 10, chains serial | 274.7 s | 276.6 s | 269.9 s | 274.7 s | 68.7 ms | |
| Dynare.jl, Julia 1.12.5 | 1 Julia thread, 1 BLAS thread | 82.9 s | 81.5 s | 85.6 s | 82.9 s | 20.7 ms | 3.3 |
| Dynare.jl, Julia 1.12.5 | 2 Julia threads (chains in parallel), 1 BLAS thread | 47.3 s | 46.0 s | 48.7 s | 47.3 s | 11.8 ms | (not comparable) |

The like-for-like comparison is the serial one (3.3). The 2-thread row runs the chains in
parallel while MATLAB's ran serially; MATLAB's default for several chains is its parallel pool,
which was not timed, so no ratio is given for that row. MATLAB's 10 computational threads don't
help at this model size (see the per-evaluation table above: 1 thread is as fast). Dynare.jl's draws are identical on 1 and 2 threads (each chain has its
own random stream). MATLAB's parallel pool (its default for several chains) was not timed: it
would run the 2 chains in parallel too, after starting a pool. Load averages (1 minute) before the
runs: MATLAB 2.35; Julia 2.08 (1 thread) and 2.19 (2 threads); macOS's `biomesyncd` was using
about one core during part of the runs; nothing else heavy ran. Files:
`benchmark/occbin_nkm_mcmc/matlab_timings.csv`, `julia_timings_1threads.csv`,
`julia_timings_2threads.csv`.
