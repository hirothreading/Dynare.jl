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

## Posterior mode search with parallel finite differences: Apple M4 (provisional, 2026-12-20)

**Provisional: Apple M4 Mac mini, shared with other jobs while timing (load 1.9 to 4.4), and
without a MATLAB side: no speed-up against MATLAB is claimed from this section. The comparison
with MATLAB is in the next section (Mac Pro).**

Script `benchmark/estimation_speed/time_newrat.jl`: newrat for a fixed number of iterations (NKM
with the PKF 5, with the IVF 3, SW2007 3) from the prior mean (NKM) or the initial values
(SW2007), then hessian.m at the end point. Julia 1.12.5, one process with 8 Julia threads, BLAS 1
thread, 5 timed runs after a warm-up, medians in seconds. Columns: number of tasks. The paths and
results are bit-identical for every task count (the script checks it). (On the Mac Pro at
`43ba5f4` the SW2007 run with 2 tasks differed from the serial one: the objective depended on
the points evaluated before, through the start of the steady-state computation; fixed in
`afa9fe1`, see PORTING_STATUS.md.) The M4 has 4 performance cores: the columns 6 and 8 mix in
efficiency cores.

| Model (iterations, evaluations) | Part | 1 | 2 | 3 | 4 | 6 | 8 |
|---|---|---|---|---|---|---|---|
| NKM PKF (5, 435) | newrat | 5.61 | 4.24 | 4.04 | 4.06 | 4.03 | 4.06 |
| NKM PKF | Hessian (91 evaluations) | 1.22 | 0.70 | 0.52 | 0.45 | 0.45 | 0.47 |
| NKM IVF (3, 295) | newrat | 7.37 | 5.50 | 5.05 | 5.06 | 4.87 | 4.84 |
| NKM IVF | Hessian | 2.51 | 1.33 | 0.95 | 0.80 | 0.66 | 0.57 |
| SW2007 (3, 884) | newrat | 1.12 | 0.81 | 0.79 | 0.80 | 1.04 | 1.24 |
| SW2007 | Hessian (1333 evaluations) | 1.80 | 1.09 | 1.00 | 1.04 | 1.91 | 2.66 |

At 4 tasks against 1: newrat 1.38x (NKM PKF), 1.46x (NKM IVF), 1.40x (SW2007); the Hessian 2.7x,
3.1x, 1.7x. newrat's line searches are serial, which caps its gain. Beyond 4 tasks SW2007 gets
slower than serial: its likelihood is 82% Kalman filter, whose throughput per call (ms, 400
likelihoods, 1/2/4/8 tasks) is 1.06 / 0.62 / 0.59 / 1.51; not garbage collection (same with GC
off); suspected, not verified: contention in OpenBLAS for many small calls. The default is
therefore `min(Threads.nthreads(), 4)` tasks.

Likelihood evaluations after the OccBin solver's work-array change (1 thread, mode-file point,
values bit-identical before and after): PKF 14.5 ms and 24.3 MiB per call (was 17.6 ms, 59.5
MiB); IVF 27.7 ms and 16.8 MiB (was 30.6 ms, 104 MiB). `smoother_redux` on SW2007: 4.3 ms and
10.5 MiB (was 6.0 to 6.5 ms, 39.2 MiB; full smoother 7.5 ms, 8.7 MiB); on NKM with OccBin 25.2 ms
(full smoother 24.7 ms): the OccBin passes dominate there.

All figures in this section were measured by the agent that wrote the code (logs outside the
repository); the lead reran the tests, not the timings.

## Posterior mode search and Hessian against MATLAB Dynare 7.2: 2013 Mac Pro (2026-12-20/21)

Machine: 2013 Mac Pro, Intel Xeon E5-2697 v2 (12 cores, 24 threads), 64 GB, macOS x86_64. Other
users' processes kept the load average between about 1.3 and 3.4 before each run (recorded per
row in the CSV files).

- **Julia**: commit `afa9fe1`, Julia 1.13.2, one process with 12 Julia threads, BLAS 1 thread
  (OpenBLAS 0.3.30); `benchmark/estimation_speed/time_newrat.jl 1,2,3,4,6,8,12 5`: one warm-up
  run per task count excluded (compilation), then 5 timed runs, medians. Run by the lead on
  2026-12-21 (02:27 to 03:01), right after a `Pkg.test()` on the same machine. Raw rows:
  `benchmark/estimation_speed/macpro_julia_timings_12threads.csv`. The script found every run
  identical to the run with 1 task (path, end point, Hessian), for the three models.
- **MATLAB**: R2025b Update 7, Dynare 7.2 (x86_64), `time_matlab_newrat.m` through
  `run_matlab.sh` at commit `43ba5f4` (the script has not changed since): `newrat`
  (`mode_compute = 5`) for the same fixed number of iterations from the same start, then
  `hessian.m` at the end point; one warm-up run excluded, 5 timed runs, medians; once with
  MATLAB's default threads (`maxNumCompThreads` 12) and once with 1 thread. Run on 2026-12-20
  (22:33 to 23:59). Raw rows: `macpro_matlab_timings_12threads.csv`,
  `macpro_matlab_timings_1threads.csv`. (The 1-thread MATLAB process was killed by the system
  at exit, after writing its results; R2025b/R2026a often end that way in batch mode.)

**The two programs do not walk the same path**: after the same number of newrat iterations they
have made different numbers of evaluations and are at different points (NKM with the PKF:
MATLAB 510 evaluations, objective -1691.892; Dynare.jl 816, -1695.529. NKM with the IVF: 327,
-1681.798 against 340, -1681.732. SW2007: 896, 1542.355 against 859, 1543.506). The objective
of the OccBin models has jumps and the searches part ways early (PORTING_STATUS.md, newrat).
So the total times of a search are not times for the same work: **the comparable figure is the
time per evaluation of the objective** (search time divided by evaluations), and the Hessian,
which is the same routine with the same number of points on both sides.

Mode search, seconds (median of 5) and milliseconds per evaluation:

| Model | MATLAB, 12 threads | MATLAB, 1 thread | Dynare.jl, 1 task | 2 | 4 | 12 |
|---|---|---|---|---|---|---|
| NKM, PKF (5 iterations) | 161.5 s, 510 ev., 317 ms | 157.3 s, 309 ms | 30.4 s, 816 ev., 37.3 ms | 26.1 s | 24.6 s, 30.2 ms | 23.6 s |
| NKM, IVF (3 iterations) | 167.7 s, 327 ev., 513 ms | 156.0 s, 477 ms | 16.1 s, 340 ev., 47.4 ms | 12.6 s | 11.6 s, 34.2 ms | 11.2 s |
| SW2007 (3 iterations) | 12.76 s, 896 ev., 14.2 ms | 11.53 s, 12.9 ms | 4.08 s, 859 ev., 4.75 ms | 3.40 s | 3.34 s, 3.89 ms | 3.41 s |

Hessian at the end point (`hessian.m`: 91 evaluations for NKM, 1333 for SW2007), seconds:

| Model | MATLAB, 12 threads | MATLAB, 1 thread | Dynare.jl, 1 task | 2 | 3 | 4 | 6 | 8 | 12 |
|---|---|---|---|---|---|---|---|---|---|
| NKM, PKF | 30.16 | 28.38 | 3.65 | 2.06 | 1.56 | 1.32 | 1.15 | 1.01 | 0.94 |
| NKM, IVF | 48.89 | 45.97 | 4.50 | 2.45 | 1.77 | 1.39 | 1.10 | 0.88 | 0.71 |
| SW2007 | 19.51 | 17.62 | 6.57 | 4.80 | 4.72 | 4.68 | 4.67 | 4.74 | 4.97 |

Ratios, MATLAB with its default threads over Dynare.jl (time per evaluation for the search;
total time for the Hessian):

| Model | Search, 1 task | Search, 4 tasks | Hessian, 1 task | Hessian, 4 tasks | Hessian, 12 tasks |
|---|---|---|---|---|---|
| NKM, PKF | 8.5x | 10.5x | 8.3x | 22.9x | 31.9x |
| NKM, IVF | 10.8x | 15.0x | 10.9x | 35.1x | 68.8x |
| SW2007 | 3.0x | 3.7x | 3.0x | 4.2x | 3.9x |

Against MATLAB limited to 1 thread the ratios are 3% to 10% smaller (MATLAB is slightly
faster with 1 thread on these models).

Reading:
- Parallel tasks help the Hessian of the OccBin models up to the 12 cores (3.9x and 6.3x at 12
  tasks against 1) and the search much less (1.2x to 1.4x at 4 tasks: newrat's line searches are
  serial).
- On SW2007 nothing is gained beyond 2 to 3 tasks (search 1.2x, Hessian 1.4x) and 12 tasks are
  slower than 6, as on the M4: the default stays `min(Threads.nthreads(), 4)` tasks
  (`MODE_SEARCH_MAX_TASKS`).
- Time to first result (compilation included) is not in these figures: the whole Julia script,
  with its warm-up runs, took 2135 s for 21 configurations of 6 runs each.

## Cost of MATLAB's conditioning test in the linear likelihood (2026-12-21)

Since `ccbaa0c` the multivariate Kalman filter of the likelihood makes MATLAB's test of a badly
conditioned forecast error variance in every period (`rcond(F) < kalman_tol`, kalman_filter.m),
so that a singular point falls back to the univariate filter as in MATLAB. The Mac Pro figures
for SW2007 in the section above predate that test.

Apple M4 Mac mini, Julia 1.12.5, 1 Julia thread, default BLAS threads; `Dynare.loglikelihood`
at the mode file's point, after compilation; each figure is the median over 3 rounds of the
median of 5 x 50 evaluations, the three variants interleaved in each round (machine load 2.8 to
3.3 from other jobs, the same for the three). Measured by the agent that wrote the code, in a
scratch copy; the lead reran the tests, not the timings.

| Model (observed variables, states, periods) | no test (code before `ccbaa0c`) | first version (LAPACK estimate `dpocon` every period, fork `78b2416`) | certificate (fork `2d4227e`) | allocations per evaluation (all three) |
|---|---|---|---|---|
| fs2000 (2, 6, 192) | 0.156 ms | 0.222 ms (+42%) | 0.158 ms (+1.3%) | 16736 bytes |
| SW2007 (7, 27, 230) | 1.350 ms | 1.535 ms (+13.7%) | 1.365 ms (+1.1%) | 88896 bytes |

The certificate is a lower bound of the reciprocal condition number from the Cholesky factor the
filter has already computed (two triangular solves with its comparison matrix); the exact test
runs only where the bound is below 4 `kalman_tol`, which happens in no period at either mode.
Log likelihoods and the per-period contributions are bit-identical between the two fork
versions on the 270 evaluations of `test/parity/likelihood_filters`.

## Switch to the steady-state Kalman filter (`riccati_tol`), 2026-12-21

MATLAB's filters stop updating the gain once it has converged to `riccati_tol` (default 1e-6)
and run the steady-state filter from there. Ported in fork `da29db9` of KalmanFilterTools; in
Dynare.jl it is off by default (`context.work.likelihood.riccati_tol = -1`).

Apple M4 Mac mini, Julia 1.12.5, 1 Julia thread, BLAS 4 threads, machine load 3.8 to 4.7 from
other jobs; `Dynare.loglikelihood` after compilation; each figure is the median over 3 rounds of
the median of 5 x 50 evaluations, the variants interleaved in each round. Allocations are the
same for every variant (16736 bytes per evaluation for fs2000, 88896 for SW2007). Measured by
the agent that wrote the code, in a scratch copy; the lead reran the tests, not the timings.

| Model, point | off | 1e-6 (MATLAB's default) | 1e-4 | 1e-3 | 1e-2 |
|---|---|---|---|---|---|
| fs2000 (2 observed variables, 192 periods), mode | 0.1575 ms | 0.1577 ms, no switch | 0.1464 ms, from period 170 | | |
| fs2000, prior mean | 0.1582 ms | 0.1489 ms, from 172 | 0.1241 ms, from 120 | | |
| SW2007 (7 observed variables, 230 periods), mode | 1.358 ms | 1.373 ms, no switch | 1.386 ms, no switch | 1.160 ms, from 182 | 0.580 ms, from 49 |
| SW2007, prior mean | 1.358 ms | 1.383 ms, no switch | 1.380 ms, no switch | 0.897 ms, from 121 | 0.490 ms, from 28 |

With MATLAB's default tolerance neither model switches at its mode, so the switch saves nothing
there (the rows then show the cost of the test of the gain, 1 to 2% on SW2007, inside the spread
between rounds); it saves 6% on fs2000 at the prior mean. The gains come with looser tolerances,
which change the likelihood. The switch periods are MATLAB's in every fixture.

## Cost of the covariance-matrix checks in the estimation objective (2026-12-23)

Since `d1c8d23` every evaluation of the likelihood (linear filter, OccBin PKF and IVF) makes MATLAB's
definiteness checks of `Sigma_e` and `H` after the parameters are set
(`check_definiteness_estimation!`, `src/check_model.jl`). Two measurements on the Apple M4 Mac mini,
Julia 1.12.5, 1 Julia thread, 1 BLAS thread, no other job of ours running (1-minute load average 2.4
to 4.0 during the runs); files in `benchmark/occbin_nkm/check_cost/` (`run_log.txt` is the log of
the whole run).

**The check alone** (`time_check.jl`: median over 7 rounds of 200000 calls):

| Model | Time per call | Allocated per call |
|---|---|---|
| NKM, PKF (no estimated correlation: the check has nothing to test) | 58 ns | 208 bytes |
| Smets and Wouters (2007) with three estimated correlations (Cholesky of `Sigma_e`) | 645 ns | 3072 bytes |

That is 0.0004 % of an NKM objective evaluation (13.6 ms) and, for the second line, about 0.05 % of
the Smets and Wouters likelihood evaluation recorded above (1.365 ms).

**The NKM objective before and after** (`benchmark/occbin_nkm/time_julia.jl`, protocol of the first
section: 5 warm-up calls, then 50 timed calls): `main` before the batch (`7125522`) and after it
(`cd239e0`), three rounds, the two versions interleaved (`julia_timings_before_run<k>.csv`,
`julia_timings_after_run<k>.csv`). The objective values are identical to the last digit.

| Filter | Point | Before: medians of the 3 rounds | After: medians of the 3 rounds | Median before → after |
|---|---|---|---|---|
| PKF | prior mean | 13.72, 13.35, 13.57 ms | 13.69, 13.74, 13.87 ms | 13.57 → 13.74 ms (+1.2 %) |
| PKF | mode-file point | 14.93, 14.71, 14.82 ms | 15.10, 14.86, 15.26 ms | 14.82 → 15.10 ms (+1.9 %) |
| IVF | prior mean | 27.19, 27.31, 27.20 ms | 27.38, 27.29, 27.91 ms | 27.20 → 27.38 ms (+0.7 %) |
| IVF | mode-file point | 27.99, 27.95, 28.07 ms | 28.15, 28.05, 28.64 ms | 27.99 → 28.15 ms (+0.6 %) |

The differences (0.6 to 1.9 %) are of the size of the spread between rounds of one version (up to
2.7 %), and the check itself accounts for 0.0004 %: no slowdown that this protocol can measure. The
batch also changed the pinned LinearRationalExpectations and KOrderPerturbations forks; neither
change is on the path of this objective. MATLAB was not timed again: against the MATLAB medians of
2026-12-19 on this machine (1 thread: PKF 61.8 and 60.0 ms, IVF 94.0 and 94.3 ms) the ratios
MATLAB / Julia of the "after" medians are 4.5 and 4.0 (PKF), 3.4 and 3.4 (IVF), with the MATLAB side
measured on another day and under another load.

### After the complex-likelihood change of the OccBin filters (2026-12-23)

The next change lets the piecewise Kalman filter carry a complex period density where a forecast
error variance has a negative determinant (MATLAB's `log(det(F))`; the field is a `Float64` or a
`ComplexF64`), and the inversion filter test the sign of a determinant. Same protocol and machine
(load 2.9 to 3.5): `main` at `cd239e0` against the tree with the change, three interleaved rounds
(`complex_julia_timings_before_run<k>.csv`, `complex_julia_timings_after_run<k>.csv`,
`complex_run_log.txt`). The objective values are identical to the last digit.

| Filter | Point | Before: medians of the 3 rounds | After: medians of the 3 rounds | Median before → after |
|---|---|---|---|---|
| PKF | prior mean | 13.45, 13.47, 13.43 ms | 13.41, 13.38, 13.35 ms | 13.45 → 13.38 ms (−0.5 %) |
| PKF | mode-file point | 14.48, 14.67, 14.57 ms | 14.83, 14.69, 14.78 ms | 14.57 → 14.78 ms (+1.5 %) |
| IVF | prior mean | 26.98, 27.08, 27.15 ms | 27.18, 27.11, 27.03 ms | 27.08 → 27.11 ms (+0.1 %) |
| IVF | mode-file point | 27.47, 27.95, 27.70 ms | 27.72, 27.68, 27.81 ms | 27.70 → 27.72 ms (+0.1 %) |

No slowdown that this protocol can measure. The linear filter (KalmanFilterTools fork `bd594a3`)
takes its new branch only in a period whose Cholesky decomposition fails; the agent that wrote it
reports the same bits and the same allocations as before on 488 evaluations with positive
definite matrices (Smets and Wouters (2007) and a small model, with and without missing
observations, both `riccati_tol` settings); the lead reran the tests, not that comparison.

### After the smoother and prior changes of 2026-12-24

The batch of 2026-12-24 changes the OccBin smoother's univariate update (a complex likelihood term
where a variance is negative), the prior density (`prior_logpdf`) and the KalmanFilterTools fork
(`beb3b3e`: smoothers with `kalman_tol`). Same protocol and machine (load 2.7 to 3.9): `main` at
`b16b928` against the branch at `79c7039`, three interleaved rounds
(`smoother_julia_timings_before_run<k>.csv`, `smoother_julia_timings_after_run<k>.csv`,
`smoother_run_log.txt`). The objective values are identical to the last digit.

| Filter | Point | Before: medians of the 3 rounds | After: medians of the 3 rounds | Median before → after |
|---|---|---|---|---|
| PKF | prior mean | 13.44, 13.39, 13.66 ms | 13.54, 13.55, 13.44 ms | 13.44 → 13.54 ms (+0.7 %) |
| PKF | mode-file point | 14.66, 14.69, 14.82 ms | 14.63, 14.61, 14.77 ms | 14.69 → 14.63 ms (−0.4 %) |
| IVF | prior mean | 27.01, 27.03, 26.98 ms | 26.99, 27.11, 27.33 ms | 27.01 → 27.11 ms (+0.4 %) |
| IVF | mode-file point | 27.69, 27.70, 28.20 ms | 27.74, 27.79, 27.83 ms | 27.70 → 27.79 ms (+0.3 %) |

No slowdown that this protocol can measure (the rounds differ from each other by up to 2 %).

### After the filter options and the diffuse smoother fix of 2026-12-24 (second batch)

The second batch of 2026-12-24 lets the OccBin filters read `presample`, `lik_init` and `kalman_algo`
(`src/occbin/diffuse.jl`; the default path keeps its code), stores the declared prior moments, and moves
the KalmanFilterTools fork to `eee4053` (diffuse smoother). Same protocol and machine (load 2.4 to 3.4):
`main` at `d2dcfaa` (source as `79c7039`) against the branch at `8042098`, three interleaved rounds
(`filter_options_julia_timings_before_run<k>.csv`, `filter_options_julia_timings_after_run<k>.csv`,
`filter_options_run_log.txt`). The objective values are identical to the last digit.

| Filter | Point | Before: medians of the 3 rounds | After: medians of the 3 rounds | Median before → after |
|---|---|---|---|---|
| PKF | prior mean | 13.50, 13.35, 13.46 ms | 13.55, 13.27, 13.27 ms | 13.46 → 13.27 ms (−1.4 %) |
| PKF | mode-file point | 14.62, 14.53, 14.58 ms | 14.70, 14.55, 14.48 ms | 14.58 → 14.55 ms (−0.2 %) |
| IVF | prior mean | 27.00, 26.92, 27.14 ms | 27.06, 27.12, 26.98 ms | 27.00 → 27.06 ms (+0.2 %) |
| IVF | mode-file point | 27.64, 27.61, 27.71 ms | 27.70, 28.03, 27.67 ms | 27.64 → 27.70 ms (+0.2 %) |

No change that this protocol can measure (the rounds differ from each other by up to 2 %).

### After the batch of 2026-12-24 with `lik_init` 4 and 5 (third batch)

The third batch of 2026-12-24 adds `lik_init` 4 and 5 (a branch at the start of the OccBin filters and of the linear
likelihood; the default path keeps its code), MATLAB's error 5 and the unit-root check in `newrat_objective` (after a
failure only, and one scan of the eigenvalues in the linear objective), and moves the KalmanFilterTools fork to
`064313f`. Same protocol and machine, busier than usual (load 2.6 to 3.2, MATLAB fixture runs had just ended): `main`
at `bca7564` (source as `8042098`) against the branch at `c0a4f1b`, three interleaved rounds
(`lik_init45_julia_timings_before_run<k>.csv`, `lik_init45_julia_timings_after_run<k>.csv`, `lik_init45_run_log.txt`).
The objective values are identical to the last digit.

| Filter | Point | Before: medians of the 3 rounds | After: medians of the 3 rounds | Median before → after |
|---|---|---|---|---|
| PKF | prior mean | 13.87, 13.41, 13.76 ms | 13.68, 13.55, 13.77 ms | 13.76 → 13.68 ms (−0.6 %) |
| PKF | mode-file point | 15.28, 15.17, 15.63 ms | 14.85, 14.84, 15.05 ms | 15.28 → 14.85 ms (−2.8 %) |
| IVF | prior mean | 27.52, 27.21, 28.12 ms | 27.75, 27.28, 27.43 ms | 27.52 → 27.43 ms (−0.3 %) |
| IVF | mode-file point | 28.09, 27.98, 30.22 ms | 28.26, 27.97, 28.17 ms | 28.09 → 28.17 ms (+0.3 %) |

No change that this protocol can measure (the rounds differ from each other by up to 8 % on this busier machine).

## OccBin estimation objective: third optimisation pass (2026-12-25)

One evaluation of the estimation objective on NKM, same script and protocol as the first section
(`benchmark/occbin_nkm/time_julia.jl`: 5 warm-up calls excluded, 50 timed, median; Julia 1.12.5, 1 Julia thread, 1 BLAS
thread; Apple M4). Three stages of the branch `followups-2026-12-29`, each built in its own clean tree and timed in three
interleaved rounds by the lead, no agent running (1-minute load 2.7 to 4.3, higher than for the earlier passes;
`julia_timings_perf3_<commit>_round<k>.csv`):
- `fd35270`: before (the code of the previous entry plus the tidy-up commits of the batch);
- `baa0499`: the same floating-point calls without the repeated evaluations and allocations (the inversion filter looked
  up the evaluations it had already made in a period; work arrays in the solver and the PKF; the regime cache as a tree;
  no `deepcopy` of the options; `rank` answered from the determinant where it shows full rank with a wide margin);
- `dd22448`: the solver stops the 201-period look-ahead path after the last period in which the constraint may bind (one
  constraint that compares a variable with a constant level, a guess that ends relaxed, `curb_retrench` off; a derived
  bound of the rounding errors; otherwise the path is simulated in full).

**The results are bit-identical**: `benchmark/occbin_nkm/check_bits.jl` (7929 lines of hexadecimal values and digests: both
filters at the named points and 200 prior draws with every per-period output, missing data, measurement errors, the
filter options, the unit-root model, 150 random solver calls per model with one and two constraints, the smoother) gives
the same file for the three stages on the M4 (Julia 1.12.5) and on the 2013 Mac Pro (x86_64, Julia 1.13); the objective
values below are equal to the last digit.

| Filter | Point | `fd35270`: medians of the 3 rounds | `baa0499` | `dd22448` | Median before → after |
|---|---|---|---|---|---|
| PKF | prior mean | 13.62, 13.43, 13.69 ms | 9.51, 9.68, 13.36 ms | 1.650, 1.711, 1.695 ms | 13.62 → 1.695 ms |
| PKF | mode-file point | 14.90, 14.68, 14.98 ms | 10.46, 10.66, 14.17 ms | 1.809, 1.785, 1.809 ms | 14.90 → 1.809 ms |
| IVF | prior mean | 27.18, 27.08, 28.28 ms | 9.70, 9.71, 13.68 ms | 0.919, 0.925, 0.942 ms | 27.18 → 0.925 ms |
| IVF | mode-file point | 27.76, 27.63, 33.27 ms | 9.94, 9.99, 15.71 ms | 0.949, 0.946, 0.958 ms | 27.76 → 0.949 ms |

(The third round of `baa0499` ran during a load peak; its median over the rounds is 9.68, 10.66, 9.71 and 9.99 ms.)
Allocations per evaluation (`@allocated`, same four points): 23.05, 24.34, 16.45, 16.78 MiB before; 2.30, 2.38, 1.74,
1.76 MiB at `baa0499`; 2.32, 2.39, 1.76, 1.77 MiB at `dd22448`. Time to the first objective value: 9.2 s.

MATLAB the same day, same machine and protocol (`test/parity/occbin_nkm/time_matlab.m`, R2026a Update 3, stock Dynare
7.2 files, `maxNumCompThreads(1)`, load about 4; `matlab_timings_1thread_20261225.csv`), against `dd22448`:

| Filter | Point | MATLAB median, 1 thread | Dynare.jl median | MATLAB / Dynare.jl |
|---|---|---|---|---|
| PKF | prior mean | 64.6 ms | 1.695 ms | 38 |
| PKF | mode-file point | 61.7 ms | 1.809 ms | 34 |
| IVF | prior mean | 99.1 ms | 0.925 ms | 107 |
| IVF | mode-file point | 99.6 ms | 0.949 ms | 105 |

(MATLAB on 2026-12-19, at a lower load: 61.8, 60.0, 94.0 and 94.3 ms.) Not measured again in this pass: the mode search,
the Hessian and the MCMC, whose figures above were taken with the earlier objective; their times contain the objective and
their own overhead (line searches, the sampler, copies of the context), so the ratios of this table don't carry over.

Where the time goes now (the agent's profile, PKF at the mode-file point): the solver about 50 % (the path's remaining
matrix-vector products 20 %, the bound 6 %), the PKF updates outside the solver about 23 %, the model solution and the
regime matrices about 13 %, garbage collection about 11 %.

## OccBin estimation: fourth optimisation pass, and the MCMC again (2026-12-25)

**What surrounds the objective costs nothing measurable.** With the objective of the third pass, the sampler, newrat,
csminwel and the Hessian add 0.0 to 0.2 % to a draw or an evaluation (0.2 to 2 µs; the agent's measurement with a timer
around the objective in the real sampler and searches). The 20.7 ms per draw of the MCMC section above was the old
objective. So the fourth pass is the objective again, in three commits on `followups-2026-12-30`, each built in its own
clean tree:
- `a762a62`: before (`main` after the third pass);
- `30ebd47`: the same floating-point calls: `det(F)` and `inv(F)` of the PKF from one LU, the products of the reference
  regime's shock matrix once per parameter vector, the LU of the inversion filter's `rcond` reused for its Newton step, LU
  and inverse in place with work arrays (direct `dgetrf`/`dgetri` calls);
- `77b3886`: products with the selection matrix `Z` as copies of rows and columns (exact for finite numbers; otherwise the
  product is made), in the PKF and, through KalmanFilterTools' vector form of `Z`, in the linear likelihood;
- `924ab1d`: the solver simulates only the periods of the path that the likelihood reads (one for the inversion filter,
  two for the PKF) once the bound of the third pass shows that the constraint doesn't bind any more.

**The results are bit-identical** at each of the four stages, on the M4 (Julia 1.12.5) and on the 2013 Mac Pro (x86_64,
Julia 1.13): `benchmark/occbin_nkm/check_bits.jl` (7929 lines) and the new
`benchmark/estimation_speed/check_bits_search.jl` (every draw, log posterior and acceptance of seeded chains, every
evaluation and step of newrat and csminwel, the Hessians, the posterior statistics, for NKM with both filters and for
Smets and Wouters (2007): 12232 lines on the M4, 11582 on the Mac Pro, whose searches take other paths), the latter also
identical between 1 and 4 threads.

One evaluation of the objective on NKM (protocol and script of the first section; Apple M4, Julia 1.12.5, 1 Julia thread,
1 BLAS thread; three interleaved rounds by the lead, no other Julia job, 1-minute load 3.3 to 4.0;
`julia_timings_perf4_<commit>_round<k>.csv`):

| Filter | Point | `a762a62`: medians of the 3 rounds | `30ebd47` | `77b3886` | `924ab1d` | Median before → after |
|---|---|---|---|---|---|---|
| PKF | prior mean | 1.695, 1.678, 1.665 ms | 1.288, 1.276, 1.273 | 1.194, 1.214, 1.198 | 1.086, 1.091, 1.089 | 1.678 → 1.089 ms |
| PKF | mode-file point | 1.834, 1.789, 1.793 ms | 1.398, 1.408, 1.393 | 1.303, 1.306, 1.305 | 1.190, 1.199, 1.201 | 1.793 → 1.199 ms |
| IVF | prior mean | 0.914, 0.919, 0.920 ms | 0.691, 0.693, 0.690 | 0.690, 0.697, 0.690 | 0.587, 0.583, 0.586 | 0.919 → 0.586 ms |
| IVF | mode-file point | 0.938, 0.941, 0.945 ms | 0.723, 0.728, 0.720 | 0.725, 0.731, 0.723 | 0.618, 0.612, 0.616 | 0.941 → 0.616 ms |

Allocations per evaluation (`@allocated`): 2.32, 2.39, 1.76, 1.77 MiB before; 0.68, 0.69, 0.60, 0.60 MiB after.
Against MATLAB's medians of the same day in the section above (64.6, 61.7, 99.1 and 99.6 ms, one thread):

| Filter | Point | MATLAB median, 1 thread | Dynare.jl median | MATLAB / Dynare.jl |
|---|---|---|---|---|
| PKF | prior mean | 64.6 ms | 1.089 ms | 59 |
| PKF | mode-file point | 61.7 ms | 1.199 ms | 51 |
| IVF | prior mean | 99.1 ms | 0.586 ms | 169 |
| IVF | mode-file point | 99.6 ms | 0.616 ms | 162 |

**The MCMC of the estimation command** (NKM with the PKF; scripts, settings and protocol of the MCMC section above: 2
chains of 2000 draws, one warm-up excluded, 3 timed runs; load 2.4 to 3.5). MATLAB was timed again the same day, now on
the stock Dynare 7.2 files (`use_stock_dynare72`; `matlab_timings_20261225.csv`):

| Program | Threads | Run 1 | Run 2 | Run 3 | Median | Per draw | MATLAB / Dynare.jl |
|---|---|---|---|---|---|---|---|
| MATLAB R2026a, Dynare 7.2 | `maxNumCompThreads` 10, chains serial | 272.6 s | 263.6 s | 263.2 s | 263.6 s | 65.9 ms | |
| Dynare.jl at `a762a62` | 1 Julia thread, 1 BLAS thread | 7.87 s | 7.46 s | 7.84 s | 7.84 s | 1.96 ms | 34 |
| Dynare.jl at `924ab1d` | 1 Julia thread, 1 BLAS thread | 4.74 s | 4.64 s | 4.91 s | 4.74 s | 1.19 ms | 56 |
| Dynare.jl at `a762a62` | 2 Julia threads (chains in parallel) | 5.45 s | 5.24 s | 5.43 s | 5.43 s | 1.36 ms | (not comparable) |
| Dynare.jl at `924ab1d` | 2 Julia threads (chains in parallel) | 2.96 s | 2.91 s | 3.07 s | 2.96 s | 0.74 ms | (not comparable) |

(`julia_timings_20261225_<commit>_<n>threads.csv`. On 2026-12-20 the same run took 82.9 s in Dynare.jl and 274.7 s in
MATLAB; the files of that day, `julia_timings_1threads.csv`, `julia_timings_2threads.csv` and `matlab_timings.csv`, are
in the repository since this entry.) The like-for-like comparison is the serial one, as before.

**Why several tasks stop helping beyond two** (the agent's finding, from call stacks of 4 tasks; not re-measured by the
lead): the mutex of OpenBLAS's buffer allocator (`blas_memory_alloc`, `blas_memory_free`), taken by every `gemm`, `trsm`
or `getrf` call however small: 1948 of 1959 mutex waits on SW2007 and 2692 of 2694 on NKM with the PKF were there. This
is the cause recorded as "suspected, not verified" in the mode-search section above. newrat adds its serial line
searches (697 of 1160 evaluations on NKM with the PKF), which cap its gain from 4 tasks at about 1.4. Not tested: an
OpenBLAS built with thread-local buffers.

**The mode search and the Hessian on the 2013 Mac Pro** (script and protocol of the mode-search section above:
`time_newrat.jl 1,2,3,4,6,8,12 5`, Julia 1.13.2, one process with 12 Julia threads, BLAS 1 thread, at `924ab1d`; run by
the lead on 2026-12-25 at 18:44, minutes after two test suites had ended there: 1-minute load 3.5 at the start, the
5-minute average still 12; `macpro_julia_timings_12threads_20261225.csv`; the whole script took 492 s, 2135 s on
2026-12-21). Every run is identical to the run with 1 task. MATLAB was not timed again: its figures are those of
2026-12-20 above (R2025b, default threads). The searches of the two programs don't take the same path, and Dynare.jl's
own path has changed since 2026-12-21 (NKM with the PKF: 448 evaluations in 5 iterations, 816 then), so the comparable
figures remain the time per evaluation and the Hessian.

| Model | MATLAB, 12 threads (2026-12-20) | Dynare.jl, 1 task | 2 | 4 | 12 |
|---|---|---|---|---|---|
| NKM, PKF: search | 161.5 s, 510 ev., 317 ms | 2.26 s, 448 ev., 5.04 ms | 1.85 s | 1.79 s, 3.99 ms | 1.77 s |
| NKM, IVF: search | 167.7 s, 327 ev., 513 ms | 0.789 s, 349 ev., 2.26 ms | 0.713 s | 0.708 s, 2.03 ms | 0.717 s |
| SW2007: search | 12.76 s, 896 ev., 14.2 ms | 3.79 s, 864 ev., 4.39 ms | 3.10 s | 3.01 s, 3.49 ms | 3.04 s |
| NKM, PKF: Hessian | 30.16 s | 0.494 s | 0.329 s | 0.277 s | 0.278 s |
| NKM, IVF: Hessian | 48.89 s | 0.222 s | 0.166 s | 0.162 s | 0.171 s |
| SW2007: Hessian | 19.51 s | 6.05 s | 4.35 s | 4.08 s | 4.19 s |

Ratios, MATLAB with its default threads over Dynare.jl (time per evaluation for the search; total time for the Hessian):

| Model | Search, 1 task | Search, 4 tasks | Hessian, 1 task | Hessian, 4 tasks | Hessian, 12 tasks |
|---|---|---|---|---|---|
| NKM, PKF | 63x | 79x | 61x | 109x | 109x |
| NKM, IVF | 227x | 253x | 220x | 302x | 286x |
| SW2007 | 3.2x | 4.1x | 3.2x | 4.8x | 4.7x |

Reading: with the objective this cheap, more than 3 or 4 tasks no longer help the Hessian of the OccBin models either
(on 2026-12-21 it gained up to 12 tasks): each task now spends its time in small BLAS calls that take the allocator's
mutex, and the copies of the context and the scheduling weigh as much as the evaluations. SW2007, whose linear
likelihood this pass changed little, is where it was.

## Linear likelihood: the Kalman filter without the zero columns of T (2026-12-25)

Smets and Wouters (2007), whose time is in KalmanFilterTools' multivariate filter (about 0.98 of the 1.23 ms of an
evaluation on the M4, the first-order solution 0.23 ms). 7 of the 27 columns of `T` are zero: observed variables that
are not lagged. The fork of KalmanFilterTools (branch `lagged-states`, `12491c5`) has an optional keyword
`lagged_states` of `kalman_likelihood`; with it the covariance update `T (P - K'ZP) T' + QQ` and the gain are computed
from the lagged states only (shorter `gemm` and `potrs` calls with the same sums), and the test of the switch to the
steady-state filter computes the whole gain only where the lagged columns pass it. Dynare.jl passes the range of the
lagged states (`followups-2026-12-31`, `7d26747`; before: `0c1042e`, the code of `main` after the fourth pass). The
OccBin filters don't use this code: NKM is unchanged.

**The results are bit-identical** before and after: the new `benchmark/estimation_speed/check_bits_filter.jl` (11887
lines: the log likelihood, the period of the switch, digests of the per-period terms and of the final state mean and
variance, for SW2007 with complete and missing data at 500 points and the fs2000 and trend models of
`test/parity/likelihood_filters`), `check_bits_search.jl` and `check_bits.jl`, on the M4 (Julia 1.12.5; the search bits
also on 4 threads) and on the 2013 Mac Pro under Julia 1.13 and under Julia 1.10 (which ships another OpenBLAS; search
bits for SW2007 there). The package's own tests pass on both machines (new set `lagged_states`, 3617 checks: the old
against the new code path at random state spaces).

SW2007, mode search (newrat, 3 iterations from the initial values) and Hessian (`hessian.m`, 1333 evaluations), script
and protocol of the mode-search sections (`time_newrat.jl ... 5 sw2007`: one warm-up excluded, 5 timed runs, medians),
before and after:

| Machine | Measure | Before, 1 task | After, 1 task | Before, 2 tasks | After, 2 tasks | Before, 4 tasks | After, 4 tasks |
|---|---|---|---|---|---|---|---|
| M4 (Julia 1.12.5, 4 threads; medians of 3 interleaved rounds; load 2.7 to 3.2) | search, 893 ev. | 1.009 s, 1.13 ms/ev. | 0.799 s, 0.895 ms/ev. | 0.721 s | 0.593 s | 0.710 s | 0.631 s |
| M4 | Hessian | 1.633 s | 1.280 s | 0.963 s | 0.797 s | 0.931 s | 0.914 s |
| Mac Pro (Julia 1.13.2, 12 threads; one round each; load 1.0 before, 5.3 after) | search, 864 ev. | 3.910 s, 4.53 ms/ev. | 3.232 s, 3.74 ms/ev. | 3.075 s | 2.646 s | 3.002 s | 2.673 s |
| Mac Pro | Hessian | 6.235 s | 5.217 s | 4.289 s | 3.713 s | 4.039 s | 3.822 s |

(`m4_julia_timings_sw2007_20261225_<before|after>_round<k>.csv`, `macpro_julia_timings_sw2007_20261225_<before|after>.csv`.
With 12 tasks on the Mac Pro: search 3.033 to 2.798 s, Hessian 4.218 to 4.280 s.) One evaluation takes about a fifth
less time on both machines.

Against MATLAB on the Mac Pro (its figures of 2026-12-20: search 12.76 s for 896 evaluations, 14.2 ms per evaluation;
Hessian 19.51 s), MATLAB over Dynare.jl:

| | 1 task | 2 tasks |
|---|---|---|
| Search, time per evaluation | 3.1x before, 3.8x after | 4.0x before, 4.7x after |
| Hessian | 3.1x before, 3.7x after | 4.5x before, 5.3x after |

What is left in an evaluation of SW2007 (the agent's profile on the M4, 0.95 ms): the filter 0.68 ms, nearly all of it
inside BLAS and LAPACK on the smallest operands these formulas allow, and the first-order solution, whose generalized
Schur form (`gges` on a 32 x 32 pencil) takes 161 µs, about 100 µs of it the reordering of the eigenvalues. Changes there
(a smaller pencil, the symmetry of `P`) give other last bits and would have to be accepted at a tolerance.

## Parallel tasks: an OpenBLAS without the allocator's lock (2026-12-26, opt-in)

What stops chains, mode searches and Hessians from scaling beyond two tasks is the mutex of OpenBLAS's buffer allocator
(the section on the fourth optimisation pass). `benchmark/blas/` has an OpenBLAS 0.3.29 built with thread-local buffers
and a patch that removes the locks its allocator still takes, used for the BLAS and OpenBLAS's own LAPACK routines,
with `dgges` from the reference LAPACK 3.12.0 and everything else from Julia's library; it is selected with the
environment variable `DYNARE_BLAS` and is not the default (`benchmark/blas/README.md`: how it is built, what was
checked, the caveats). **The results are bit-identical to those of Julia's library** on the M4 (Julia 1.12.5): the three
bits scripts give the same files (the search bits also on 4 threads) and the full suite passes with it.

The lead's measurement (Apple M4, Julia 1.12.5, a process with 4 Julia threads, BLAS on 1 thread; `time_newrat.jl
1,2,4 5` and the MCMC benchmark with 2 chains on 2 threads; code of `followups-2027-01-01` with the deflated first-order
solver; medians of 3 interleaved rounds, 1-minute load 2.1 to 3.1; `benchmark/blas/m4_*.csv`):

| Model | Measure | Julia's library, 1 / 2 / 4 tasks | With the patched library, 1 / 2 / 4 tasks |
|---|---|---|---|
| NKM, PKF | Hessian | 0.092 / 0.055 / 0.057 s | 0.092 / 0.047 / 0.027 s |
| NKM, PKF | newrat (1160 evaluations) | 1.132 / 1.023 / 0.963 s | 1.137 / 0.917 / 0.843 s |
| NKM, inversion filter | Hessian | 0.054 / 0.032 / 0.033 s | 0.053 / 0.029 / 0.022 s |
| NKM, inversion filter | newrat (304 evaluations) | 0.162 / 0.129 / 0.133 s | 0.162 / 0.126 / 0.121 s |
| SW2007 | Hessian | 1.182 / 0.711 / 0.761 s | 1.178 / 0.617 / 0.362 s |
| SW2007 | newrat (894 evaluations) | 0.741 / 0.532 / 0.550 s | 0.740 / 0.489 / 0.432 s |

MCMC on NKM with the PKF, 2 chains of 2000 draws on 2 threads: 2.94 s with Julia's library, 2.60 s with the patched one.

The agent's wider measurement the same day (4 chains of 400 draws on 1, 2 and 4 tasks, and one evaluation running in
each of 1, 2 and 4 tasks; same machine, the libraries interleaved, load 1.9 to 3.7; not repeated by the lead):

| Model | Library | MCMC, ms per draw, 1 / 2 / 4 tasks | One evaluation in each task, ms, 1 / 2 / 4 tasks |
|---|---|---|---|
| NKM, PKF | Julia's | 1.150 / 0.712 / 0.725 | 1.02 / 1.22 / 2.52 |
| NKM, PKF | patched | 1.088 / 0.628 / 0.395 | 1.02 / 1.06 / 1.22 |
| NKM, inversion filter | Julia's | 0.617 / 0.369 / 0.423 | 0.59 / 0.71 / 1.42 |
| NKM, inversion filter | patched | 0.620 / 0.366 / 0.295 | 0.59 / 0.65 / 0.93 |
| SW2007 | Julia's | 0.902 / 0.574 / 0.644 | 0.96 / 1.21 / 2.71 |
| SW2007 | patched | 0.903 / 0.479 / 0.288 | 0.96 / 1.00 / 1.15 |

With Julia's library an evaluation takes 2.5 to 2.7 times longer when four run at once than alone; with the patched one
1.2 times. Other candidates that the agent measured and that are not kept: `USE_TLS=1` without the patch (the lock is
still taken: little gain); a whole library built with clang, and Apple's Accelerate (both scale, both change the last
digits and fail parity tests); the macOS variable `PTHREAD_MUTEX_USE_ULOCK=1` with the stock library (a small gain).
Not measured: x86_64, Julia 1.10 and 1.13.

## First-order solution: the pencil without the rows of single variables (2026-12-26)

The one speed change that moves results (the user's decision of 2026-12-26: allowed for the first-order solution as long as
every parity test against MATLAB passes at its existing tolerance). LinearRationalExpectations (fork, branch `deflation`,
`8cc14af`) takes the rows of the generalized Schur solver's pencil that involve a single stable state variable out
first, one after the other, and LAPACK's `gges` works on the rest: 23 of 32 rows on Smets and Wouters (2007). Models with
fewer than two such rows keep the whole pencil and their bits: NKM (one row) and fs2000 (none). Ill-conditioned
solutions (norm of `g2` above 200) and clusters of eigenvalues at the stability radius are solved on the whole pencil
too, with its bits, as is anything but a clear success. `LRE_DEFLATION=0` selects the whole pencil always and reproduces
the previous bits files on both machines.

**How far the results move** (the agent's measurements on the M4): decision rules of SW2007 by 1.1e-11 of the largest
coefficient, of 18 other models of the DSGE_mod sweep by less than 1e-11; the gaps to MATLAB stay at rounding. The
SW2007 log likelihood at 501 points: at most 2.8e-11 where its absolute value is below 5000, up to 4.7e-7 at extreme points,
where the likelihood moves as much when the parameters are nudged by a few ulp. Dynare.jl's own free-running searches end
at other points (newrat on SW2007 after 3 iterations: 1543.83 for 1544.98; 894 evaluations for 893).

SW2007, mode search and Hessian (script and protocol of the mode-search sections, `time_newrat.jl`, 5 timed runs, medians),
before (`9f66269`) and after (`b47d53c`):

| Machine | Measure | Before, 1 / 2 / 4 tasks | After, 1 / 2 / 4 tasks |
|---|---|---|---|
| M4 (Julia 1.12.5, 4 threads; medians of 3 interleaved rounds; load 2.3 to 4.0) | search | 0.797 / 0.594 / 0.632 s | 0.745 / 0.533 / 0.556 s |
| M4 | Hessian | 1.286 / 0.807 / 0.922 s | 1.178 / 0.707 / 0.762 s |
| Mac Pro (Julia 1.13.2, 12 threads; one round each; load 2.5 before, 3.7 after) | search | 3.246 / 2.795 / 2.808 s | 3.028 / 2.477 / 2.405 s |
| Mac Pro | Hessian | 5.266 / 3.982 / 4.062 s | 4.818 / 3.512 / 3.229 s |

(`m4_julia_timings_deflation_20261226_<before|after>_round<k>.csv`, `macpro_julia_timings_deflation_20261226_<before|after>.csv`.)
About 7 % off the search and 8 % off the Hessian on one task, on both machines; NKM is unchanged in the same runs (M4:
search 1.137 and 1.133 s, Hessian 0.093 s with the PKF). The first-order solution itself: 206 to 124 µs on the M4 (the
agent's measurement). Against MATLAB on the Mac Pro (its figures of 2026-12-20: 14.2 ms per evaluation of the search, 19.51 s
for the Hessian): the search 4.1x per evaluation on one task (3.8x before) and 5.0x on two; the Hessian 4.0x (3.7x) and 5.6x.

Left in the first-order solution: about 30 of the remaining 88 µs of `gges` on SW2007 are the reordering of the
eigenvalues; reducing it needs PolynomialMatrixEquations or FastLapackInterface, which have no fork.

## Parallel tasks on the Mac Pro: the OpenBLAS without the allocator's lock (2026-12-27, opt-in)

The patched library of the section of 2026-12-26, built on the Mac Pro for the first time (x86_64, with the user's yes):
OpenBLAS 0.3.30, the version of Julia 1.13.2 there (`OPENBLAS_TAG=v0.3.30 benchmark/blas/build_openblas_tls.sh`, 31 minutes
with 8 make jobs; the patch applies unchanged), with `dgges` from LAPACK_jll 3.12.0, selected with `DYNARE_BLAS`.

**Results:** the files of the three bits scripts are the same as with Julia's library (search on 1 and on 4 threads 11,560
lines, objective 7,929, filter 11,887), except the sign bit of the NaN of 183 log likelihoods of the filter file that are
NaN with both (on x86_64 the sign of a NaN depends on the compiler of the library; the scripts print every NaN as one
value since then).

**Timings:** `time_newrat.jl 1,2,4,12 5` in a process with 12 Julia threads, and the MCMC benchmark with 2 chains on 2
threads; medians of 3 interleaved rounds (Julia's library, then the patched one), Dynare.jl `ebee8f2`, load 1.2 to 3.2 from
other work on the machine (higher in the patched rounds).

| Model | Measure | Tasks | Julia's library | With `DYNARE_BLAS` |
|---|---|---|---|---|
| NKM, PKF | Hessian (91 evaluations) | 1 / 2 / 4 / 12 | 0.500 / 0.333 / 0.276 / 0.281 s | 0.519 / 0.276 / 0.153 / 0.068 s |
| NKM, PKF | newrat, 5 iterations (448 evaluations) | 1 / 2 / 4 / 12 | 2.261 / 1.868 / 1.792 / 1.785 s | 2.381 / 1.757 / 1.615 / 1.489 s |
| NKM, PKF | MCMC, 2 chains of 2000 draws | 2 | 15.57 s | 13.25 s |
| NKM, inversion filter | Hessian | 1 / 2 / 4 / 12 | 0.224 / 0.169 / 0.161 / 0.171 s | 0.227 / 0.143 / 0.109 / 0.109 s |
| NKM, inversion filter | newrat, 3 iterations (349 evaluations) | 1 / 2 / 4 / 12 | 0.797 / 0.722 / 0.715 / 0.720 s | 0.813 / 0.697 / 0.660 / 0.653 s |
| SW2007 | Hessian (1333 evaluations) | 1 / 2 / 4 / 12 | 4.612 / 3.341 / 3.173 / 3.377 s | 4.698 / 2.640 / 1.697 / 1.341 s |
| SW2007 | newrat, 3 iterations (864 evaluations) | 1 / 2 / 4 / 12 | 2.853 / 2.383 / 2.325 / 2.373 s | 2.921 / 2.094 / 1.816 / 1.701 s |

(`benchmark/blas/macpro_newrat_<stock|patched>_round<k>.csv`, `macpro_mcmc_2threads_<stock|patched>_round<k>.csv`.)
- With Julia's library nothing is gained beyond 2 to 4 tasks; with the patched one the Hessian keeps scaling: on 12 tasks
  4.1 times faster for NKM with the PKF and 2.5 times for SW2007 than Julia's library at its best.
- On one task the patched library is 2 to 5 % slower here (clang against gcc, and thread-local buffers); on the M4 one
  task was unchanged.
- newrat gains less: its line searches are serial.

Against MATLAB on the Mac Pro (its Hessians of 2026-12-20 with its default threads: 30.16 s NKM with the PKF, 48.89 s with
the inversion filter, 19.51 s SW2007), the Hessian on 12 tasks: 444, 449 and 14.5 times faster with the patched library
(109, 304 and 6.1 times with Julia's library at its best task count).

## The ordinary likelihood after the heteroskedastic filter (2026-12-28)

The port of `heteroskedastic_shocks` and `heteroskedastic_filter` (`src/estimation/heteroskedastic.jl`) passes through the
likelihood and the OccBin filters. Checked on the M4 (Julia 1.12.5, one Julia and one BLAS thread, three agents at work on the
machine) between clean copies of the commit before (`c559ed8`) and of the tree with the change:

- **Results:** the three bit scripts print the same files (`benchmark/occbin_nkm/check_bits.jl` 7929 lines,
  `check_bits_search.jl` 12231, `check_bits_filter.jl` 11887; 0 lines differ).
- **Time of one evaluation of the NKM objective** (`benchmark/occbin_nkm/time_julia.jl`: 5 warm-up calls, 50 timed calls;
  medians of two interleaved rounds, before / after):

| Filter, point | Before | After |
|---|---|---|
| PKF, prior mean | 1.101 / 1.095 ms | 1.092 / 1.093 ms |
| PKF, mode-file point | 1.174 / 1.173 ms | 1.182 / 1.178 ms |
| Inversion filter, prior mean | 0.581 / 0.593 ms | 0.602 / 0.594 ms |
| Inversion filter, mode-file point | 0.613 / 0.610 ms | 0.618 / 0.610 ms |

Unchanged within the spread of the rounds. MATLAB Dynare 7.2 on the same machine (figures of 2026-12-25 above): 64.6 and
61.7 ms for the PKF, 99.1 and 99.6 ms for the inversion filter, so the ratios stay at about 52 to 59 and 160 to 170. The
agent's own measure of allocations on Smets and Wouters: 976 bytes per filter call and 85,952 per likelihood evaluation, before
and after. The heteroskedastic path itself is not timed against MATLAB yet.

## The Mac mini under Julia 1.13.6 against Julia 1.12.5 (2026-12-29)

The Mac mini moved from Julia 1.12.5 (OpenBLAS 0.3.29) to Julia 1.13.6 (OpenBLAS 0.3.30) on 2026-12-29; the figures of the
sections above for that machine are from 1.12.5. One evaluation of the NKM objective under each
(`benchmark/occbin_nkm/time_julia.jl`: 5 warm-up calls, 50 timed calls; the same clean copy of `afca4a6`, each version with its
own resolved Manifest; one Julia thread, one BLAS thread; three interleaved rounds by the lead, no other Julia job, 1-minute
load 3.1 to 4.0), medians of the three rounds:

| Filter, point | Julia 1.12.5 | Julia 1.13.6 |
|---|---|---|
| PKF, prior mean | 1.116, 1.084, 1.102 ms | 1.098, 1.118, 1.095 ms |
| PKF, mode-file point | 1.187, 1.183, 1.185 ms | 1.176, 1.194, 1.174 ms |
| Inversion filter, prior mean | 0.592, 0.586, 0.584 ms | 0.584, 0.587, 0.594 ms |
| Inversion filter, mode-file point | 0.616, 0.615, 0.619 ms | 0.608, 0.603, 0.609 ms |

Unchanged within the spread of the rounds (the inversion filter at the mode-file point 1 to 2 % faster in each round). Against
MATLAB Dynare 7.2 on the same machine (figures of 2026-12-25 above: 64.6 and 61.7 ms for the PKF, 99.1 and 99.6 ms for the
inversion filter) the ratios stay at about 52 to 59 and 160 to 170. Time to the first objective value, with compilation and with
the packages precompiled: 9.7 s in each of two runs under 1.12.5 and 9.7 to 11.1 s in three under 1.13.6.

The values of the objective are not the same bits under the two versions: they differ by 1.1e-12 to 3.0e-12 (for example
-1615.0006469000966 under 1.12.5 and -1615.0006469000978 under 1.13.6, PKF at the prior mean). Julia 1.13 rounds powers with an
integer exponent differently on arm64 (`test/parity/dsge_mod_sweep/README.md`); whether that is the whole cause here was not
traced. Not timed under 1.13.6: the MCMC, the mode search, Smets and Wouters.
