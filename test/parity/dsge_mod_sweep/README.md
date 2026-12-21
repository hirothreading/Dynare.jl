# Decision-rule parity sweep over the DSGE_mod collection (MATLAB Dynare 7.2)

Goal: find bugs of the kind the fs2000 order-2 rule had (2026-12-21: a QuasiTriangular 2x2-block solve, see
`../stoch_simul/README.md`) before users do, by comparing the steady state and the decision rule of every model of
`test/models/DSGE_mod/` (68 published models, Dynare 6 syntax; never edited) with MATLAB Dynare 7.2.

## How it works

1. `make_models.py` (Python 3; uses the Dynare 7.2 preprocessor's macro processor, `DYNARE_REF`) derives a
   reduced copy of each model, mechanically and deterministically (rules in the script's docstring): the macro
   processor expands the file; declarations, parameter assignments, the `model` block, `steady_state_model`,
   `initval`, the stochastic `shocks` blocks, `planner_objective`, `ramsey_model` and `ramsey_constraints` are
   kept up to the first computing command; everything else (inline MATLAB, `verbatim`, estimation, `write_latex_*`,
   plotting, loops, later recalibrations) is dropped. It writes `models/<id>/common.inc`,
   `models/<id>/o<K>.mod` (`steady; stoch_simul(order=K, irf=0, periods=0, nograph, nomoments, noprint);`),
   `models/<id>/reduction.txt` (what was dropped, counted, and why a model is not comparable) and `models.csv`.
   Orders: 1, the order of the file's first `stoch_simul` (2 or 3), and 2 and 3 for every model that is not
   `model(linear)`. `<id>` is the path of the file under `DSGE_mod/` with `/` replaced by `__`.
   Every reduced file passes the Dynare 7.2 preprocessor (checked 2026-12-21, 128 files).
2. `run_matlab.sh` runs `make_fixtures.m` for each comparable model (one MATLAB session per model, in a `mktemp -d`
   folder, a time limit per model, failures logged in `fixtures/run_log.csv` and skipped) and writes
   `fixtures/<id>.csv`: per order the status, `options_.order` after the run, the endogenous names, `order_var`,
   `state_var`, `oo_.dr.ys` and every decision-rule field (`ghx ghu ghxx ghxu ghuu ghs2 ghxxx ghxxu ghxuu ghuuu
   ghxss ghuss`). Fields with more than 2000 entries are stored as a deterministic subsample (every s-th entry in
   column-major order, s = ceil(numel/2000)) plus the sum, the sum of absolute values and the largest absolute value
   over all entries; smaller fields are stored whole. The header records Dynare, MATLAB, the machine and the date
   (`../_common/fx.m`). Settings: `DYNARE_REF`, `MATLAB` (defaults: the M4 Mac mini's), `TIME_LIMIT` (s per model,
   default 1800), `ONLY=id1,id2`. On the Mac Pro:
   `DYNARE_REF=/Applications/Dynare/7.2-x86_64 MATLAB=/Applications/MATLAB_R2025b.app/bin/matlab ./run_matlab.sh`.
3. `test_dsge_mod_sweep.jl` runs each `o<K>.mod` in Dynare.jl and compares (tolerance `1e-9·max(1,|MATLAB|)` per
   entry; sums within `1e-9·(numel + sum|MATLAB|)`). Cases that can't pass yet are in `SW_KNOWN` with the reason
   and are `@test_broken`. `SWEEP_ONLY=id1,id2` restricts the run.

## Not comparable (no `.mod` files; `models.csv`)

- an external `<name>_steadystate.m` (MATLAB code; Dynare.jl doesn't run it): Basu_Bundick_2017, both BP2020_CES,
  Chari_et_al_2007, Gali_2010 and Gali_2010_calib_target, Ghironi_Melitz_2005, both Jermann_Quadrini_2012,
  RBC_baseline_welfare;
- `discretionary_policy` (missing in Dynare.jl): Gali_2008 and Gali_2015 chapter 5 discretion;
- no `varexo` (deterministic models): Solow_SS_transition, Woodford_2003_Chapter_7.

## Results (2026-12-21)

Run on the Apple M4 (Julia 1.12) against the x86_64 fixtures of the Mac Pro (MATLAB R2025b, Dynare 7.2), with
Dynare.jl's committed source at 5ae3d2d plus this branch's `src/stoch_simul.jl` (sparse third derivatives),
KOrderPerturbations from the fork's branch `sweep-fixes` (ecac8d1) and QuasiTriangular 51a57ad:
**97 cases pass, 17 are known failures (`SW_KNOWN`), 2 are not run (`SW_SKIP`)**, 12 are not compared (MATLAB failed or stored no rule).
54 models are compared, 14 are not comparable. Since temporary terms became the default (2026-12-21, see below)
nothing is skipped: on the M4 the test file gives 106 passes and 10 `@test_broken` (`SW_KNOWN`), in 2 min 18 s.

Bugs the sweep found and that are fixed:
- KOrderPerturbations, order 2 (`make_gsk!`): a work vector overflowed with many forward-looking variables
  (BoundsError on Andreasen 2012, 82 of them). Fixed on the fork's branch `sweep-fixes` (472d7de).
- Third derivatives stored dense: `n x nc^3` (12 GB for Andreasen 2012). KOrderPerturbations now takes a sparse
  `f[3]` (f980b2e) and Dynare.jl builds it sparse when the package supports it (`KORDER_SPARSE_F3`); a 2 GB
  guard remains for the dense path.
- KOrderPerturbations sized the second-order arrays of a workspace built for order 3 for order 3 (`nvar*nhrow^3`
  and `nvar^4` entries: 74 GB, lazily zeroed, for Andreasen 2012): sized for order 2 now (ecac8d1; 370 MiB).
- The comparison itself: MATLAB's `options_.order` stays at K when it solves at order 1 (zero Hessian), and
  MATLAB can return without a rule and without an error (`M_.params contains NaN` at order 3): the test uses the
  fields MATLAB stores.

Found, not fixed here (outside `src/stoch_simul*.jl` and the forks):
- **Dynare.jl ignored the exogenous values of `initval`** in `stoch_simul` (the exogenous steady state was set
  to 0): Solow_growth_rate_changes (steady state off by 0.46: MATLAB uses g = 0.02, n = 0.01 from initval),
  Ramsey_Cass_Koopmans and Solow_nonstationary (A = L = 1 in initval: NaN residuals in Dynare.jl), Gali_2015
  chapter 5 commitment ZLB (r_nat = 1 in initval: residual 17). **Fixed 2026-12-21** (the zeroing removed from
  `compute_stoch_simul!`; `test/parity/steady_check`, "Exogenous steady state cases"): the four models pass
  (gaps 1e-15 to 4e-15); the status rows below are those of the first sweep.
- **Dynare.jl ran the preprocessor with `notmpterms`**: the generated derivative code of large models is huge
  (Andreasen 2012: 3 MB for the second derivatives) and takes more than 10 minutes to compile; with temporary terms
  the derivatives are evaluated in 1.5 s and orders 1 and 2 of Andreasen match MATLAB (3.7e-11, 1.7e-10), order 3
  within 5.3e-9 (`SW_KNOWN`: MATLAB on arm64 and x86_64 differ by 2.1e-8 there). **Fixed 2026-12-21**: temporary
  terms are the default (`notmpterms` opts out), and Andreasen at orders 2 and 3 is no longer in `SW_SKIP`.

Known differences at the tolerance's scale (ill-conditioned models; MATLAB on arm64 and on x86_64 differ by as much,
measured by running `make_fixtures.m` on the M4 too): Caldara_et_al_2012 (extreme calibration; Julia 9.1e-9 to
3.0e-8, MATLAB arm64 vs x86_64 7.1e-9 in ghx, 1.1e-8 in ghxx), GarciaCicco_et_al_2010 (1.3e-9 to 1.7e-8; MATLAB
9.9e-9, 1.1e-8), Andreasen_2012 order 3 (5.3e-9; MATLAB 2.1e-8), Kiyotaki_Moore_1997 (near-singular:
cond(f_0 + f_+ g_y) = 7e13, |ghx| 6e7, |ghxx| 3e14; gaps 1.3e-8 at order 1, 1.2 in ghxx; MATLAB arm64 vs x86_64
differ by up to 16 relative at order 3, and MATLAB's own ghxx at order 2 and order 3 differ by 2e-6).

MATLAB failures (not compared): Smets_Wouters_2007 (the DSGE_mod version) at order 1, NaN steady state (parameters
that the original only gets from the `estimated_params` initial values at estimation time); Solow_growth_rate_changes
at orders 2 and 3 ("not implemented for purely backward models"); no rule stored at order 3 for
Born_Pfeifer_2018 welfare, Ramsey_Cass_Koopmans and Solow_nonstationary (`M_.params contains NaN`, parameters set
by inline MATLAB in the originals) and at every order for Gali_2015 chapter 5 discretion ZLB and Stock_SIR_2020.

## Time and memory of orders 2 and 3 (Apple M4, after compilation, median of 5)

`k_order_solution!` alone, with F (the model's derivatives) and the first-order solution given; Andreasen with
temporary terms (the default since 2026-12-21, see above):

| model | n | states | shocks | compact columns | nnz F[3] | order 2 | order 3 (of which the third derivatives of f∘h) | F | KOrderWs |
|---|---|---|---|---|---|---|---|---|---|
| Andreasen_2012 | 134 | 5 | 3 | 224 | 22347 (dense: 11.2 GB) | 7.6 ms, 9.2 MiB allocated | 23.9 ms (19.5 ms), 1.2 MiB | 138 MiB | 370 MiB (74 GB before ecac8d1) |
| Born_Pfeifer_2018 welfare | 44 | 8 | 4 | 65 | 603 | 0.4 ms | 2.9 ms (1.8 ms) | 3.5 MiB | 18 MiB |
| Gali_2008 chapter 5 commitment | 37 | 10 | 2 | 57 | 0 | 0.3 ms | 2.1 ms (0.6 ms) | 2.3 MiB | (316 MiB before ecac8d1) |
| Gali_2015 chapter 3 nonlinear | 29 | 6 | 3 | 43 | 315 | 0.1 ms | 0.9 ms (0.6 ms) | 1.0 MiB | (104 MiB before ecac8d1) |

The solver is not where the time goes: for Andreasen, the derivatives of the model take 0.05 to 0.27 s with
temporary terms and more than 10 minutes of compilation without (Dynare.jl's default); the first `dynare()` run at
order 3 with temporary terms takes 16 s, compilation included. Within order 3, the third derivatives of f∘h
(`make_d3!`, now a sparse product) are 80% of the time. No further optimisation is warranted at these sizes.

## Status of every model

Gaps are the largest relative gap of the case (pass) or what differs (known); "MATLAB stored no rule" and
"MATLAB failed": not compared.

| model | status |
|---|---|
| Aguiar_Gopinath_2007__Aguiar_Gopinath_2007 | o1 pass 6.3e-14; o2 pass 6.7e-13; o3 pass 3.1e-12 |
| Andreasen_2012__Andreasen_2012_rare_disasters | o1 pass 1.1e-11; o2 not run: order-2 derivatives: > 10 min of compilation (notmpterms); o3 not run: order-3 derivatives: > 10 min of compilation (notmpterms). With temporary terms (the default since 2026-12-21): o1 pass 3.7e-11; o2 pass 1.7e-10; o3 known 5.3e-9 (ghxuu, ghxxx) |
| Ascari_Sbordone_2014__Ascari_Sbordone_2014 | o1 pass 5.7e-14; o2 pass 3.8e-13; o3 pass 1.0e-11 |
| Basu_Bundick_2017__Basu_Bundick_2017 | not comparable: external Basu_Bundick_2017_steadystate.m (MATLAB code; Dynare.jl doesn't run it) |
| Born_Pfeifer_2014__Born_Pfeifer_RM_Comment | o1 pass 2.4e-12; o2 pass 1.8e-11; o3 pass 3.9e-11 |
| Born_Pfeifer_2018__Monetary_Policy_IRFs__Born_Pfeifer_2018_MP | o1 pass 1.9e-14 |
| Born_Pfeifer_2018__Welfare__Born_Pfeifer_2018_welfare | o1 pass 2.5e-13; o2 pass 5.7e-12; o3 MATLAB stored no rule |
| Born_Pfeifer_2020__BP2020_CES | not comparable: external BP2020_CES_steadystate.m (MATLAB code; Dynare.jl doesn't run it) |
| Born_Pfeifer_2020__BP2020_order_4__BP2020_CES | not comparable: external BP2020_CES_steadystate.m (MATLAB code; Dynare.jl doesn't run it) |
| Caldara_et_al_2012__Caldara_et_al_2012 | o1 known 9.1e-09 (ghx 9.1e-09); o2 known 1.4e-08 (ghx 9.1e-09; ghxx 1.4e-08; ghxu 1.1e-09; ghuu 1.1e-09); o3 known 3.0e-08 (ghx 1.2e-08; ghu 1.1e-09; ghxx 1.8e-08; ghxu 3.0e-09; ghuu 3.0e-09; gh) |
| Chari_et_al_2007__Chari_et_al_2007 | not comparable: external Chari_et_al_2007_steadystate.m (MATLAB code; Dynare.jl doesn't run it) |
| Collard_2001__Collard_2001_example1 | o1 pass 7.1e-15; o2 pass 2.3e-14; o3 pass 8.7e-14 |
| FV_et_al_2007__FV_et_al_2007_ABCD | o1 pass 0.0e+00; o2 pass 0.0e+00; o3 pass 0.0e+00 |
| FV_et_al_2007__FV_et_al_2007_ABCD_minreal | o1 pass 2.2e-16; o2 pass 2.2e-16; o3 pass 2.2e-16 |
| Faia_2008__Faia_2008 | o1 pass 2.7e-14; o2 pass 1.6e-12; o3 pass 1.1e-10 |
| Gali_2008__Gali_2008_chapter_2 | o1 pass 1.7e-15; o2 pass 2.9e-14; o3 pass 7.0e-14 |
| Gali_2008__Gali_2008_chapter_3 | o1 pass 4.6e-15 |
| Gali_2008__Gali_2008_chapter_4 | o1 pass 4.1e-15 |
| Gali_2008__Gali_2008_chapter_5_commitment | o1 pass 1.9e-12; o2 pass 1.9e-12; o3 pass 1.4e-12 |
| Gali_2008__Gali_2008_chapter_5_discretion | not comparable: discretionary_policy (missing in Dynare.jl) |
| Gali_2010__Gali_2010 | not comparable: external Gali_2010_steadystate.m (MATLAB code; Dynare.jl doesn't run it) |
| Gali_2010__Gali_2010_calib_target | not comparable: external Gali_2010_calib_target_steadystate.m (MATLAB code; Dynare.jl doesn't run it) |
| Gali_2015__Gali_2015_chapter_2 | o1 pass 3.9e-15; o2 pass 3.2e-14; o3 pass 3.0e-13 |
| Gali_2015__Gali_2015_chapter_3 | o1 pass 2.8e-14 |
| Gali_2015__Gali_2015_chapter_3_nonlinear | o1 pass 4.9e-14; o2 pass 2.3e-13; o3 pass 3.7e-11 |
| Gali_2015__Gali_2015_chapter_4 | o1 pass 3.5e-15 |
| Gali_2015__Gali_2015_chapter_5_commitment | o1 pass 1.7e-12 |
| Gali_2015__Gali_2015_chapter_5_commitment_ZLB | o1 known Inf (Dynare.jl error: Impossible to find the steady state (the sum of squar); o2 known Inf (Dynare.jl error: Impossible to find the steady state (the sum of squar); o3 known Inf (Dynare.jl error: Impossible to find the steady state (the sum of squar) |
| Gali_2015__Gali_2015_chapter_5_discretion | not comparable: discretionary_policy (missing in Dynare.jl) |
| Gali_2015__Gali_2015_chapter_5_discretion_ZLB | o1 MATLAB stored no rule; o2 MATLAB stored no rule; o3 MATLAB stored no rule |
| Gali_2015__Gali_2015_chapter_6 | o1 pass 1.9e-14 |
| Gali_2015__Gali_2015_chapter_6_4 | o1 pass 2.7e-10 |
| Gali_2015__Gali_2015_chapter_6_5 | o1 pass 5.9e-14 |
| Gali_2015__Gali_2015_chapter_7 | o1 pass 3.3e-14 |
| Gali_2015__Gali_2015_chapter_8 | o1 pass 6.2e-15 |
| Gali_Monacelli_2005__Gali_Monacelli_2005 | o1 pass 3.3e-15 |
| GarciaCicco_et_al_2010__GarciaCicco_et_al_2010 | o1 known 1.3e-09 (ghx 1.3e-09); o2 known 1.7e-08 (ghx 1.3e-09; ghxx 1.7e-08; ghxu 6.6e-09); o3 known 1.6e-08 (ghx 1.4e-09; ghxx 4.8e-09; ghxu 3.2e-09; ghuu 2.3e-09; ghxxx 4.5e-09; ) |
| Ghironi_Melitz_2005__Ghironi_Melitz_2005 | not comparable: external Ghironi_Melitz_2005_steadystate.m (MATLAB code; Dynare.jl doesn't run it) |
| Guerrieri_Iacoviello_2015__Guerrieri_Iacoviello_2015_nk | o1 pass 1.8e-12; o2 pass 1.7e-11; o3 pass 5.9e-10 |
| Guerrieri_Iacoviello_2015__Guerrieri_Iacoviello_2015_rbc | o1 pass 4.2e-13; o2 pass 3.1e-12; o3 pass 6.8e-12 |
| HP_filter_missing_data__HP_filter_missing_data | o1 pass 0.0e+00 |
| Hansen_1985__Hansen_1985 | o1 pass 1.1e-14; o2 pass 5.3e-14; o3 pass 1.2e-13 |
| Ireland_2004__Ireland_2004 | o1 pass 1.1e-14 |
| Jermann_1998__Jermann_1998 | o1 pass 1.6e-11; o2 pass 7.5e-11; o3 pass 6.4e-10 |
| Jermann_Quadrini_2012__Jermann_Quadrini_2012_NK__Jermann_Quadrini_2012_NK | not comparable: external Jermann_Quadrini_2012_NK_steadystate.m (MATLAB code; Dynare.jl doesn't run it) |
| Jermann_Quadrini_2012__Jermann_Quadrini_2012_RBC__Jermann_Quadrini_2012_RBC | not comparable: external Jermann_Quadrini_2012_RBC_steadystate.m (MATLAB code; Dynare.jl doesn't run it) |
| Kiyotaki_Moore_1997__Kiyotaki_Moore_1997 | o1 known 1.3e-08 (ghx 1.3e-08; ghu 3.5e-09); o2 known 1.2e+00 (ghx 1.3e-08; ghu 3.5e-09; ghxx 1.2e+00; ghxu 5.9e-04; ghuu 4.8e-06; gh); o3 known 1.7e+06 (ghx 2.3e-08; ghu 4.2e-09; ghxx 3.9e-01; ghxu 1.2e-03; ghuu 6.4e-06; gh) |
| McCandless_2008__McCandless_2008_Chapter_13 | o1 pass 6.9e-14; o2 pass 1.6e-12; o3 pass 9.9e-12 |
| McCandless_2008__McCandless_2008_Chapter_9 | o1 pass 1.1e-13; o2 pass 3.9e-13; o3 pass 4.4e-13 |
| NK_linear_forward_guidance__NK_linear_forward_guidance | o1 pass 2.8e-14 |
| RBC_IRF_matching__RBC_IRF_matching | o1 pass 9.2e-15; o2 pass 2.9e-14; o3 pass 1.6e-13 |
| RBC_baseline__RBC_baseline | o1 pass 2.8e-14; o2 pass 9.0e-14; o3 pass 9.1e-13 |
| RBC_baseline__RBC_baseline_first_diff_bayesian | o1 pass 7.2e-15; o2 pass 2.6e-14; o3 pass 5.2e-14 |
| RBC_baseline_welfare__RBC_baseline_welfare | not comparable: external RBC_baseline_welfare_steadystate.m (MATLAB code; Dynare.jl doesn't run it) |
| RBC_capitalstock_shock__RBC_capitalstock_shock | o1 pass 1.8e-13; o2 pass 3.7e-13; o3 pass 9.9e-13 |
| RBC_news_shock_model__RBC_news_shock_model | o1 pass 1.3e-14; o2 pass 4.6e-14; o3 pass 1.4e-13 |
| RBC_state_dependent_GIRF__RBC_state_dependent_GIRF | o1 pass 4.2e-14; o2 pass 8.6e-14; o3 pass 2.8e-13 |
| Ramsey_Cass_Koopmans__Ramsey_Cass_Koopmans | o1 known Inf (Dynare.jl error: Impossible to find the steady state (the sum of squar); o2 known Inf (Dynare.jl error: Impossible to find the steady state (the sum of squar); o3 MATLAB stored no rule |
| SGU_2003__SGU_2003 | o1 pass 4.9e-14; o2 pass 8.0e-14; o3 pass 1.3e-13 |
| SGU_2004__SGU_2004 | o1 pass 6.4e-16; o2 pass 1.9e-15; o3 pass 3.1e-15 |
| Sims_2012__Sims_2012_RBC | o1 pass 4.7e-15; o2 pass 1.1e-14; o3 pass 2.1e-14 |
| Smets_Wouters_2007__Smets_Wouters_2007 | o1 MATLAB failed (The steady state has NaNs or Inf.) |
| Smets_Wouters_2007__Smets_Wouters_2007_45 | o1 pass 1.2e-13 |
| Solow_model__Solow_SS_transition | not comparable: no varexo (no stoch_simul possible) |
| Solow_model__Solow_growth_rate_changes | o1 known 4.9e-01 (ys 4.6e-01; ghx 1.5e-01; ghu 4.9e-01); o2 MATLAB failed (2nd and 3rd order approximation not implemented for purely backward model); o3 MATLAB failed (2nd and 3rd order approximation not implemented for purely backward model) |
| Solow_model__Solow_nonstationary | o1 known Inf (Dynare.jl error: Impossible to find the steady state (the sum of squar); o2 known Inf (Dynare.jl error: Impossible to find the steady state (the sum of squar); o3 MATLAB stored no rule |
| Stock_SIR_2020__Stock_SIR_2020 | o1 MATLAB stored no rule; o2 MATLAB stored no rule; o3 MATLAB stored no rule |
| Woodford_2003__Woodford_2003_Chapter_7 | not comparable: no varexo (no stoch_simul possible) |
