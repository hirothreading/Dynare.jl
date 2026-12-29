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
54 models are compared, 14 are not comparable.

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
- **Dynare.jl runs the preprocessor with `notmpterms`**: the generated derivative code of large models is huge
  (Andreasen 2012: 3 MB for the second derivatives) and takes more than 10 minutes to compile; with temporary terms
  (`dynare(..., "usetmpterms")`) the derivatives are evaluated in 1.5 s and orders 1 and 2 of Andreasen match MATLAB
  (3.7e-11, 1.7e-10), order 3 within 5.3e-9 (`SWEEP_ARGS=usetmpterms SWEEP_RUN_SKIPPED=1`).

Known differences at the tolerance's scale (ill-conditioned models; MATLAB on arm64 and on x86_64 differ by as much,
measured by running `make_fixtures.m` on the M4 too): Caldara_et_al_2012 (extreme calibration; Julia 9.1e-9 to
3.0e-8, MATLAB arm64 vs x86_64 7.1e-9 in ghx, 1.1e-8 in ghxx), GarciaCicco_et_al_2010 at order 3 (MATLAB
arm64 vs x86_64 9.9e-9 in ghx, 1.1e-8 in ghxx; Julia 5.5e-8 in ghxxu since LinearRationalExpectations 0.5.10-DEV builds
the QZ pencil in MATLAB's layout, 1.6e-8 before: a worsening; the MATLAB platforms' difference in ghxxu is not
reported; orders 1 and 2, 1.3e-9 and 1.7e-8 before, pass with the new layout: 4.6e-11 and 7.1e-10), Andreasen_2012 order 3 (5.3e-9; MATLAB 2.1e-8), Kiyotaki_Moore_1997 (near-singular:
cond(f_0 + f_+ g_y) = 7e13, |ghx| 6e7, |ghxx| 3e14; gaps 1.3e-8 at order 1, 1.2 in ghxx; MATLAB arm64 vs x86_64
differ by up to 16 relative at order 3, and MATLAB's own ghxx at order 2 and order 3 differ by 2e-6).

MATLAB failures (not compared): Smets_Wouters_2007 (the DSGE_mod version) at order 1, NaN steady state (parameters
that the original only gets from the `estimated_params` initial values at estimation time); Solow_growth_rate_changes
at orders 2 and 3 ("not implemented for purely backward models"); no rule stored at order 3 for
Born_Pfeifer_2018 welfare, Ramsey_Cass_Koopmans and Solow_nonstationary (`M_.params contains NaN`, parameters set
by inline MATLAB in the originals) and at every order for Gali_2015 chapter 5 discretion ZLB and Stock_SIR_2020.

## Measured noise of the ill-conditioned cases (2026-12-22)

Measured on the Mac Pro on 2026-12-22 (MATLAB R2025b, `fixtures/noise/`). Inside MATLAB's measured noise and
listed in `SW_ILL_CONDITIONED`: Kiyotaki_Moore_1997 at orders 1 and 2, Guerrieri_Iacoviello_2015_nk at order 3
(Andreasen_2012 at order 3 is listed but not run). Outside it, not listed and `@test_broken` as before:
Caldara_et_al_2012 at every order (orders 1 and 2 just inside with Julia 1.13 on the Mac Pro, outside with
Julia 1.12 on the M4), GarciaCicco_et_al_2010 and Kiyotaki_Moore_1997 at order 3.

The cases of `SW_ILL_CONDITIONED` in `test_dsge_mod_sweep.jl` are compared
with the measured-noise criterion decided by the user (`../measured_noise.jl`): entry by entry,
`|Julia - MATLAB| <= 10 move + the plain bound`, where `move` is the largest change of MATLAB's value over 4
solves (`resol`, the call of `stoch_simul.m`) with every entry of `M_.params` multiplied by `1 + 1e-13 s`,
`s = ±1` from a fixed seed. `make_noise.m` measures it for one model and `run_matlab_noise.sh` runs it for the
listed models, writing `fixtures/noise/<id>.csv`; it must run on the machine of the fixtures (the Mac Pro:
`./run_matlab_noise.sh` with its defaults), because the base solve has to reproduce `fixtures/<id>.csv` bit for
bit. A case whose base does not reproduce is not measured (its row `noise_status` says why) and keeps its
present mark; so does a case without a noise file. **Order 3 (decided 2026-12-22):** MATLAB's order-3 solution
does not repeat itself bit for bit (below), so when an order-3 base does not reproduce but every lower-order case of
the same model reproduced the fixture bit for bit in the same session (the same platform), the base of the move is
the committed fixture value: `move` = max over the 4 perturbed runs of `|value - fixture value|`, and MATLAB's
run-to-run spread counts as part of its noise (`noise_status` `ok_fixture_base`; the test applies the same
criterion and says "base = fixture" in its audit lines). For the audit only, the rows `values_repeat`,
`summary_repeat` and `ys,repeat` give the largest `|value - fixture value|` over 4 unperturbed re-solves (the
test prints the largest, it doesn't use them). Orders 1 and 2 never use the fixture as base.

Found while writing the script (M4, MATLAB R2026a, Dynare 7.2-arm64): **MATLAB's order-3 solution does not repeat
itself bit for bit.** The same `resol` call at the same parameters, in the same session, gives decision rules that
differ by up to 8.2e-8 (Caldara, absolute, in ghxxx), 3.7e-9 (GarciaCicco), 3.2e-9 (Andreasen) and 1.5e-11
(Guerrieri-Iacoviello); Kiyotaki-Moore repeats exactly; orders 1 and 2 repeat exactly for all five models. One
`k_order_perturbation` thread (`options_.threads.k_order_perturbation = 1`, default 2.5 on the M4) and
`maxNumCompThreads(1)` don't make it repeat (Caldara, second and third solve against the first: 4.0e-7 and
3.2e-7 with one solver thread, 3.9e-7 and 2.6e-8 with `maxNumCompThreads(1)` as well). So a committed
order-3 fixture is one draw of a non-repeatable computation and the noise script cannot reproduce its base:
hence the fixture base above. Tried on the M4 with fixtures
written there by `make_fixtures.m` (scratch, not committed) for Caldara and Guerrieri-Iacoviello: in a fresh session
orders 1 and 2 reproduce the fixture bit for bit and are measured; order 3 reproduces neither the fixture (Caldara up
to 3.7e-8 in ghxxx, Guerrieri-Iacoviello 1.7e-13 already in ghxx) nor its own first solve; with the fixture base it
is measured (`ok_fixture_base`) in both models.

A dry run on the M4 (`DRYRUN=1`, moves measured against arm64 MATLAB, not fixtures) gives, as ratio of the largest
`10 move` to the plain bound: Caldara order 1 2.9 and order 2 7.5 (listable), order 3 0.49 (not listable);
Kiyotaki-Moore up to 1e10 at order 2 and 1e16 at order 3; GarciaCicco order 3 120, Andreasen order 3 210,
Guerrieri-Iacoviello order 3 240 (in ghxxx, the field of its Julia 1.10 gap).

**Julia 1.13 on the Apple M4 (2026-12-29).** Under Julia 1.13.6 on the M4 (with or without bounds checking), Garcia-Cicco at order 3
is 1.6e-8 from the fixture (ghx 1.4e-9; ghxx 4.8e-9; ghxu 3.3e-9; ghuu 2.3e-9; ghxxx 4.6e-9; ghxxu 1.2e-8; ghxuu 1.0e-8; ghuuu 1.6e-8;
ghxss 1.4e-9), where Julia 1.12.5 on the same machine gives 1.3e-10 (with or without bounds checking) and the Mac Pro under Julia 1.13.2
and 1.10 5.1e-11; orders 1 and 2 pass there (1.3e-11, 2.0e-10). Against the measured noise of `fixtures/noise/` the case may not be
listed (10 times MATLAB's move is below the plain bound for every field: `ghx` moves by 1.3e-11) and it would fail the criterion in
`ghx`, `ghxx`, `ghxu`, `ghuu`, `ghxxx`, `ghxxu`, `ghxuu`, `ghuuu` and `ghxss`. So it is `@test_broken` on that set-up only
(`SW_KNOWN`, arm64 and Julia 1.13 or later): a genuine open item.

Where it is born (an agent's diagnosis of 2026-12-29 on the M4, stage by stage, each version fed the other's intermediate objects; the
lead checked the power, the rest is the agent's):

- *The trigger is Julia's `^` with an integer exponent, not OpenBLAS.* For `x = 0.060262352155237717`, `x^(-3)` is
  4569.4272042679158 under Julia 1.12.5 (correctly rounded, equal to libm's `pow`) and 4569.4272042679149 under 1.13.6 on arm64 (0.7 ulp
  off; Base's `pow_body` compiles to a multiplication and an addition there instead of one fused operation). It enters
  `get_power_deriv` in the second equation. Parameters and steady state are equal bit for bit; 2 of the 1062 entries of the Jacobian
  differ, by 1 and 2 ulp; 4 of 157 second derivatives by 2.5e-16 relative; the third derivatives are equal. Of 2000 points tried per
  integer exponent (-3, -5, -6, -7, 5, 6, 7), none is misrounded under 1.12.5 and about a quarter are under 1.13.6; non-integer exponents are equal.
- *The QZ iteration amplifies it.* Fed the same Jacobian, LAPACK (`dgges` of OpenBLAS 0.3.29 and 0.3.30) gives the same bits under the
  two versions, and each version fed the other's Jacobian gives the other's `ghx` to 1.6e-15. Replayed call by call, the error
  against the exact rule (256 bits) is 8.2e-13 after `dggbal`, the QR and `dgghrd` for both Jacobians, and after `dhgeqz` 1.4e-9 for
  1.12.5's Jacobian and 7.5e-12 for 1.13.6's; the reordering (`dtgsen`) changes nothing. The pencil has entries up to 9.1e3 beside
  rows of size 1. Of 1000 random changes of ±1 ulp of each pencil, about 900 end at 1.4e-9 and the rest below 1e-10, nothing between:
  two outcomes, both with residuals of 1e-15 of the pencil.
- *Julia 1.13.6's result is the accurate one.* Its `ghx` is 7.5e-12 from the exact solution; Julia 1.12.5's and the MATLAB fixture's
  are 1.4e-9 from it and 4.7e-13 from each other, so they share the same outcome of the QZ. The exact first order fails the test with
  nearly the same gaps as 1.13.6 (`ghx` 1.4e-9, `ghxx` 4.8e-9, `ghxxu` 1.2e-8, `ghuuu` 1.6e-8). The higher orders inherit it: 1.13.6 fed
  1.12.5's first order is within 1.3e-10 of the fixture in every field.
- *What could be done, none done:* (1) scale the rows of the pencil by powers of two before the QZ in
  `KOrderPerturbations.korder_first_order` (prototype: at most 8.9e-12 from the exact rule over 400 perturbations, one outcome): more
  accurate and independent of the Julia version, but 1.4e-9 from MATLAB on every set-up, and not the MEX's algorithm; (2) a correctly
  rounded power in `get_power_deriv` (libm's `pow`): MATLAB's outcome again under 1.13.6, as long as the last bits fall on MATLAB's side
  (about 1 perturbation in 10 doesn't), not tried on other models or timed. Not checked: MATLAB's own Jacobian and QZ (that the fixture
  has the same outcome is inferred from its `ghx`), x86_64.

## Where the gaps of Caldara, Garcia-Cicco and Kiyotaki-Moore are born (2026-12-23)

Measured on the Apple M4 (MATLAB R2026a, Dynare 7.2-arm64, Julia 1.12) with the scripts of `diagnose/`
(README there), by feeding MATLAB's intermediate objects (dumped with `%.17g`) to Dynare.jl stage by stage
and by computing the exact solution for MATLAB's Jacobian (Newton on the matrix quadratic equation in 256-bit
arithmetic; converged to a residual of 1e-66 or less, on the stable solvent).

- **Order 3: an algorithm difference, fixed.** At order 3 (and with `k_order_solver`) MATLAB's decision rule,
  `ghx` and `ghu` included, comes from the `k_order_perturbation` MEX, which solves the first order with its
  own algorithm (Dynare++ `FirstOrder::solve`: the static variables stay in the QZ pencil), not with
  `dyn_first_order_solver.m`'s (static variables removed by a QR first, as LinearRationalExpectations does).
  A port of it (`KOrderPerturbations.korder_first_order`, in the fork since 2026-12-23; `src/korder_first_order.jl` before, which is now the adapter that calls it) gives the MEX's `ghx` to 7.5e-14 (Caldara), 1.4e-12
  (Garcia-Cicco) and 3.8e-11 (Kiyotaki-Moore). Fed MATLAB's order-3 first order, KOrderPerturbations gives
  MATLAB's order-3 fields to 9.4e-14 (Caldara: the gap was inherited from the first order) and 9.5e-10
  (Garcia-Cicco, `ghxxx`; 5.5e-8 before: mostly inherited). The rest of Garcia-Cicco's is born in the order-3
  step: MATLAB's second and third derivatives (equal to Julia's to 6.2e-16) fed as well leave it at 9.5e-10,
  100 times MATLAB's call-to-call spread (8.6e-12); not localised further (`diagnose/ho3.jl`). Over all entries
  Julia is 1.0e-9 from M4 MATLAB in `ghxxx`; the sweep's 1.3e-10 is on the fixture's subsample. With the port, Caldara and Garcia-Cicco pass at order 3 against the x86_64
  fixtures (7.6e-13 and 1.3e-10); Kiyotaki-Moore's `ghx`, `ghu` pass there, its higher-order fields don't
  (with MATLAB's own first order fed in, `ghxx` is still 5.5e-2 from MATLAB's: the model is near singular, and
  MATLAB's own `ghxx` at orders 2 and 3 differ by 0.49). The MEX's first order repeats bit for bit; its
  higher orders vary by 1e-13 to 9e-12 relative from call to call.
- **Caldara at orders 1 and 2: rounding, not fixable against MATLAB.** The steady state differs by 6.4e-15
  relative (`s = V^(1-gamma)`, `gamma = 40`); MATLAB's Jacobian fed to Dynare.jl leaves the gap at 1.2e-8. The
  QZ is not where it is born: MATLAB's pencil fed to Julia's QZ and post-QZ steps gives MATLAB's `gx`, `hx` to
  1.3e-14 (the dynamic pencil is well scaled, 1-norms 6.5 and 2.7). It is born in the static-elimination QR:
  the row of the `s` equation has entries of 1.3e8, and the QR mixes it into the dynamic rows, which differ
  between MATLAB and Julia by 1.2e-8 (`eps` x 1.3e8 = 2.9e-8; forming Q explicitly as MATLAB does gives 1.4e-8).
  The problem is well conditioned (componentwise bound 5.6e-14), and every solver is off by the QR's
  rounding: against the exact solution, MATLAB's `ghx` is off by 5.2e-9 on arm64 and 1.9e-9 on x86_64,
  Julia's by 1.1e-8 (6.4e-9 from MATLAB's Jacobian), the MEX's by 1.8e-9. A gap below 1e-9 would need MATLAB's
  rounding bit for bit. (Equilibrating the rows by powers of two before the solve gives the exact solution to
  2.5e-13, but still 5e-9 from MATLAB's: not done.) Order 2 is inherited: fed MATLAB's first order,
  KOrderPerturbations gives MATLAB's `dyn_second_order_solver.m` result to 3.4e-14.
- **Garcia-Cicco at orders 1 and 2** (passing): MATLAB's own `ghx` moves by 9.7e-9 between its order-1 and
  order-2 runs on the M4, because the generated `dynamic_g1` of the two files differs in the last bit of 7
  entries (presumably other temporary terms; not checked); of the size of the measured move of `ghx` at order 1
  (largest 1.9e-8, Mac Pro, `fixtures/noise/`).

## Time and memory of orders 2 and 3 (Apple M4, after compilation, median of 5)

`k_order_solution!` alone, with F (the model's derivatives) and the first-order solution given; Andreasen with
temporary terms (`usetmpterms`, see above):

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
| Andreasen_2012__Andreasen_2012_rare_disasters | o1 pass 1.1e-11; o2 not run: order-2 derivatives: > 10 min of compilation (notmpterms); o3 not run: order-3 derivatives: > 10 min of compilation (notmpterms) |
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
| GarciaCicco_et_al_2010__GarciaCicco_et_al_2010 | o1 pass 4.6e-11; o2 pass 7.1e-10; o3 known 5.5e-08 (ghx 1.2e-09; ghxx 1.3e-08; ghxu 5.2e-09; ghuu 2.0e-09; ghxxx 3.9e-09; ghxxu 5.5e-08; ghxuu 9.0e-09; ghuuu 1.5e-08; ghxss 1.5e-09; ghuss 1.2e-09) (LinearRationalExpectations 0.5.10-DEV) |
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
