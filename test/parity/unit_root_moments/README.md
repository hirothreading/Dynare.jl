# Theoretical moments of models with a unit root

MATLAB Dynare 7.2's `th_autocovariances.m` solves the Lyapunov equation of the states with
`lyapunov_symm.m` (Bartels-Stewart on the real Schur form, `method = 0`). Its unit roots are the
eigenvalues of modulus above `2 - qz_criterium` (`qz_criterium` defaults to `1 + 1e-6` in `stoch_simul`,
so the radius is `1 - 1e-6`): the Schur form is ordered with them first, the equation is solved on the
trailing stationary block only, and the solution `U2*X22*U2'` is finite. A variable is nonstationary when
it loads on a Schur vector of a unit root, `abs(ghx*u) >= options_.schur_vec_tol` (1e-11): its mean,
variance, correlations and autocorrelations are NaN, and its row of the variance decomposition is NaN
(with two or more shocks); every other variable has finite moments. The conditional variance
decomposition is computed for every variable (finite horizons). With `hp_filter` or `bandpass_filter`
there is no unit-root test: every variable gets filtered moments (the gain is 0 at frequency 0). With
`pruning` at order 2 or 3, `pruned_state_space_system.m` raises an error on a unit root. A 1 x 1
transition matrix takes the scalar branch `b/(1 - a^2)`, without unit-root test: a random walk gives Inf.
`lyapunov_symm` is called with `method = []`, so the `lyapunov` options of `estimation` (`lyapunov_fp`,
`lyapunov_db`, `lyapunov_srs`) don't reach `stoch_simul`'s moments (checked: `lyapunov_fp_gap` of
`ur_mcc` is 0); `lyapunov_complex_threshold` (1e-15) and `schur_vec_tol` (1e-11) enter but are not
options of `stoch_simul`.

Dynare.jl (before 2026-12-23) set the rows and columns of the nonstationary states to NaN in the
solution of the Lyapunov equation (LinearRationalExpectations' `extended_lyapd!`), so every moment was NaN
(found on McCandless (2008) ch. 9, `test/parity/shocks_overwrite`). It now uses
`LinearRationalExpectations.lyapunov_symm!`, a port of `lyapunov_symm.m`, and MATLAB's test of the
nonstationary variables.

| case | model | MATLAB 7.2 |
| --- | --- | --- |
| `ur_mcc` | McCandless (2008) ch. 9 (`ur_mcc_model.inc`: lines 1-113 of the DSGE_mod file, unchanged), both shocks, order 1, `ar = 3`, conditional variance decomposition at 1, 4, 10 | `m`, `p` nonstationary |
| `ur_mcc_o2` | the same at order 2 | the order-2 mean solves `(I - ghx(states, :)) \ Ex` with a singular (upper-triangular) matrix: "Matrix is singular to working precision", mean NaN or -Inf for every variable; the other moments as at order 1. Since the first-order solver takes the rows of the pencil with one variable out first (2026-12-26) Dynare.jl's means are NaN or an infinity for every variable too, and the check counts any two values that are not finite as equal (the sign of the infinity of `k` and `y` depends on the sign of a rounding residue: `Inf` on the M4, MATLAB's `-Inf` under Julia 1.13 on the Mac Pro). Before, and with `LRE_DEFLATION=0`, the means of the stationary variables were finite (a `@test_broken`). |
| `ur_mcc_prune` | order 2, `pruning` | error "pruned_state_space_system: the pruned state space currently does not support unit roots at higher order." |
| `ur_mcc_hp`, `ur_mcc_bp` | `hp_filter = 1600`, `bandpass_filter = [6 32]` | every variable has filtered moments |
| `ur_mcc_sub` | only `m p` requested, `noprint` | every moment NaN, conditional variance decomposition finite |
| `ur_mcc_sub_print` | the same, printed | error "Unrecognized function or variable 'ME_present'." (a bug of `disp_th_moments.m`: `ME_present` is set only when a requested variable is stationary and read to print the conditional variance decomposition); Dynare.jl gives the moments of `ur_mcc_sub` |
| `ur_mcc_mix` | `y m c g p` requested | rows in the order of the list |
| `ur_coint` | `ur_small.inc`: random walk `x`, AR(1) `z`, `y = x + z`, `dy = y - y(-1)` (stationary: cointegration), forward-looking `w` | `x`, `y` nonstationary |
| `ur_neg` | the same with a root at -1 | `x`, `y`, `dy` nonstationary |
| `ur_edge_in`, `ur_edge_out` | root `1 - 7.5e-7`, `1 - 2e-6` | a unit root (above `1 - 1e-6`), stationary |
| `ur_qz_in`, `ur_qz_out` | `qz_criterium = 1.001`, root 0.9995, 0.9985 | a unit root (above 0.999), stationary |
| `ur_two` | two random walks, a stationary combination `c12` of nonstationary variables, a stationary difference | two unit roots |
| `ur_i2` | an I(2) variable (Jordan block of the root 1: computed eigenvalues `1 +- 1e-8`) | two unit roots |
| `ur_cplx` | a complex pair on the unit circle, `exp(+-i pi/3)` (a 2 x 2 block of the Schur form) | two unit roots |
| `ur_scalar` | one state, a random walk | scalar branch: variances Inf, no unit root |
| `ur_sgu2003` | Schmitt-Grohe and Uribe (2003) model 5 (lines 1-396 of `test/models/DSGE_mod/SGU_2003/SGU_2003.mod`, unchanged, then `steady`, the shocks and one `stoch_simul`) | debt has a random walk |

Fixtures: `fixtures.csv`, written by `make_fixtures.m` (run through `run_matlab.sh`, about two minutes with
MATLAB's start-up) with MATLAB R2026a and Dynare 7.2 (arm64) on the M4 Mac mini, 2026-12-23: whether
`stoch_simul` runs, its error, the last warning, `ghx`, `ghu`, the input and output of `lyapunov_symm`
(`A`, `B*Sigma_e*B'`, `x`, `u*u'`, the number of unit roots), at order 2 the right-hand side `Ex` and the
solution of `(eye - ghx(states, :)) \ Ex` (`ex_rhs`, `ex_sol`, `ex_warning`), and `oo_.mean`, `var`,
`contemporaneous_correlation`, `autocorr`, `variance_decomposition`, `conditional_variance_decomposition`.
No OccBin and no MCMC: the locally patched files of the install are not reached. R2026a may crash at exit
after `make_fixtures done` (CLAUDE.md section 6): the fixtures are complete when that line is in the log.

Tolerance of `test_unit_root_moments.jl`: `|Julia - MATLAB| <= 1e-9 max(1, |MATLAB|)` for every number,
NaN matching NaN and an infinity the infinity of the same sign. The Lyapunov solver is also checked on
MATLAB's own `A` and `B` (`x` and the projector `u*u'`, which doesn't depend on the signs of the Schur
vectors), and `Dynare.matlab_mldivide` on MATLAB's singular `(eye - ghx(states, :))` and `Ex`. The
zero-variance variable `r` of `ur_sgu2003` (autocorrelations and conditional variance decomposition: MATLAB's
rounding residue over 0 against Dynare.jl's 0/0) is reported apart and `@test_broken`.
