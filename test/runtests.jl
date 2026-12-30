using Pardiso
using Dynare
using Pardiso
using PATHSolver
using Test

# CSV.write fails with AxisArrays
#include("test_initialization.jl")
#include("test_nonlinear_initialization.jl")
include("test_steadystate.jl")
include("test_scenario.jl")
include("test_deterministic_trends.jl")
include("test_detrend_data.jl")
include("test_model_functions_guard.jl")
include("test_preprocessor.jl")
include("parity/fs2000_likelihood/test_fs2000_likelihood.jl")
include("parity/likelihood_filters/test_likelihood_filters.jl")
include("parity/occbin_solver/test_occbin_solver.jl")
include("parity/occbin_graph/test_occbin_graph.jl")
include("parity/occbin_nkm/test_occbin_pkf.jl")
include("parity/occbin_nkm/test_occbin_estimation.jl")
include("parity/newrat/test_newrat.jl")
include("parity/newrat/test_newrat_parallel.jl")
include("parity/newrat_sw2007/test_newrat_sw2007.jl")
include("parity/mcmc/test_mcmc.jl")
include("parity/mcmc_options/test_mcmc_options.jl")
include("parity/mcmc_options/test_mcmc_options_sw2007.jl")
include("parity/mcmc_diagnostics/test_mcmc_diagnostics.jl")
include("parity/posterior_graphs/test_posterior_graphs.jl")
include("parity/posterior_graphs2/test_posterior_graphs2.jl")
include("parity/local_fixes/test_local_fixes.jl")
include("parity/occbin_smoother_plots/test_occbin_smoother_plots.jl")
include("parity/shock_decomposition_graphs/test_shock_decomposition_graphs.jl")
include("parity/hessian/test_hessian.jl")
include("parity/occbin_ivf/test_occbin_ivf.jl")
include("parity/occbin_pkf_me/test_occbin_pkf_me.jl")
include("parity/occbin_pkf_missing/test_occbin_pkf_missing.jl")
include("parity/occbin_nkm/test_occbin_smoother.jl")
include("parity/occbin_pkf_me/test_occbin_smoother_me.jl")
include("parity/occbin_pkf_missing/test_occbin_smoother_missing.jl")
include("parity/occbin_pkf_tails/test_occbin_pkf_tails.jl")
include("parity/occbin_nkm/test_occbin_tools.jl")
include("parity/occbin_nkm/test_occbin_smoother_mcmc.jl")
include("parity/occbin_forecast_mcmc/test_occbin_forecast_mcmc.jl")
include("parity/occbin_nkm/test_nkm_full.jl")
include("parity/occbin_filter_options/test_occbin_filter_options.jl")
include("parity/occbin_filter_options/test_occbin_filter_leftovers.jl")
include("parity/occbin_filter_options/test_occbin_filter_forward.jl")
include("parity/occbin_filter_options/test_occbin_fixed_n1.jl")
include("parity/occbin_filter_options/test_occbin_mcmc_initial.jl")
include("parity/occbin_filter_estimation/test_occbin_filter_estimation.jl")
include("parity/lik_init45/test_lik_init45.jl")
include("parity/lik_init45/test_lik_init45_calib.jl")
include("parity/mode_file/test_mode_file.jl")
include("parity/mode_file/test_mode_file_sw2007.jl")
include("test_estimation_options.jl")
include("test_blas_library.jl")
include("test_parallel_unit_root.jl")
include("parity/ramsey_steady/test_ramsey_steady.jl")
include("parity/planner_objective/test_planner_objective.jl")
include("parity/discretionary_policy/test_discretionary_policy.jl")
include("parity/osr/test_osr.jl")
include("parity/simplex/test_simplex.jl")
include("parity/solvopt/test_solvopt.jl")
include("parity/solvopt_gradient/test_solvopt_gradient.jl")
include("parity/simulated_annealing/test_simulated_annealing.jl")
include("parity/cmaes/test_cmaes.jl")
include("parity/cmaes_commands/test_cmaes_commands.jl")
include("parity/ramsey_constraints/test_ramsey_constraints.jl")
include("parity/no_lags/test_no_lags.jl")
include("parity/model_comparison/test_model_comparison.jl")
include("parity/bvar/test_bvar.jl")
include("parity/latex/test_latex.jl")
include("parity/small_commands2/test_small_commands2.jl")
include("parity/model_info/test_model_info.jl")
include("parity/heteroskedastic/test_heteroskedastic.jl")
include("parity/params_derivs/test_params_derivs.jl")
include("parity/slice_sampler/test_slice_sampler.jl")
include("parity/smc_samplers/test_smc_samplers.jl")
include("parity/slice_sampler/test_slice_diagnostics.jl")
include("parity/data_command/test_data_command.jl")
include("parity/data_command/test_data_command_calib_smoother.jl")
include("parity/init2shocks/test_init2shocks.jl")
include("parity/controlled_paths/test_controlled_paths.jl")
include("parity/shock_paths/test_shock_paths.jl")
include("parity/irf_matching/test_irf_matching.jl")
include("parity/gmm_smm/test_gmm_smm.jl")
include("parity/mom_analytic/test_mom_analytic.jl")
include("parity/mom_analytic23/test_mom_analytic23.jl")
include("parity/identification/test_identification.jl")
include("parity/identification_strength/test_identification_strength.jl")
include("parity/gsa_sobol/test_gsa_sobol.jl")
include("parity/gsa_stability/test_gsa_stability.jl")
include("parity/gsa_mappings/test_gsa_mappings.jl")
include("parity/params_derivs_order23/test_params_derivs_order23.jl")
include("parity/identification_order23/test_identification_order23.jl")
include("parity/analytic_derivation/test_analytic_derivation.jl")
include("parity/dsge_var/test_dsge_var.jl")
include("test_datafile.jl")
include("parity/smoother/test_smoother.jl")
include("parity/sw2007/test_sw2007.jl")
include("parity/sw2007/test_sw2007_options.jl")
include("parity/sw2007_coverage/test_sw2007_coverage.jl")
include("parity/sw2007_coverage/test_sw2007_commands.jl")
include("parity/priors_shocks/test_priors_shocks.jl")
include("parity/prior_bounds/test_prior_bounds.jl")
include("parity/prior_bounds/test_prior_trunc.jl")
include("parity/prior_bounds/test_declared_moments.jl")
include("parity/noprint/test_noprint.jl")
include("parity/shocks_overwrite/test_shocks_overwrite.jl")
include("parity/covariance_checks/test_covariance_checks.jl")
include("parity/covariance_checks/test_smoother_indefinite.jl")
include("parity/covariance_checks/test_smoother_diffuse.jl")
include("parity/initial_estimation_checks/test_initial_estimation_checks.jl")
include("parity/initial_estimation_checks/test_indefinite_diffuse.jl")
include("parity/estimation_options2/test_estimation_options2.jl")
include("parity/estimation_options3/test_estimation_options3.jl")
include("parity/estimation_options4/test_estimation_options4.jl")
include("parity/particle_filters/test_particle_filters.jl")
include("parity/online_filter/test_online_filter.jl")
include("parity/posterior_order23/test_posterior_order23.jl")
include("parity/csminwel/test_csminwel.jl")
include("parity/stoch_simul/test_stoch_simul.jl")
include("parity/dsge_mod_sweep/test_dsge_mod_sweep.jl")
include("parity/steady_check/test_steady_check.jl")
include("parity/qz_criterium/test_qz_criterium.jl")
include("parity/rank_condition/test_rank_condition.jl")
include("parity/unit_root_moments/test_unit_root_moments.jl")
include("parity/complex_fallback/test_complex_fallback.jl")
include("parity/resid/test_resid.jl")
include("parity/perfect_foresight/test_perfect_foresight.jl")
include("parity/calib_smoother/test_calib_smoother.jl")
include("parity/shock_decomposition/test_shock_decomposition.jl")
include("parity/small_commands/test_small_commands.jl")
include("parity/forecast/test_forecast.jl")
include("parity/varexo_det_order2/test_varexo_det_order2.jl")
include("parity/conditional_forecast/test_conditional_forecast.jl")
include("parity/estimation_side_effects/test_estimation_side_effects.jl")
include("parity/trend_models/test_trend_models.jl")
context = @dynare "models/example1/example1.mod" "stoponerror"
irfs = irf()
# example1.mod sets corr(e, u) = 1, so Sigma_e is singular. MATLAB Dynare 7.2 (stoch_simul.m)
# takes the lower Cholesky factor of Sigma_e + 1e-14 I and skips a shock whose diagonal entry is
# at most 5e-7: here cs(2,2) = 1.4e-7, and oo_.irfs holds responses to e only (checked by running
# this file in MATLAB Dynare 7.2, 2026-12-20). Before the stoch_simul port Dynare.jl gave u an IRF.
@test length(irfs) == 1
irfs_e = irf(:e)
@test size(irfs_e) == (40, 6)
@test !haskey(context.results.model_results[1].irfs, :u)
irfs_e_y = irf(:e, :y)
#@test Dynare.periods(irfs_e) ==
#      range(Dynare.UndatedDate(1), stop = Dynare.UndatedDate(40), step = Dynare.Undated(1))
#@test Dynare.dataframe(irfs_e_y) ==
#      Dynare.dataframe(context.results.model_results[1].irfs[:e])[!, [:y]]
#irfs_u_b = irf(:u, :b)
#@test Dynare.dataframe(irfs_u_b) ==
#      Dynare.dataframe(context.results.model_results[1].irfs[:u])[!, [:b]]
#irfs_u_b = irf("u", "b")
#@test Dynare.dataframe(irfs_u_b) ==
#      Dynare.dataframe(context.results.model_results[1].irfs[:u])[!, [:b]]
@dynare "models/example2/example2.mod" "stoponerror"
# CSV.write fails with AxisArrays
#@dynare "models/example3/example3.mod" "stoponerror"
@dynare "models/example3ss/example3ss.mod" "stoponerror"
@dynare "models/example3ss/example3ss_analytical.mod" "stoponerror"
@dynare "models/example3ss/example3ss_partial.mod" "stoponerror"
@dynare "models/example3report/example3report.mod" "stoponerror"
@dynare "models/cgg/cgg_ramsey.mod" "stoponerror"
#@dynare "models/stochastic_trend_drift/trend1.mod" "stoponerror"

context = @dynare "models/example1pf/example1pf" "stoponerror"
sim = Dynare.simulation()
@test length(sim) == 1
@test size(sim[1].data) == (102, 8)
@test Dynare.AxisArrayTables.AxisArrays.axes(getfield(sim[1].data, :data), 1).val ==
      range(Dynare.Undated(0), stop = Dynare.Undated(101), step = Dynare.Undated(1))
sim_a = Dynare.simulation(:a)
@test sim_a ==
      context.results.model_results[1].simulations[1].data.a[2:end-1]
sim_a = Dynare.simulation("a")
@test sim_a ==
      context.results.model_results[1].simulations[1].data.a[2:end-1]
trends = context.results.model_results[1].trends
@test Dynare.simulation(1, lastperiod=101)[101, :] ≈ transpose(vcat(trends.endogenous_steady_state, trends.exogenous_steady_state))

include("parity/preprocessor_binary.jl")   # PP_72, PP_JULIA_SYNTAX
context = @dynare "models/example1pf/example1pf_endval" "stoponerror"
if !PP_JULIA_SYNTAX
    # initval after endval: syntax of DynarePreprocessor_jll only (commit e4ba4611 of its tag
    # julia-7.0.0); the Dynare 7.2 preprocessor (DYNARE_PREPROCESSOR) rejects it
    @test_broken context isa Dynare.Context
else
    @test Dynare.simulation(1)[300, 1:6] ≈ transpose(context.results.model_results[1].trends.endogenous_terminal_steady_state)
end
context = @dynare "models/initialization/neoclassical1" "stoponerror"
context = @dynare "models/initialization/neoclassical5" "stoponerror"
using PATHSolver
# `lmmcp` is MATLAB's LMMCP solver since 2026-12-27 (src/perfectforesight/lmmcp.jl): it stops within 1e-8 of a bound, so
# investment is not exactly 0 in the periods of the constraint (-7.5e-9 at most, MATLAB Dynare 7.2's values to 1e-15, checked by a
# MATLAB run; the parity tests of lmmcp are in parity/perfect_foresight and parity/ramsey_constraints). The check that the
# investment is exactly at its bound holds for PATH, which `lmmcp` used to be: the same model with solve_algo = 11.
context = @dynare "models/irreversible/irbc2a" "stoponerror"
@test Dynare.deterministic_simulation(context).status
context = @dynare "models/irreversible/irbc2a_path" "stoponerror"
@test all(Matrix(simulation("i"))[10:50] .≈ 0)

# Last, because it fails (BASELINE.md, Error A: the preprocessor does not accept its native
# statement) and a failing include ends the run: placed before the model runs above, it kept them
# from running at all.
include("test_sparsegrids.jl")
