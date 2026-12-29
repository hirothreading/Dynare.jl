# The posterior analyses of the estimation command at order 2 and 3 (posterior_analysis.jl at order 1). Ported from Dynare 7.2 (Dynare Team, GPL-3+): the parts for order > 1 of
# matlab/estimation/PosteriorIRF_core1.m, matlab/moments/compute_moments_varendo.m, matlab/estimation/posterior_analysis.m and dsge_simulated_theoretical_covariance.m.

"""
    posterior_solver(context, sample::NonlinearSample, varobs; variance = false) -> solve

`solve(θ)` gives the decision rule of the order of the estimation at the parameter draw `θ`, or `nothing` if the model can't be solved there (MATLAB's
compute_decision_rules.m with `options_.order`). The nonlinear filter doesn't run.
"""
function posterior_solver(context::Context, sample::NonlinearSample, varobs; variance::Bool = false)
    ssws = SSWs(context, sample.data, varobs)
    order = sample.options.order
    start = mode_search_steady_state_start(context)
    results = context.results.model_results[1]
    return function (θ)
        # outside the try: a ModelFunctionsError is not a failure of the model at θ
        ensure_model_functions!(context)
        reset_steady_state_start!(context, start)
        try
            set_estimated_parameters!(context, collect(Float64, θ))
            compute_steady_state!(context)
            # as in nonlinear_reduced_form (nonlinear_filters/likelihood.jl)
            retry_with_matlab_qz_criterium(context, with_fields(ssws.stoch_simul_options; order = order)) do options
                with_model_path(context) do
                    compute_stoch_simul!(context, ssws.dynamicws, ssws.cssws, context.work.params, options; variance_decomposition = false)
                end
            end
            matlab_blanchard_kahn_holds(context) || occbin_check_unit_roots(context)
        catch e
            e isa Union{ModelFunctionsError, InterruptException} && rethrow()
            @debug e
            return nothing
        end
        return StochSimulDecisionRule(context.models[1], results.solution_derivatives, order, Vector{Float64}(results.trends.endogenous_steady_state))
    end
end

"""
    posterior_theoretical_moments(context, draws, sample::NonlinearSample, varobs; variables, pruning = false, ar = 5,
                                  contemporaneous_correlation = false, conf_sig = 0.9, display = true, ...)

The posterior theoretical moments at order 2 and 3 (matlab/moments/compute_moments_varendo.m and matlab/estimation/dsge_simulated_theoretical_covariance.m, Dynare
7.2). With `pruning`: the covariances and autocorrelations of the pruned state space ([`pruned_state_space_system`](@ref)) at each parameter draw, and the correlations with
`contemporaneous_correlation`. As in MATLAB: no variance decomposition and no conditional one at these orders (a message), the covariances are those of the
variables without the measurement errors, a unit root is an error, and without `pruning` there are no moments: a message, and `nothing` is returned.
"""
function posterior_theoretical_moments(context::Context, draws::AbstractMatrix, sample::NonlinearSample, varobs;
                                       variables::Vector{String}, ar::Integer = 5, conditional_variance_decomposition::Vector{Int} = Int[],
                                       contemporaneous_correlation::Bool = false, nodecomposition::Bool = false,
                                       conf_sig::Real = 0.9, display::Bool = true, pruning::Bool = false)
    if !pruning
        println("Estimation::compute_moments_varendo: theoretical moments at order>1 require pruning. Skipping computations.")
        return nothing
    end
    model = context.models[1]
    endo = String.(get_endogenous(context.symboltable))
    ivar = [let k = findfirst(==(v), endo); k === nothing ? error("estimation: $v is not an endogenous variable") : k end
            for v in variables]
    nvar = length(ivar)
    B = size(draws, 1)
    cov = zeros(nvar, nvar, B)
    corr = zeros(nvar, nvar, ar, B)
    # select_qz_criterium_value.m: unit roots are allowed with nonlinear_filter_initialization = 3 only
    qz_criterium = sample.options.initialization == 3 ? 1 + 1e-6 : 1 - 1e-6
    solve = posterior_solver(context, sample, varobs)
    for b in 1:B
        dr = solve(view(draws, b, :))
        dr === nothing && posterior_unsolvable("compute_moments_varendo")
        pss = pruned_state_space_system(dr, model.Sigma_e, dr.inv_order_var[ivar], Int(ar); qz_criterium = qz_criterium)
        cov[:, :, b] = pss.Var_y
        corr[:, :, :, b] = pss.Corr_yi
    end
    println("Estimation::compute_moments_varendo: (conditional) variance decomposition only available at order=1. Skipping computations")
    display && println("Posterior theoretical moments: $B parameter draws")
    return PosteriorTheoreticalMomentsResults(
        copy(variables), String.(get_exogenous(context.symboltable)), posterior_moments_array(cov, conf_sig),
        contemporaneous_correlation ? posterior_moments_array(contemporaneous_correlations(cov), conf_sig) : nothing,
        ar > 0 ? posterior_moments_array(corr, conf_sig) : nothing, nothing, nothing, Int[], Matrix{Float64}(draws))
end
