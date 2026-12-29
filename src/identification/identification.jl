# The command identification: which parameters the observed variables can identify, at one point of the parameter space, for the model
# solved at order 1, 2 or 3.
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/+identification/run.m, analysis.m, get_jacobians.m,
# get_minimal_state_representation.m, numerical_objective.m (jacobians.jl), checks.m, checks_via_subsets.m, bruteforce.m, cosn.m, vnorm.m
# (checks.jl) and display.m (display.jl), and the part of matlab/+pruned_SS/pruned_state_space_system.m for order 1. The derivatives of the
# solution are those of params_derivs (src/params_derivs.jl), at orders 2 and 3 of higher_order_params_derivs (src/params_derivs_order23.jl), and those of the
# pruned state space of pruned_state_space_derivatives (src/pruned_state_space_derivs.jl).
#
# The identification strength: strength.jl; the Monte Carlo sample of parameters: sample.jl; the figures: graphs.jl.

include("graphs.jl")
include("options.jl")
include("jacobians.jl")
include("checks.jl")
include("strength.jl")
include("display.jl")

# whether the steady_state_model block changes parameters, or some are NaN (dynare_estimation_init.m): evaluated with the studied parameters (all
# of them without estimated_params) 1 % away. The changed parameters and those that are NaN
function steady_state_changes(context::Context, params::Vector{Float64}, start::Vector{Float64})
    p = context.work.params
    saved = copy(p)
    copyto!(p, params)
    reset_steady_state_start!(context, start)
    try
        compute_steady_state!(context)
    catch e
        e isa InterruptException && rethrow()
    end
    after = copy(p)
    copyto!(p, saved)
    reset_steady_state_start!(context, start)
    missing_values = findall(isnan, after)
    changed = [i for i in eachindex(after) if !isnan(after[i]) && after[i] != params[i]]
    return changed, missing_values
end

# the values of the parameters at the point, their label (MATLAB's `parameters`) and what is printed
function identification_point(context::Context, p::IdentificationParameters, parameter_set::String, x0::Vector{Float64}, bayesian::Bool)
    if isempty(p.perm)
        Σ = context.models[1].Sigma_e
        return [sqrt.(diag(Σ)); context.work.params], "Current_params", "Testing all current stderr and model parameter values"
    end
    bayesian || return x0, "ML_Starting_value", "Testing ML Starting value"
    texts = Dict("calibration" => "calibration", "posterior_mode" => "posterior mode", "posterior_mean" => "posterior mean",
                 "posterior_median" => "posterior median", "prior_mode" => "prior mode", "prior_mean" => "prior mean")
    haskey(texts, parameter_set) ||
        error("identification: The option parameter_set has to be equal to: 'calibration', 'posterior_mode', 'posterior_mean', 'posterior_median', " *
              "'prior_mode' or 'prior_mean'.")
    x = parameter_set == "calibration" ? calibrated_estimated_parameters(context) :
                                         Float64.(smoother_parameter_values(context, parameter_set, "identification"))
    return x[p.perm], parameter_set, "Testing " * texts[parameter_set]
end

# check_prior_bounds.m at the initial values
function check_identification_start(context::Context, p::IdentificationParameters, x0::Vector{Float64}, prior_trunc::Float64, bayesian::Bool)
    ep = context.work.estimated_parameters
    lb, ub = irf_matching_bounds(ep, prior_trunc, bayesian)
    out = findall(k -> !(lb[p.perm[k]] <= x0[k] <= ub[p.perm[k]]), eachindex(x0))
    isempty(out) || error("identification: Initial value(s) of $(join(p.names[out], ", ")) are outside parameter bounds. Potentially, you should set prior_trunc = 0.")
    if bayesian
        zero_ig1 = findall(k -> x0[k] == 0 && prior_hyperparameters(ep, p.perm[k])[1] == 4, eachindex(x0))
        isempty(zero_ig1) ||
            error("identification: Initial value(s) of $(join(p.names[zero_ig1], ", ")) is zero. This is not allowed when using an inverse gamma prior.")
    end
    return nothing
end

"""
    identification!(context, field; draws = IdentificationDraws()) -> IdentificationResults

The command `identification` at order 1, 2 or 3 (`order`): at one point of the parameter space (`parameter_set`; the starting values when `estimated_params` has no priors; the current values of
all the standard errors and parameters without `estimated_params`), then with `prior_mc > 1` for a sample of parameters from the priors (or with `prior_range` uniform
between their bounds). It prints MATLAB's report, draws the figures and stores the results ([`identification_results`](@ref)); the model, its parameters and its
solution are not changed. `draws`: the random numbers ([`IdentificationDraws`](@ref)). Ported from matlab/+identification/run.m and analysis.m (Dynare 7.2).

At orders 2 and 3 the moments and the spectrum are those of the pruned state space (Mutschler, 2015), the reduced form and the dynamic model have the terms of the higher orders, the minimal
system is that of order 1 with the mean of the order, and the strength comes from simulated moments. A model whose second derivatives are zero is analysed at order 1, with a message
(MATLAB stops there: pydynare's DYNARE_BUGS.md, #979).

Not available, with an error: `gsa_sample_file`, `load_ident_files`, `ramsey_policy` and `discretionary_policy`.

Where the model has no solution at the point, up to 50 points are drawn from the priors, as in MATLAB. Differences from MATLAB:
- the derivatives of a minimal system smaller than the solution: [`minimal_state_space`](@ref); `checks_via_subsets` with the default `tol_rank`:
  [`identification_checks_via_subsets`](@ref);
- the strength: [`identification_strength`](@ref), [`asymptotic_information`](@ref), [`simulated_moment_uncertainty`](@ref); the sample: [`identification_sample`](@ref).
"""
function identification!(context0::Context, field::AbstractDict; draws::IdentificationDraws = IdentificationDraws())
    o = identification_options(get(field, "options", Dict{String, Any}()))
    isempty(context0.work.observed_variables) && error("identification: VAROBS statement is missing!")
    (is_discretionary_policy(context0) || context0.modfileinfo.has_ramsey_model) &&
        error("identification: discretionary_policy and ramsey_policy are not supported by Dynare.jl yet")
    isempty(context0.work.occbin.constraints) || error("identification: not compatible with occbin_constraints")
    g = persistent_graph_options(context0)
    o.nograph |= g.nograph
    o.nodisplay |= g.nodisplay
    o.graph_format === nothing && (o.graph_format = g.graph_format)
    o.prior_trunc === nothing && (o.prior_trunc = current_prior_trunc(context0))
    if isodd(o.grid_nbr)
        o.grid_nbr += 1
        println("IDENTIFICATION: 'grid_nbr' needs to be even, hence it is reset to $(o.grid_nbr)")
    end
    # identification strength and advanced need both the reduced form and the moments (MATLAB: computed whatever the options say)
    (!o.no_identification_strength || o.advanced) && (o.no_identification_reducedform = o.no_identification_moments = false)
    ensure_model_functions!(context0)
    if o.order > 1
        for k in 2:o.order
            isfile(joinpath(context0.modfileinfo.modfilepath, "model", "julia", "SparseDynamicG$(k)!.jl")) ||
                error("identification: order = $(o.order) needs the derivatives of order $k of the model, which the preprocessor didn't write (it writes them up to the largest " *
                      "order of the .mod file's commands)")
        end
        if hessian_eq_zero(context0.models[1])
            @warn "identification: using order = 1 because Hessian is equal to zero"
            o.order = 1
        else
            o.analytic_derivation = false
        end
    end
    if o.diffuse_filter || o.lik_init == 3
        o.lik_init = 3
        o.analytic_derivation = false
    end

    context = deepcopy(context0)
    p = identification_parameters(context, o.TeX)
    n = length(p)
    n == 0 && error("identification: there is no parameter to study")
    ep = context.work.estimated_parameters
    bayesian = !isempty(p.perm) && !any(d -> d isa NoPrior, ep.prior)
    bayesian || isempty(p.perm) || all(d -> d isa NoPrior, ep.prior) ||
        error("Estimation must be either fully ML or fully Bayesian. Maybe you forgot to specify a prior distribution.")
    if o.prior_mc > 1 && !bayesian
        @warn "identification: prior_mc needs priors in an estimated_params block: only the point is analysed, as in MATLAB Dynare."
        o.prior_mc = 1
    end
    options = StochSimulOptions(Dict{String, Any}("order" => o.order, "qz_criterium" => o.lik_init == 1 ? 1 - 1e-6 : 1 + 1e-6))

    # dynare_estimation_init.m: the starting values, the derivation mode and the steady state there
    x0 = Float64[]
    start_params = copy(context.work.params)
    if !isempty(p.perm)
        x0 = [ismissing(v) ? NaN : Float64(v) for v in ep.initialvalue]
        bayesian && (x0 = [isnan(v) ? μ : v for (v, μ) in zip(x0, declared_prior_means(ep))])
        any(isnan, x0) && error("ML estimation requires all estimated parameters to be initialized, either in an estimated_params or estimated_params_init-block ")
        x0 = x0[p.perm]
        check_identification_start(context, p, x0, o.prior_trunc, bayesian)
        start_params[p.parameters] = x0[shocks_nbr(p)+1:end]
    end
    start = mode_search_steady_state_start(context)
    mode = something(o.analytic_derivation_mode, 0)
    if !isempty(p.parameters)
        moved = copy(start_params)
        moved[isempty(p.perm) ? eachindex(moved) : p.parameters] .*= 1.01
        changed, missing_values = steady_state_changes(context, moved, start)
        if !isempty(changed) || !isempty(missing_values)
            names = get_parameter(context.symboltable)
            if o.analytic_derivation
                println()
                # in a column of their common width, as MATLAB's char
                list(k) = foreach(s -> println(rpad(s, maximum(length, names[k]))), names[k])
                isempty(missing_values) || (println("After computing the steadystate, the following parameters are still NaN: "); list(missing_values))
                isempty(changed) || (println("The steadystate file changed the values for the following parameters: "); list(changed))
                println("The derivatives of Jacobian and steady-state will be computed numerically")
                println("(re-set options_.analytic_derivation_mode= -2)")
                o.analytic_derivation_mode === nothing && (mode = -2)
            end
            mode >= 0 && !isempty(changed) &&
                @warn "identification: analytic_derivation_mode = $mode takes the parameters that the steady_state_model block sets " *
                      "($(join(names[changed], ", "))) as constant, as MATLAB Dynare: the results may be wrong. analytic_derivation_mode = -2 doesn't."
        end
    end
    o.analytic_derivation_mode = mode
    identification_start_steady_state!(context, start_params, start)
    start = mode_search_steady_state_start(context)

    println("\n======== Identification Analysis ========")
    o.order > 1 && println("Based on Pruned State Space System (order=$(o.order))")
    println()
    if n < 2
        o.advanced = false
        println("There is only one parameter to study for identitification. The advanced option is re-set to 0.")
    end
    o.max_dim_cova_group = min(something(o.max_dim_cova_group, 2), n - 1)
    # MATLAB fails with one parameter (4 at most, and less than the number of parameters: 0)
    o.max_dim_subsets_groups = something(o.max_dim_subsets_groups, max(1, min(4, n - 1)))

    params, label, text = identification_point(context, p, o.parameter_set, x0, bayesian)
    println(text)
    setup = IdentificationSetup(context, p, o, options, start, bayesian, draws, IdentificationRows())
    results = identification_analysis(setup, params, label)
    if results isa Tuple
        failure = "The model does not solve for $label (info = $(results[1]): $(irf_matching_error_message(results[1])))"
        bayesian || error("identification: $failure")
        println("-----------\n$failure\n-----------\nTry sampling up to 50 parameter sets from the prior.")
        label = "Random_prior_params"
        for _ in 1:50
            params = prior_parameters(setup)
            results = identification_analysis(setup, params, label)
            results isa Tuple || break
        end
        results isa Tuple &&
            error("identification: $failure\nIdentification stopped:\nThe model did not solve for any of 50 attempts of random samples from the prior")
        print("Found a random draw from the priors that solves the model:\n", dyntable_text("Feasible draw", ["Name", "Value"], p.names, reshape(params, :, 1),
              maximum(length, p.names) + 2, 10, 6), "Identification now continues for this draw.")
    end
    display_identification(stdout, results)
    show_figures!(context, results.figures, results, o)
    if o.prior_mc > 1
        println("\nMonte Carlo Testing")
        results.sample = identification_sample(setup)
        report_sample!(setup, results)
    end
    println("\n==== Identification analysis completed ====\n")
    push!(get!(() -> IdentificationResults[], context0.workspaces, :identification), results)
    return results
end

# the steady state at the starting values, from which the solutions at the point start (dynare_estimation_init.m)
function identification_start_steady_state!(context::Context, params::Vector{Float64}, start::Vector{Float64})
    p = context.work.params
    saved = copy(p)
    copyto!(p, params)
    reset_steady_state_start!(context, start)
    try
        compute_steady_state!(context)
    catch e
        e isa InterruptException && rethrow()
        error("identification: the steady state at the initial parameters cannot be computed ($(first(sprint(showerror, e), 300)))")
    finally
        copyto!(p, saved)
    end
    return nothing
end

# the parameters, set in the context; the solution there
function set_identification_parameters!(context::Context, p::IdentificationParameters, x::AbstractVector{Float64})
    if isempty(p.perm)
        Σ, C = context.models[1].Sigma_e, context.work.Correlation_matrix
        σ = x[1:length(p.stderr)]
        if [sqrt(Σ[i, i]) for i in axes(Σ, 1)] != σ
            Σ .= Diagonal(abs.(σ))*C*Diagonal(abs.(σ))
        end
        context.work.params[p.parameters] = x[length(p.stderr)+1:end]
    else
        set_estimated_parameters!(context, x[invperm(p.perm)])
        # M_.Correlation_matrix (set_all_parameters.m), which the derivatives of Sigma_e use
        C = context.work.Correlation_matrix
        for (k, (i, j)) in enumerate(p.corr)
            C[i, j] = C[j, i] = x[length(p.stderr)+k]
        end
    end
    return nothing
end

function identification_solution!(context::Context, ws, css_ws, options::StochSimulOptions, start::Vector{Float64})
    results = context.results.model_results[1]
    reset_steady_state_start!(context, start)
    context.modfileinfo.has_endval && (results.trends.endogenous_terminal_steady_state = copy(start))
    compute_stoch_simul!(context, ws, css_ws, context.work.params, options; variance_decomposition = false)
    G = options.order == 1 ? [results.linearrationalexpectations.g1] : results.solution_derivatives
    return StochSimulDecisionRule(context.models[1], G, options.order, copy(results.trends.endogenous_steady_state))
end

nonzero_rows(X::AbstractMatrix{Float64}, tol::Float64) = findall(r -> maximum(abs, r; init = 0.0) > tol, eachrow(X))
# (a NaN counts as above for a dense matrix; the derivatives in a sparse one are finite)
nonzero_rows(X::SparseMatrixCSC{Float64, Int}, tol::Float64) = sort!(unique(i for (i, v) in zip(rowvals(X), nonzeros(X)) if abs(v) > tol))
row_norms(X::AbstractMatrix{Float64}) = Float64[maximum(abs, r; init = 0.0) for r in eachrow(X)]

"""
    IdentificationRows

What the analysis of the point fixes for the draws of the sample (the persistent variables of analysis.m): the rows of the Jacobians of the moments, the reduced form
and the dynamic model that are used, the number of lags `nlags` (0 before the point) and whether the moments and the spectrum could be used.
"""
Base.@kwdef mutable struct IdentificationRows
    moments::Vector{Int} = Int[]
    reducedform::Vector{Int} = Int[]
    dynamic::Vector{Int} = Int[]
    nlags::Int = 0
    moments_failed::Bool = false
    spectrum_failed::Bool = false
end

# what does not change from one point to the next
struct IdentificationSetup
    context::Context
    p::IdentificationParameters
    o::IdentificationOptions
    options::StochSimulOptions
    start::Vector{Float64}
    bayesian::Bool
    draws::IdentificationDraws
    rows::IdentificationRows
end

"""
    identification_analysis(setup, params, label; init = true, o = setup.o) -> IdentificationResults, or (info, penalty) where the model has no solution

The analysis at the values `params` of the parameters. With `init = false`, for a draw of the sample: no strength, no order conditions, and the rows of the Jacobians that the
analysis of the point has chosen. Ported from matlab/+identification/analysis.m (Dynare 7.2). The matrices that a condition rules out (a unit root, too few moments, more
shocks than observed variables) leave their criterion empty, with MATLAB's messages.
"""
function identification_analysis(setup::IdentificationSetup, params::Vector{Float64}, label::String; init::Bool = true, o::IdentificationOptions = setup.o)
    (; context, p, options, start, rows) = setup
    n = length(p)
    ws, css_ws = StochSimulWs(context, 1).dynamicws, ComputeStochSimulWs(context)
    set_identification_parameters!(context, p, params)
    dr = try
        identification_solution!(context, ws, css_ws, options, start)
    catch e
        info = osr_failure(e, context, options)
        info === nothing && rethrow()
        return Tuple(info)
    end
    J = identification_jacobians(context, p, params, dr, o, options, start; nlags = init ? o.ar : rows.nlags)
    failed = Dict(:strength => false, :reducedform => false, :moments => !init && rows.moments_failed, :minimal => J.dMINIMAL === nothing,
                  :spectrum => !init && rows.spectrum_failed)
    nlags = o.ar
    moments, dmoments = J.MOMENTS, J.dMOMENTS
    if init && !o.no_identification_moments
        if any(isnan, moments)
            error(o.lik_init == 3 && o.diffuse_filter ?
                  "There are NaN's in the theoretical moments. Make sure that for non-stationary models stationary transformations of non-stationary observables " *
                  "are used for checking identification. [TIP: use first differences]." :
                  "There are NaN's in the theoretical moments. Please check whether your model has units roots, and you forgot to set diffuse_filter=1.")
        end
        any(isnan, dmoments) && error("There are NaN in the dMOMENTS matrix.")
    end
    if init && !o.no_identification_spectrum && any(isnan, J.dSPECTRUM)
        print("WARNING: There are NaN in the dSPECTRUM matrix. Note that identification based on spectrum does not support non-stationary models (yet).\n",
              "         Skip identification analysis based on spectrum.\n")
        failed[:spectrum] = true
    end
    if !o.no_identification_minimal && J.dMINIMAL !== nothing && any(isnan, J.dMINIMAL)
        print("WARNING: There are NaN in the dMINIMAL matrix. Note that identification based on minimal system does not support non-stationary models (yet).\n",
              "         Skip identification analysis based on minimal system.\n")
        failed[:minimal] = true
    end
    # the order conditions
    ind_dMOMENTS = rows.moments
    if init && !o.no_identification_moments
        ind_dMOMENTS = nonzero_rows(dmoments, o.tol_deriv)
        while length(ind_dMOMENTS) < n && nlags < 10
            println("The number of moments with non-zero derivative is smaller than the number of parameters")
            println("Try increasing ar = $(nlags + 1)")
            nlags += 1
            moments, dmoments = identification_moments(context, p, params, J, nlags, o, options, start)
            ind_dMOMENTS = nonzero_rows(dmoments, o.tol_deriv)
        end
        if length(ind_dMOMENTS) < n
            print("WARNING: Order condition for dMOMENTS failed: There are not enough moments and too many parameters.\n",
                  "         The number of moments with non-zero derivative is smaller than the number of parameters up to 10 lags.\n",
                  "         Either reduce the list of parameters, or further increase ar, or increase number of observables.\n",
                  "         Skip identification analysis based on moments.\n",
                  "         Skip identification strength analysis.\n")
            failed[:moments] = failed[:strength] = true
        end
        rows.moments, rows.nlags = ind_dMOMENTS, nlags
    end
    ind_dMINIMAL = Int[]
    if !o.no_identification_minimal && !failed[:minimal]
        ind_dMINIMAL = nonzero_rows(J.dMINIMAL, o.tol_deriv)
        if init && length(ind_dMINIMAL) < size(J.dMINIMAL, 2)
            print("WARNING: Order condition for dMINIMAL failed: There are too many parameters or too few observable variables.\n",
                  "         The number of minimal system elements with non-zero derivative is smaller than the number of parameters.\n",
                  "         Either reduce the list of parameters, or increase number of observables.\n",
                  "         Skip identification analysis based on minimal state space system.\n")
            failed[:minimal] = true
        end
    end
    failed[:moments] && failed[:minimal] && failed[:spectrum] && error("identification_analyis: Order condition(s) failed")

    if init
        rows.moments_failed, rows.spectrum_failed = failed[:moments], failed[:spectrum]
        rows.reducedform = o.no_identification_reducedform ? Int[] : nonzero_rows(J.dREDUCEDFORM, o.tol_deriv)
        rows.dynamic = nonzero_rows(J.dDYNAMIC, o.tol_deriv)
    end
    ide_hess, si_norms = (;), Dict{Symbol, NamedTuple}(:moments => (;), :reducedform => (;), :dynamic => (;))
    if init && !o.no_identification_strength && !failed[:strength]
        strength = identification_strength(context, p, params, dr, J.obs, dmoments[ind_dMOMENTS, :], ind_dMOMENTS, nlags, J.dREDUCEDFORM[rows.reducedform, :],
                                           Matrix(J.dDYNAMIC[rows.dynamic, :]), o, setup.bayesian, start, setup.draws)
        ide_hess = strength.ide_hess
        rows.reducedform, rows.dynamic = rows.reducedform[strength.reducedform_rows], rows.dynamic[strength.dynamic_rows]
        si_norms[:moments] = (si_dMOMENTSnorm = strength.si_dMOMENTSnorm,)
        si_norms[:reducedform] = (si_dREDUCEDFORMnorm = strength.si_dREDUCEDFORMnorm,)
        si_norms[:dynamic] = (si_dDYNAMICnorm = strength.si_dDYNAMICnorm,)
    end

    # (a row of the point can be zero at a draw: it stays zero)
    normalized(X) = (s = o.normalize_jacobians ? [x == 0 ? 1.0 : x for x in row_norms(X)] : ones(size(X, 1)); (s, X ./ s))
    subsets = o.checks_via_subsets
    checks(X, flag, npar) = identification_checks(X, flag, o.tol_rank, o.tol_sv, npar)

    np = length(p.parameters)
    ind = rows.dynamic
    si = Matrix(J.dDYNAMIC[ind, :])
    s, X = normalized(si)
    ide_dynamic = (ind_dDYNAMIC = ind, norm_dDYNAMIC = s, si_dDYNAMIC = si, dDYNAMIC = J.dDYNAMIC, DYNAMIC = Vector(J.DYNAMIC[ind]))
    ide_dynamic = merge(ide_dynamic, subsets ? subsets_dynamic(X, J.dDYNAMIC, n, o) : checks(X, 1, np), si_norms[:dynamic])

    ide_reducedform = (;)
    if !o.no_identification_reducedform
        ind = rows.reducedform
        si = J.dREDUCEDFORM[ind, :]
        s, X = normalized(si)
        ide_reducedform = (ind_dREDUCEDFORM = ind, norm_dREDUCEDFORM = s, si_dREDUCEDFORM = si, dREDUCEDFORM = J.dREDUCEDFORM, REDUCEDFORM = J.REDUCEDFORM[ind])
        ide_reducedform = merge(ide_reducedform, subsets ? identification_checks_via_subsets(X, zeros(length(ind), 0), size(J.dREDUCEDFORM, 1), false, o) : checks(X, 1, n), si_norms[:reducedform])
    end

    ide_moments = (;)
    if !o.no_identification_moments && !failed[:moments]
        si = dmoments[ind_dMOMENTS, :]
        s, X = normalized(si)
        F = svd(si)
        # with more than 8 parameters the four largest and the four smallest
        k = n > 8 ? [1:4; n-3:n] : 1:n
        ide_moments = (ind_dMOMENTS = ind_dMOMENTS, norm_dMOMENTS = s, si_dMOMENTS = si, dMOMENTS = dmoments, MOMENTS = moments[ind_dMOMENTS],
                       S = F.S[k], V = F.V[:, k])
        if o.advanced
            pars, cosnJ = identification_bruteforce(si, o.max_dim_cova_group, o.tol_deriv)
            o.TeX && write_collinearity_tables(context, pars, cosnJ, p.names_tex, label)
            ide_moments = merge(ide_moments, (pars = pars, cosndMOMENTS = cosnJ))
        end
        ide_moments = merge(ide_moments, subsets ? identification_checks_via_subsets(X, zeros(length(ind_dMOMENTS), 0), size(dmoments, 1), false, o) : checks(X, 1, n), si_norms[:moments])
    end

    ide_minimal = (;)
    if !o.no_identification_minimal
        ide_minimal = (minimal_state_space = !failed[:minimal],)
        if !failed[:minimal]
            s, X = normalized(J.dMINIMAL[ind_dMINIMAL, :])
            ide_minimal = merge(ide_minimal, (ind_dMINIMAL = ind_dMINIMAL, norm_dMINIMAL = s, dMINIMAL = J.dMINIMAL),
                                subsets ? identification_checks_via_subsets(X[:, 1:n], X[:, n+1:end], size(J.dMINIMAL, 1), false, o) : checks(X, 2, n))
        end
    end

    ide_spectrum = (;)
    if !o.no_identification_spectrum && !failed[:spectrum]
        G = J.dSPECTRUM
        ind = nonzero_rows(G, o.tol_deriv)
        if o.normalize_jacobians
            tilda = zeros(n, n)
            δ = sqrt.(diag(G)[ind])
            tilda[ind, ind] = G[ind, ind] ./ (δ*δ')
            s = row_norms(G[ind, :])
        else
            tilda = copy(G)
            s = ones(length(ind))
        end
        ide_spectrum = (ind_dSPECTRUM = ind, norm_dSPECTRUM = s, tilda_dSPECTRUM = tilda, dSPECTRUM = G, dSPECTRUM_NO_MEAN = J.dSPECTRUM_NO_MEAN)
        ide_spectrum = merge(ide_spectrum, subsets ? identification_checks_via_subsets(tilda, zeros(n, 0), n, true, o) : checks(tilda, 3, n))
    end
    indicator = (identification_strength = failed[:strength], identification_reducedform = failed[:reducedform], identification_moments = failed[:moments],
                 identification_minimal = failed[:minimal], identification_spectrum = failed[:spectrum])
    r = IdentificationResults(parameters = label, names = p.names, params = params, options = o, error_indicator = indicator, ide_hess = ide_hess, ide_moments = ide_moments,
                              ide_spectrum = ide_spectrum, ide_minimal = ide_minimal, ide_reducedform = ide_reducedform, ide_dynamic = ide_dynamic)
    init && append!(r.figures, identification_figures(r; advanced = o.advanced))
    return r
end

# the subset checks of the dynamic model: zero columns stand for the standard errors and the correlations, which are taken out of the sets of
# one parameter at the end (checks_via_subsets.m)
function subsets_dynamic(X::Matrix{Float64}, dDYNAMIC::AbstractMatrix{Float64}, n::Int, o::IdentificationOptions)
    shocks = n - size(X, 2)
    r = identification_checks_via_subsets([zeros(size(X, 1), shocks) X], zeros(size(X, 1), 0), size(dDYNAMIC, 1), false, o)
    r.problpars[1] = r.problpars[1][vec(r.problpars[1]) .> shocks, :]
    return r
end

include("sample.jl")
