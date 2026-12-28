# The options analytic_derivation and analytic_derivation_mode of estimation: the gradient of the log likelihood and of the log posterior
# with respect to the estimated parameters, and the Hessians that MATLAB Dynare builds with it.
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): the `analytic_derivation` parts of matlab/estimation/dsge_likelihood.m
# (compute_analytic_derivation_info), dynare_estimation_init.m, dynare_estimation_1.m, priordens.m, lpdfgbeta.m, lpdfgam.m, lpdfnorm.m, lpdfig1.m,
# lpdfig2.m, matlab/distributions/lpdfgweibull.m and matlab/optimization/dynare_minimize_objective.m. The derivatives of the solution are those of
# params_derivs (src/params_derivs.jl), the recursions of the filter those of kalman_derivatives.jl.

"""
    AnalyticDerivation(mode)

The option `analytic_derivation` of the last `estimation` command (`context.workspaces[:analytic_derivation]`, absent without it): the mode
searches ([`posterior_mode_csminwel!`](@ref), [`posterior_mode_newrat!`](@ref)) and the Hessian after any of them then use analytic derivatives.
`mode` is `analytic_derivation_mode`, see [`params_derivs`](@ref).
"""
struct AnalyticDerivation
    mode::Int
end

current_analytic_derivation(context::Context) = get(context.workspaces, :analytic_derivation, nothing)::Union{Nothing, AnalyticDerivation}

"""
    set_analytic_derivation!(context, options, θ, observations)

Keeps the option `analytic_derivation` of the `estimation` command for its mode search, after the tests of
matlab/estimation/dynare_estimation_init.m and dsge_likelihood.m (Dynare 7.2) on the options that exclude it; without the option, forgets that of
the command before. `θ`: the initial values. If the `steady_state_model` block changes parameters, `analytic_derivation_mode` becomes -2
(finite differences of the steady state and of the Jacobian), as in MATLAB. MATLAB does so also when a parameter has no value (`NaN`), which changes
nothing; here the derivatives stay exact.
"""
function set_analytic_derivation!(context::Context, options::EstimationOptions, θ::AbstractVector, observations::AbstractMatrix)
    delete!(context.workspaces, :analytic_derivation)
    options.analytic_derivation || return nothing
    likelihood = context.work.likelihood
    conflict(what) = error("estimation option conflict: analytic_derivation isn't available for $what")
    options.heteroskedastic_filter && conflict("heteroskedastic_filter")
    likelihood.lik_init == 3 && error("analytic derivation is incompatible with diffuse filter")
    mode = options.analytic_derivation_mode
    mode in (0, 1, -1, -2) || error("estimation: analytic_derivation_mode = $mode: the modes are 0, 1, -1 and -2")
    if mode != -2 && steady_state_changes_parameters(context, θ)
        options.display && println("The derivatives of Jacobian and steady-state will be computed numerically\n(re-set options_.analytic_derivation_mode= -2)")
        mode = -2
    end
    # without a mode search nothing is differentiated
    if options.mode_compute != 0
        likelihood.loglinear && error("The analytic_derivation and loglinear options are not compatible")
        isempty(context.work.occbin.constraints) || conflict("models with OccBin constraints")
        options.mode_compute == 101 &&
            error("estimation: analytic_derivation with mode_compute = 101 (SolvOpt) is not supported by Dynare.jl yet")
        mode == -1 &&
            error("estimation: analytic_derivation_mode = -1 is not supported with a mode search (the Hessian after it needs second derivatives): use 0, 1 or -2")
        check_analytic_derivation(context, observations)
    end
    context.workspaces[:analytic_derivation] = AnalyticDerivation(mode)
    return nothing
end

# what the derivatives of the likelihood don't cover
function check_analytic_derivation(context::Context, observations::AbstractMatrix)
    o = context.work.likelihood
    o.loglinear && error("The analytic_derivation and loglinear options are not compatible")
    o.lik_init == 3 && error("analytic derivation is incompatible with diffuse filter")
    o.lik_init in (1, 2) ||
        error("estimation: analytic_derivation with lik_init = $(o.lik_init) is not supported (MATLAB Dynare takes the derivatives of the initial variance as zero there: its gradient is wrong)")
    o.kalman_algo != 2 && any(ismissing, observations) &&
        error("estimation: analytic_derivation with missing observations needs the univariate filter (kalman_algo = 2)")
    heteroskedastic_filter(context) && error("estimation option conflict: analytic_derivation isn't available for heteroskedastic_filter")
    return nothing
end

# dynare_estimation_init.m: whether the steady state changes the value of a parameter, at 1.01 times the initial values
function steady_state_changes_parameters(context::Context, θ::AbstractVector)
    ep = context.work.estimated_parameters
    chosen = findall(==(EstParameter), ep.parametertype)
    isempty(chosen) && return false
    params = context.work.params
    params0 = copy(params)
    start = mode_search_steady_state_start(context)
    try
        for k in chosen
            params[ep.index[k]] = 1.01*θ[k]
        end
        before = copy(params)
        try
            compute_steady_state!(context)
        catch e
            e isa Union{InterruptException, ModelFunctionsError} && rethrow()
        end
        return !isequal(params, before)
    finally
        copyto!(params, params0)
        reset_steady_state_start!(context, start)
    end
end

#############################################################################################
# The priors
#############################################################################################

"""
    prior_derivatives(ep, θ) -> d, d2

The first and second derivatives of the log prior density with respect to each estimated parameter (matlab/estimation/priordens.m and the files
lpdf*.m, Dynare 7.2).
"""
function prior_derivatives(ep::EstimatedParameters, θ::AbstractVector)
    d, d2 = zeros(length(θ)), zeros(length(θ))
    for k in eachindex(θ)
        shape, p3, p4, p6, p7 = prior_hyperparameters(ep, k)
        x = θ[k]
        z = x - p3
        if shape == 1
            d[k] = (p6 - 1)/z - (p7 - 1)/(p4 - x)
            d2[k] = -(p6 - 1)/z^2 - (p7 - 1)/(p4 - x)^2
        elseif shape == 2
            d[k] = (p6 - 1)/z - 1/p7
            d2[k] = -(p6 - 1)/z^2
        elseif shape == 3
            d[k] = -(x - p6)/p7^2
            d2[k] = -1/p7^2
        elseif shape == 4
            d[k] = -(p7 + 1)/z + p6/z^3
            d2[k] = (p7 + 1)/z^2 - 3*p6/z^4
        elseif shape == 6
            d[k] = -(p7 + 2)/(2*z) + p6/(2*z^2)
            d2[k] = (p7 + 2)/(2*z^2) - p6/z^3
        elseif shape == 8
            w = p6*(z/p7)^(p6 - 1)/p7
            d[k] = (p6 - 1)/z - w
            d2[k] = -(p6 - 1)/z^2 - (p6 - 1)*w/z
        elseif shape != 5
            error("prior_derivatives: unknown prior shape $shape")
        end
    end
    return d, d2
end

#############################################################################################
# The derivatives of the covariance matrices
#############################################################################################

"""
    covariance_derivatives(Σ, C, calibrated, ep, θ, sd, corr, keep; second = false) -> dΣ, d2Σ

The derivatives of a covariance matrix that [`rebuild_covariances!`](@ref) makes (`Σ`, from the correlations `C`, the covariances `calibrated`) with
respect to all the estimated parameters: standard deviations of the types `sd`, correlations of the type `corr`; zero for the others. For a variance
the derivative is with respect to its square root. `keep`: whether the calibrated covariances that are not estimated are kept.

They are those of the covariance matrix of the likelihood. MATLAB's (dsge_likelihood.m for the measurement errors, get_perturbation_params_derivs.m for the
shocks) hold the correlations constant also for a calibrated covariance that the likelihood keeps constant, and are wrong there.
`d2Σ`: the pairs of [`pair_index`](@ref), empty without `second`.
"""
function covariance_derivatives(Σ::AbstractMatrix, C::AbstractMatrix, calibrated::AbstractMatrix, ep::EstimatedParameters, θ::AbstractVector,
                                sd, corr, keep::Bool; second::Bool = false)
    n, np = size(Σ, 1), length(θ)
    σ = [sqrt(Σ[i, i]) for i in 1:n]
    # the correlations that hold when a standard deviation changes; 0 where the covariance is kept
    ρ = Matrix{Float64}(C)
    for i in 1:n, j in 1:n
        i != j && keep && calibrated[max(i, j), min(i, j)] != 0 && (ρ[i, j] = 0.0)
    end
    for k in 1:np
        ep.parametertype[k] == corr || continue
        i, j = ep.index[k]
        ρ[i, j] = ρ[j, i] = θ[k]
    end
    dΣ = zeros(n, n, np)
    d2Σ = zeros(second ? n : 0, second ? n : 0, second ? npairs(np) : 0)
    for k in 1:np
        if ep.parametertype[k] in sd
            i = ep.index[k][1]
            for j in 1:n
                dΣ[i, j, k] = dΣ[j, i, k] = i == j ? 2*σ[i] : ρ[i, j]*σ[j]
            end
            second || continue
            d2Σ[i, i, pair_index(k, k)] = 2.0
            for l in 1:np
                m = ep.parametertype[l] in sd ? ep.index[l][1] : i
                m != i && (d2Σ[i, m, pair_index(k, l)] = d2Σ[m, i, pair_index(k, l)] = ρ[i, m])
            end
        elseif ep.parametertype[k] == corr
            i, j = ep.index[k]
            dΣ[i, j, k] = dΣ[j, i, k] = σ[i]*σ[j]
            second || continue
            for l in 1:np
                ep.parametertype[l] in sd || continue
                m = ep.index[l][1]
                m == i && (d2Σ[i, j, pair_index(k, l)] = d2Σ[j, i, pair_index(k, l)] = σ[j])
                m == j && (d2Σ[i, j, pair_index(k, l)] = d2Σ[j, i, pair_index(k, l)] = σ[i])
            end
        end
    end
    return dΣ, d2Σ
end

#############################################################################################
# The likelihood
#############################################################################################

"""
    likelihood_derivatives(context, θ, observations, ssws; hessian = :none, mode = 0, steady_state_start) -> LikelihoodDerivatives

The derivatives of minus the log likelihood with respect to the estimated parameters (in the order of `context.work.estimated_parameters`) at the
point `θ` of the last evaluation of [`loglikelihood`](@ref) with `context` and `ssws`: its gradient, that of each period
after the presample (`scores`), and with `hessian = :asymptotic` or `:full` its asymptotic Hessian (the expectation of the second derivatives in
each period) or its Hessian. `mode`: [`params_derivs`](@ref).

The filter is that of the likelihood: the univariate one with `kalman_algo = 2` or where the multivariate one meets a singular forecast error
variance. Ported from matlab/estimation/dsge_likelihood.m (compute_analytic_derivation_info and section 4, Dynare 7.2).
"""
function likelihood_derivatives(context::Context, θ::AbstractVector, observations::AbstractMatrix, ssws::SSWs; hessian::Symbol = :none,
                                mode::Integer = 0, steady_state_start::AbstractVector{Float64} = mode_search_steady_state_start(context))
    check_analytic_derivation(context, observations)
    hessian in (:none, :asymptotic, :full) || error("likelihood_derivatives: hessian = :$hessian: it is :none, :asymptotic or :full")
    ep = context.work.estimated_parameters
    o = context.work.likelihood
    D = state_space_derivatives(context, θ, ssws, mode, steady_state_start; second = hessian == :full)
    Om = ssws.R*ssws.Q*ssws.R'
    arguments = (ssws.Y, ssws.obs_idx_state, ssws.H, ssws.T, Om, ssws.a0, ssws.P, D)
    keywords = (presample = o.presample, kalman_tol = o.kalman_tol, riccati_tol = o.riccati_tol, hessian = hessian)
    r = nothing
    if o.kalman_algo != 2
        r = multivariate_likelihood_derivatives(arguments...; keywords...)
        r === nothing && !o.use_univariate_filters_if_singularity_is_detected &&
            error("likelihood_derivatives: the forecast error variance is singular (info 50)")
    end
    r === nothing && (r = univariate_likelihood_derivatives(arguments...; keywords...))
    scores = r.scores[o.presample+1:end, :]
    # from the standard deviation to the variance where the estimated parameter is a variance
    for (k, t) in enumerate(ep.parametertype)
        t in (EstVarShock, EstVarMeasurement) || continue
        s = 1/(2*sqrt(θ[k]))
        if !isempty(r.hessian)
            r.hessian[k, :] .*= s
            r.hessian[:, k] .*= s
            hessian == :full && (r.hessian[k, k] -= r.gradient[k]*2*s^3)
        end
        r.gradient[k] *= s
        scores[:, k] .*= s
    end
    return LikelihoodDerivatives(r.loglik, r.gradient, scores, r.hessian)
end

"""
    likelihood_gradient(context, θ, observations, ssws; mode = 0, steady_state_start) -> gradient

The gradient of [`likelihood_derivatives`](@ref) alone, at a fraction of the cost: with the multivariate filter from the derivatives of the likelihood with
respect to the matrices of the state space ([`multivariate_likelihood_adjoint`](@ref)), and one Lyapunov equation for the initial variance instead of one for
each parameter. With the univariate filter, that of `likelihood_derivatives`.
"""
function likelihood_gradient(context::Context, θ::AbstractVector, observations::AbstractMatrix, ssws::SSWs; mode::Integer = 0,
                             steady_state_start::AbstractVector{Float64} = mode_search_steady_state_start(context))
    check_analytic_derivation(context, observations)
    o = context.work.likelihood
    T, R, Q, P = ssws.T, ssws.R, ssws.Q, ssws.P
    A = o.kalman_algo == 2 ? nothing :
        multivariate_likelihood_adjoint(ssws.Y, ssws.obs_idx_state, ssws.H, T, R*Q*R', ssws.a0, P, ssws.lagged_state_ids; presample = o.presample,
                                        kalman_tol = o.kalman_tol, riccati_tol = o.riccati_tol)
    A === nothing &&
        return likelihood_derivatives(context, θ, observations, ssws; mode = mode, steady_state_start = steady_state_start).gradient
    if o.lik_init == 1
        # P = T P T' + Om: the derivatives with respect to P go to T and Om
        L = solve_lyapunov!(zeros(size(P)), LyapunovSolver(T'), A.P)
        A.T .+= 2 .* (L*T*P)
        A.Om .+= L
    end
    # Om = R Q R'
    Rb = 2 .* (A.Om*R*Q)
    Qb = R'*A.Om*R
    ep = context.work.estimated_parameters
    types = ep.parametertype
    dQ, dH = first_covariance_derivatives(context, θ)
    gradient = [dot(Qb, slice(dQ, k)) + dot(A.H, slice(dH, k)) for k in eachindex(types)]
    chosen = findall(==(EstParameter), types)
    if !isempty(chosen)
        dr = current_decision_rule(context)
        derivs = params_derivs(context, [Int(ep.index[k]) for k in chosen]; mode = mode, dr = dr, options = ssws.stoch_simul_options,
                               steady_state_start = steady_state_start)
        rows = dr.inv_order_var[ssws.state_ids]
        observed = dr.inv_order_var[ssws.obs_idx]
        columns = rows[ssws.lagged_state_ids] .- dr.nstatic
        Tb = A.T[:, ssws.lagged_state_ids]
        for (j, k) in enumerate(chosen)
            gradient[k] = dot(Tb, view(derivs.dghx, rows, columns, j)) + dot(Rb, view(derivs.dghu, rows, :, j)) + dot(A.ys, view(derivs.dYss, observed, j))
        end
    end
    for (k, t) in enumerate(types)
        t in (EstVarShock, EstVarMeasurement) && (gradient[k] /= 2*sqrt(θ[k]))
    end
    return gradient
end

function current_decision_rule(context::Context)
    results = context.results.model_results[1]
    return StochSimulDecisionRule(context.models[1], [results.linearrationalexpectations.g1], 1, copy(results.trends.endogenous_steady_state))
end

# the first derivatives of the covariance matrices of the shocks and of the measurement errors
first_covariance_derivatives(context::Context, θ) = map(first, all_covariance_derivatives(context, θ, false))

function all_covariance_derivatives(context::Context, θ::AbstractVector, second::Bool)
    ep, work = context.work.estimated_parameters, context.work
    shocks = covariance_derivatives(context.models[1].Sigma_e, work.Correlation_matrix, work.calibrated_Sigma_e, ep, θ, (EstSDShock, EstVarShock),
                                    EstCorrShock, any(==(EstCorrShock), ep.parametertype); second = second)
    errors = covariance_derivatives(work.Sigma_m, work.Correlation_matrix_ME, work.calibrated_Sigma_m, ep, θ, (EstSDMeasurement, EstVarMeasurement),
                                    EstCorrMeasurement, true; second = second)
    return shocks, errors
end

"""
    state_space_derivatives(context, θ, ssws, mode, steady_state_start; second = false) -> StateSpaceDerivatives

The derivatives of the matrices of the state space of the likelihood (`ssws`) with respect to the estimated parameters (for a variance: with respect to the
standard deviation), from those of the solution of the model.
"""
function state_space_derivatives(context::Context, θ::AbstractVector, ssws::SSWs, mode::Integer, steady_state_start; second::Bool = false)
    ep = context.work.estimated_parameters
    types = ep.parametertype
    np = length(types)
    ns, ny = length(ssws.state_ids), length(ssws.obs_idx)
    chosen = findall(==(EstParameter), types)
    dr = current_decision_rule(context)
    DT, DOm, DP = zeros(ns, ns, np), zeros(ns, ns, np), zeros(ns, ns, np)
    Dys = zeros(ny, np)
    pairs = second ? npairs(np) : 0
    n2 = second ? ns : 0
    D2T, D2Om, D2P = zeros(n2, n2, pairs), zeros(n2, n2, pairs), zeros(n2, n2, pairs)
    D2ys = zeros(second ? ny : 0, pairs)
    (dQ, d2Q), (DH, D2H) = all_covariance_derivatives(context, θ, second)
    rows = dr.inv_order_var[ssws.state_ids]                # the states and the observed variables, in DR order
    observed = dr.inv_order_var[ssws.obs_idx]
    # the columns of ghx of the lagged variables of the state vector
    columns = rows[ssws.lagged_state_ids] .- dr.nstatic
    R, Q, T, P = ssws.R, ssws.Q, ssws.T, ssws.P
    DR = zeros(ns, size(R, 2), length(chosen))
    if !isempty(chosen)
        derivs = params_derivs(context, [Int(ep.index[k]) for k in chosen]; mode = mode, dr = dr, options = ssws.stoch_simul_options,
                               steady_state_start = steady_state_start, second = second)
        for (j, k) in enumerate(chosen)
            DT[:, ssws.lagged_state_ids, k] = view(derivs.dghx, rows, columns, j)
            Dys[:, k] = view(derivs.dYss, observed, j)
            DR[:, :, j] = view(derivs.dghu, rows, :, j)
        end
    end
    QRt = Q*R'
    for k in 1:np
        any(!iszero, slice(dQ, k)) && (DOm[:, :, k] = R*slice(dQ, k)*R')
    end
    for (j, k) in enumerate(chosen)
        add_symmetrized!(slice(DOm, k), slice(DR, j)*QRt)
    end
    if second
        for k in 1:np, l in 1:k
            p = pair_index(k, l)
            any(!iszero, slice(d2Q, p)) && (D2Om[:, :, p] = R*slice(d2Q, p)*R')
        end
        for (i, k) in enumerate(chosen)
            # a parameter of the model and a parameter of the shocks
            for l in 1:np
                any(!iszero, slice(dQ, l)) && add_symmetrized!(slice(D2Om, pair_index(k, l)), slice(DR, i)*slice(dQ, l)*R')
            end
            for (j, l) in enumerate(chosen)
                j <= i || continue
                p, q = pair_index(k, l), pair_index(i, j)
                D2T[:, ssws.lagged_state_ids, p] = view(derivs.d2ghx, rows, columns, q)
                D2ys[:, p] = view(derivs.d2Yss, observed, q)
                add_symmetrized!(slice(D2Om, p), view(derivs.d2ghu, rows, :, q)*QRt)
                add_symmetrized!(slice(D2Om, p), slice(DR, i)*Q*slice(DR, j)')
            end
        end
    end
    # the unconditional variance (lik_init = 1); that of lik_init = 2 is constant
    if context.work.likelihood.lik_init == 1
        solver = LyapunovSolver(T)
        TP = T*P
        rhs = zeros(ns, ns)
        moves = [any(!iszero, slice(DT, k)) for k in 1:np]
        for k in 1:np
            any(!iszero, slice(DOm, k)) || moves[k] || continue
            rhs .= slice(DOm, k)
            moves[k] && add_symmetrized!(rhs, TP*slice(DT, k)')
            solve_lyapunov!(slice(DP, k), solver, rhs)
        end
        if second
            TDP = zeros(ns, ns, np)
            foreach(k -> mul!(slice(TDP, k), T, slice(DP, k)), 1:np)
            for k in 1:np, l in 1:k
                p = pair_index(k, l)
                rhs .= slice(D2Om, p)
                moves[k] && add_symmetrized!(rhs, slice(TDP, l)*slice(DT, k)')
                moves[l] && add_symmetrized!(rhs, slice(TDP, k)*slice(DT, l)')
                if moves[k] && moves[l]
                    add_symmetrized!(rhs, slice(DT, k)*P*slice(DT, l)')
                    add_symmetrized!(rhs, TP*slice(D2T, p)')
                end
                any(!iszero, rhs) && solve_lyapunov!(slice(D2P, p), solver, rhs)
            end
        end
    end
    return StateSpaceDerivatives(DT = DT, DOm = DOm, DH = DH, DP = DP, Dys = Dys, D2T = D2T, D2Om = D2Om, D2H = D2H, D2P = D2P, D2ys = D2ys)
end

#############################################################################################
# The objective of the mode search with its derivatives
#############################################################################################

"""
    analytic_objective(context, observations, varobs; mode = 0, steady_state_start) -> f

The objective of the posterior mode search with its derivatives: `f(x; hessian = :none) -> (fval, info1, info4, gradient, H)`, MATLAB's outputs
`fval`, `info`, `DLIK` and `Hess` of dsge_likelihood.m (Dynare 7.2) with `analytic_derivation` and `options_.analytic_Hessian` = `''` (`:none`: `H` is
empty), `'opg'` (the outer product of the gradients of the periods and of the prior), `'asymptotic'` (as MATLAB: *minus* the asymptotic Hessian of minus
the log likelihood, without the prior) or `'full'` (the Hessian of minus the log posterior). `x`, `gradient` and `H` are in Dynare.jl's order of the
estimated parameters. Where the objective fails, `gradient` is a vector of ones and `H` empty.
The value is that of [`newrat_objective`](@ref), to the bit.
"""
function analytic_objective(context::Context, observations, varobs; mode::Integer = 0,
                            steady_state_start = mode_search_steady_state_start(context))
    ssws = SSWs(context, observations, varobs)
    f = newrat_objective(context, observations, varobs; steady_state_start = steady_state_start, workspace = ssws)
    ep = context.work.estimated_parameters
    return function (x; hessian::Symbol = :none)
        hessian in (:none, :opg, :asymptotic, :full) ||
            error("analytic_objective: hessian = :$hessian: it is :none, :opg, :asymptotic or :full")
        fval, info1, info4, _ = f(x)
        info1 == 0 || return fval, info1, info4, ones(length(x)), zeros(0, 0)
        d, d2 = prior_derivatives(ep, x)
        hessian == :none && return fval, 0, 0.0, likelihood_gradient(context, x, observations, ssws; mode = mode, steady_state_start = steady_state_start) - d,
                                   zeros(0, 0)
        r = likelihood_derivatives(context, x, observations, ssws; hessian = hessian == :opg ? :none : hessian, mode = mode,
                                   steady_state_start = steady_state_start)
        H = hessian == :opg ? r.scores'*r.scores + d*d' :
            hessian == :asymptotic ? -r.hessian :
            r.hessian - Diagonal(d2)
        return fval, 0, 0.0, r.gradient - d, H
    end
end

# the gradient (and with `hessian = :opg` the outer product) that an optimizer asks for, in MATLAB's order of the parameters: `x -> (gradient, H, ok)`;
# nothing without the option analytic_derivation
function mode_search_derivatives(context::Context, observations, varobs, start, perm::Vector{Int}; hessian::Symbol = :none)
    setting = current_analytic_derivation(context)
    setting === nothing && return nothing
    f = analytic_objective(context, observations, varobs; mode = setting.mode, steady_state_start = start)
    iperm = invperm(perm)
    return function (x)
        _, info1, _, g, H = f(x[iperm]; hessian = hessian)
        return g[perm], isempty(H) ? H : H[perm, perm], info1 == 0
    end
end

# the Hessian after the mode search (dynare_estimation_1.m), in Dynare.jl's order
function analytic_hessian_at_mode(context::Context, setting::AnalyticDerivation, mode::AbstractVector, observations, varobs, start)
    _, info1, _, _, H = analytic_objective(context, observations, varobs; mode = setting.mode, steady_state_start = start)(mode; hessian = :full)
    info1 == 0 || error("the objective can't be evaluated at the mode ($(estimation_error_message(info1)))")
    return H
end
