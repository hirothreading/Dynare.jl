# The likelihood of an OccBin model by the inversion filter (IVF): in each period, the shocks
# that make the OccBin solution match the observed variables, and their density.
#
# Ported from (Dynare 7.2): matlab/+occbin/IVF_posterior.m, IVF_core.m, match_function.m,
# matlab/optimization/dynare_solve.m (solve_algo = 3, with options_.solve_randomize_initial_guess)
# and matlab/optimization/csolve.m.

"""
    occbin_rcond(A)

MATLAB's `rcond`: LAPACK's estimate of the reciprocal condition number of `A` in the 1-norm.
"""
function occbin_rcond(A::AbstractMatrix)
    all(isfinite, A) || return NaN
    F = lu(A; check = false)
    issuccess(F) || return 0.0
    return LAPACK.gecon!('1', copy(F.factors), opnorm(A, 1))
end

"""
    occbin_csolve(fun, x, crit, itmax; rng = Random.default_rng())

Sims's `csolve`: Newton steps with a line search on the sum of absolute residuals, for
`fun(x) -> (residuals, jacobian)`. Stops when that sum is below `crit` (return code 0) or after
`itmax` iterations (4). A random search direction is used when the iterations stall, as in
MATLAB, with Julia's random numbers (MATLAB's can't be reproduced).

Ported from matlab/optimization/csolve.m (Dynare 7.2), analytic Jacobian.
"""
function occbin_csolve(fun, x0::AbstractVector, crit, itmax; rng = Random.default_rng())
    delta = 1e-6
    alpha = 1e-3
    x = collect(Float64, x0)
    nv = length(x)
    f0 = fun(x)[1]
    af0 = sum(abs.(f0))
    af00 = af0
    itct = 0
    done = false
    rc = 0
    while !done
        local dx0
        if itct > 3 && af00 - af0 < crit * max(1, af0) && rem(itct, 2) == 1
            randomize = true
        else
            f0, grad = fun(x)
            if occbin_rcond(grad) < 1e-12
                grad = grad + delta * I
            end
            dx0 = -(grad \ f0)
            randomize = false
        end
        if randomize
            dx0 = norm(x) ./ randn(rng, nv)
        end
        lambda = 1.0
        fmin = f0
        xmin = x
        afmin = af0
        dxSize = norm(dx0)
        factor = 0.6
        shrink = true
        subDone = false
        while !subDone
            dx = lambda * dx0
            f = fun(x + dx)[1]
            af = sum(abs.(f))
            if af < afmin
                afmin = af
                fmin = f
                xmin = x + dx
            end
            if (lambda > 0 && af0 - af < alpha * lambda * af0) || (lambda < 0 && af0 - af < 0)
                if !shrink
                    factor = factor^0.6
                    shrink = true
                end
                if abs(lambda * (1 - factor)) * dxSize > 0.1 * delta
                    lambda = factor * lambda
                elseif lambda > 0 && factor == 0.6
                    lambda = -0.3
                else
                    subDone = true
                    rc = lambda > 0 ? (factor == 0.6 ? 2 : 1) : 3
                end
            elseif lambda > 0 && af - af0 > (1 - alpha) * lambda * af0
                if shrink
                    factor = factor^0.6
                    shrink = false
                end
                lambda = lambda / factor
            else
                subDone = true
                rc = 0
            end
        end
        itct += 1
        x = xmin
        f0 = fmin
        af00 = af0
        af0 = afmin
        if itct >= itmax
            done = true
            rc = 4
        elseif af0 < crit
            done = true
            rc = 0
        end
    end
    return x, rc
end

"""
    occbin_dynare_solve(fun, x, maxit, tolf; rng = Random.default_rng())

MATLAB's `dynare_solve` with `solve_algo = 3` (csolve) and an analytic Jacobian: returns `x` at
once if the residuals there are below `tolf`; if they or the Jacobian aren't finite, searches
random starting points as MATLAB does (`solve_randomize_initial_guess`, with Julia's random
numbers). Returns `(x, errorflag)`.

Ported from matlab/optimization/dynare_solve.m (Dynare 7.2).
"""
function occbin_dynare_solve(fun, x::AbstractVector, maxit, tolf; rng = Random.default_rng())
    x = collect(Float64, x)
    x0 = copy(x)
    nn = length(x)
    idx = any(!iszero, x) ? findall(!iszero, x) : collect(1:nn)
    in0 = length(idx)
    fvec, fjac = fun(x)
    if all(isfinite, fvec) && maximum(abs.(fvec)) < tolf
        return x, false
    end
    bad(fvec, fjac) = !all(isfinite, fvec) || any(isinf, fjac) || any(isnan, fjac)
    wrong_initial_guess = bad(fvec, fjac)
    for draw in (n -> rand(rng, n) * 10, n -> randn(rng, n) * 10, n -> -rand(rng, n) * 10)
        tentative_number = 0
        while wrong_initial_guess && tentative_number <= in0 * 10
            tentative_number += 1
            x[idx] = draw(in0)
            fvec, fjac = fun(x)
            wrong_initial_guess = bad(fvec, fjac)
        end
    end
    wrong_initial_guess && return x0, true
    x, rc = occbin_csolve(fun, x, tolf, maxit; rng = rng)
    return x, rc != 0
end

"What the inversion filter keeps of the OccBin solution of a period (`error_flag` 0, or the solver's code)."
struct OccbinIVFSolution
    error_flag::Int
    states::Vector{Float64}   # the first period, in deviations from the steady state
    R::Matrix{Float64}        # the impact of the shocks of the observed variables
    regime::OccbinRegime
end

# whether two vectors have the same elements, bit for bit (0.0 and -0.0 differ)
occbin_same_bits(a::AbstractVector{Float64}, b::AbstractVector{Float64}) =
    length(a) == length(b) && all(i -> a[i] === b[i], eachindex(a, b))

"""
    occbin_ivf_loglikelihood(θ, context, observations; trace = false)

Log likelihood of the OccBin model by the inversion filter at the estimated parameters `θ`, for
`observations` (observed variables × periods, in levels), as MATLAB Dynare's
`occbin.IVF_posterior` computes it (one shock per observed variable: the shocks with a nonzero
variance, `IVF_shock_observable_mapping`'s default). Returns `-Inf` where MATLAB returns an
infinite objective. With `trace = true`, also returns MATLAB's error code and penalty `info(4)` (0, or 304: the shocks
weren't found, 306: shocks above 1e8, 303: residuals above 1e-3, 301/302: infinite or NaN
likelihood, 310-313: OccBin solver failure), the filtered shocks (shocks with a nonzero variance
× periods), each period's regime history and the states (endogenous variables × periods, in
deviations from the steady state: MATLAB's `stateval`, transposed; after an error, the periods
before it).

Of the filter options of `context.work.likelihood`, MATLAB's inversion filter reads only `presample` (the shocks of
every period are computed, the density of the first ones is left out); `lik_init`, `kalman_algo` and
`diffuse_filter` change nothing but the Blanchard-Kahn test (`qz_criterium`): a model with unit roots needs
`lik_init` 2 or 3.
"""
function occbin_ivf_loglikelihood(θ, context::Context, observations::AbstractMatrix; trace = false)
    set_estimated_parameters!(context, collect(θ))
    # MATLAB's check_bounds_and_definiteness_estimation.m (IVF_posterior.m): Sigma_e and H
    check_definiteness_estimation!(context)
    # exogenous steady state as set by initval/endval (MATLAB's +occbin/IVF_core.m: exo_steady_state)
    setup = context.work.occbin
    model = context.models[1]
    results = context.results.model_results[1]
    length(setup.constraints) == 1 ||
        throw(OccbinUnsupportedError("OccBin inversion filter: only one constraint is supported yet"))
    all(iszero, context.work.Sigma_m) ||
        throw(OccbinUnsupportedError("OccBin inversion filter: measurement errors are not supported yet"))
    ws = DynamicWs(context, order = 1)
    compute_stoch_simul!(context, ws, ComputeStochSimulWs(context), context.work.params,
                         StochSimulOptions(Dict{String, Any}()); variance_decomposition = false)
    occbin_check_unit_roots(context)
    DM = OccbinDM(context, setup.constraints)
    ys = copy(results.trends.endogenous_steady_state)
    params = copy(context.work.params)
    Sigma_e = model.Sigma_e
    err_index = findall(!iszero, diag(Sigma_e))
    symboltable = context.symboltable
    varobs_id = [symboltable[name].orderintype for name in context.work.observed_variables]
    nobs_vars, sample_length = size(observations)
    length(err_index) == nobs_vars ||
        throw(OccbinUnsupportedError("OccBin inversion filter: as many shocks with a nonzero variance as observed variables are needed"))
    options = OccbinLikelihoodOptions()
    opts = deepcopy(setup.simul)
    opts.curb_retrench = false
    opts.maxit = options.maxit
    opts.periods = options.periods
    opts.check_ahead_periods = options.check_ahead_periods
    opts.max_check_ahead_periods = Inf
    opts.periodic_solution = false
    opts.piecewise_only = true
    opts.init_binding_indicator = Matrix{Bool}(undef, 0, 0)
    opts.init_regime = OccbinRegime[]
    # missing observations: in each period, only the observed variables and their shocks (MATLAB:
    # IVF_core.m, `inan`); a period without any observation stops MATLAB with an error
    observed = [findall(!ismissing, view(observations, :, t)) for t in 1:sample_length]
    any(isempty, observed) &&
        throw(OccbinUnsupportedError("OccBin inversion filter: a period without observations (MATLAB's IVF stops with an error there)"))
    obs = Float64.(coalesce.(observations, NaN))
    init_val = zeros(DM.n_vars)
    filtered_errs = zeros(nobs_vars, sample_length)
    Emat = zeros(DM.n_vars, nobs_vars, sample_length)
    regime_history = OccbinRegime[]
    stateval = zeros(DM.n_vars, sample_length)
    # MATLAB's info(4), the penalty newrat adds for each error (defined after the arrays it
    # returns, so that they are not boxed in the loop below)
    fail(code, penalty = 1000.0) =
        trace ? (-Inf, (error_code = code, penalty = penalty,
                        # MATLAB's filtered_errs is NaN after an error of IVF_core.m; with 300 (a complex
                        # likelihood), 301 and 302 the filter has run and evaluate_smoother.m stores its results
                        shocks = code in (300, 301, 302) ? filtered_errs : zeros(0, 0), regimes = regime_history,
                        states = stateval)) : -Inf
    # MATLAB's match_function: residuals of the observed variables (levels) and their Jacobian
    function match(err, current_obs, ids, exo)
        opts.SHOCKS = reshape(collect(Float64, err), 1, :)
        sol = occbin_solve_one_constraint(DM, setup.difference, params, ys, opts; reuse_output = true)::OccbinSolution
        if sol.error_flag == 0
            resids = (sol.piecewise[1, ids] .+ ys[ids]) .- current_obs
            return resids, sol.R[ids, exo, 1], OccbinIVFSolution(0, sol.piecewise[1, :], sol.R[:, exo, 1], sol.regime_history[1])
        else
            return fill(100.0, length(current_obs)), fill(NaN, length(ids), length(exo)),
                   OccbinIVFSolution(sol.error_flag, Float64[], zeros(0, 0), occbin_base_regime(1))
        end
    end
    # the evaluations of the current period: dynare_solve and csolve evaluate the same shocks up to three
    # times (the starting point, each accepted step), and the solution is evaluated once more; `match` is
    # a function of the shocks alone within a period, so that a repeated one is looked up (the same bits)
    evaluated = Vector{Float64}[]
    values = Tuple{Vector{Float64}, Matrix{Float64}, OccbinIVFSolution}[]
    function match_once(err, current_obs, ids, exo)
        k = findlast(e -> occbin_same_bits(e, err), evaluated)
        if k === nothing
            push!(evaluated, collect(Float64, err))
            push!(values, match(err, current_obs, ids, exo))
            return values[end]
        end
        return values[k]
    end
    solver = OccbinSolverOptions()
    for t in 1:sample_length
        inan = observed[t]
        ids = varobs_id[inan]
        exo = err_index[inan]          # the shock mapped to each observed variable
        current_obs = obs[inan, t]
        opts.endo_init = copy(init_val)
        opts.exo_pos = exo
        empty!(evaluated)
        empty!(values)
        fun = e -> match_once(e, current_obs, ids, exo)[1:2]
        err, exitflag = occbin_dynare_solve(fun, zeros(length(inan)), solver.maxit, solver.solve_tolf)
        exitflag && return fail(304)
        resids, _, sol = match_once(err, current_obs, ids, exo)
        sol.error_flag == 0 || return fail(sol.error_flag)
        filtered_errs[inan, t] = err
        # MATLAB: out.piecewise(1,:)' - out.ys, with out.piecewise in levels
        init_val = (sol.states .+ ys) .- ys
        stateval[:, t] = init_val
        Emat[:, inan, t] = sol.R
        push!(regime_history, sol.regime)
        maximum(abs.(err)) > 1e8 && return fail(306, maximum(abs.(err)) / 1000)
        maximum(abs.(resids)) > 0.001 && return fail(303, maximum(abs.(resids)) * 100)
    end
    presample = context.work.likelihood.presample
    COVMAT1 = Sigma_e[err_index, err_index]
    likei = zeros(sample_length)
    # log(det(Sigma_e)) is complex where the determinant is negative (an indefinite Sigma_e): MATLAB's
    # like is then complex (info 300)
    is_complex = false
    if all(length(o) == nobs_vars for o in observed)
        d = det(COVMAT1)
        is_complex = d < 0
        log_det_COV = log(abs(d))
        for t in 1:sample_length
            Gmat1 = Emat[varobs_id, :, t]
            e = filtered_errs[:, t]
            likei[t] = log_det_COV + 2 * log(abs(det(Gmat1))) + dot(transpose(e) / COVMAT1, e)
        end
        likei .+= length(varobs_id) * log(2π)
    else
        # MATLAB's branch for data with missing observations (IVF_posterior.m)
        for t in 1:sample_length
            inan = observed[t]
            Gmat1 = Emat[varobs_id[inan], inan, t]
            C = COVMAT1[inan, inan]
            e = filtered_errs[inan, t]
            d = det(C)
            is_complex |= d < 0 && t > presample
            likei[t] = log(abs(d)) + 2 * log(abs(det(Gmat1))) + dot(transpose(e) / C, e) + length(inan) * log(2π)
        end
    end
    like = presample == 0 ? 0.5 * sum(likei) : 0.5 * sum(view(likei, (presample + 1):sample_length))
    isinf(like) && return fail(301)
    isnan(like) && return fail(302)
    is_complex && return fail(300)
    trace && return -like, (error_code = 0, penalty = 0.0, shocks = filtered_errs, regimes = regime_history,
                            states = stateval)
    return -like
end
