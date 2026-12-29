# The objective of GMM and SMM: matlab/+mom/objective_function.m (Dynare 7.2), the parts of GMM and SMM (the analytic derivatives: moments_derivatives.jl).

"""
    MomentWeighting

The weighting matrix in force, shared by the objectives of the parallel tasks: `Sw`, its upper Cholesky factor, and `optimal` (MATLAB's
`oo_.mom.weighting_info.Sw` and `Woptflag`: true if it is the `OPTIMAL` matrix at the model's moments of an earlier stage).
"""
mutable struct MomentWeighting
    Sw::Matrix{Float64}
    optimal::Bool
end

"""
    MomentsPenalty

The penalty of the option `penalized_estimator`: the squared deviations of the parameters from the prior means `mean`, in prior standard deviations `std`
(Dynare.jl's order).
"""
struct MomentsPenalty
    mean::Vector{Float64}
    std::Vector{Float64}
end
moments_penalty(::Nothing, x) = 0.0
moments_penalty(p::MomentsPenalty, x) = sum(((x[k] - p.mean[k]) / p.std[k])^2 for k in eachindex(p.mean))

"""
    SMMShocks

The standard normal numbers of SMM, one row per period: `structural` (burn-in and sample × shocks) and `measurement` (sample × observed variables).
"""
struct SMMShocks
    structural::Matrix{Float64}
    measurement::Matrix{Float64}
end

"""
    smm_shocks(context, options, nobs) -> SMMShocks

The draws of SMM from `seed`: `round(simulation_multiple*nobs)` periods, `burnin` more for the structural shocks, cut at ±2 with `bounded_shock_support`.
They are the same for every evaluation and from one run to the next, but they are not MATLAB's (another generator of normal numbers): the
keyword `smm_shocks` of [`method_of_moments!`](@ref) takes those.

Difference from MATLAB: +mom/run.m cuts the lower tail of the measurement errors twice and never their upper tail; here both are cut.
"""
function smm_shocks(context::Context, options, nobs::Int)
    rng = MersenneTwister(options.seed)
    long = smm_periods(options, nobs)
    structural = randn(rng, long + options.burnin, context.models[1].exogenous_nbr)
    return SMMShocks(structural, randn(rng, long, length(context.work.observed_variables)))
end
smm_periods(options, nobs::Int) = round(Int, options.simulation_multiple * nobs, RoundNearestTiesAway)
bounded_shocks(s::SMMShocks, bounded::Bool) = bounded ? SMMShocks(clamp.(s.structural, -2.0, 2.0), clamp.(s.measurement, -2.0, 2.0)) : s

"""
    MomentsValue

The outputs of the objective of GMM or SMM at a point: `fval` (the distance `Q` and, with `penalized_estimator`, the penalty), MATLAB's error code
`info1` and penalty `info4` (0 without error), `Q` and the `model_moments`.
"""
struct MomentsValue
    fval::Float64
    info1::Int
    info4::Float64
    Q::Float64
    model_moments::Vector{Float64}
end
moments_failure(info1, info4) = MomentsValue(Inf, info1, info4, NaN, Float64[])

"""
    first_order_moments(dr, Σ, indy, nlags; qz_criterium, schur_vec_tol, complex_threshold) -> (E_y, Var_y, Var_yi)

The means, the covariance matrix and the autocovariances (`Var_yi[i, j, l]` = cov(y_i(t), y_j(t-l))) of the variables `indy` (positions in the
order of the decision rule) at order 1, `NaN` for the nonstationary ones. Ported from matlab/+pruned_SS/pruned_state_space_system.m (Dynare 7.2), the
part of order 1.
"""
function first_order_moments(dr::StochSimulDecisionRule, Σ::AbstractMatrix{Float64}, indy::Vector{Int}, nlags::Int;
                             qz_criterium::Float64 = 1 + 1e-6, schur_vec_tol::Float64 = SCHUR_VEC_TOL, complex_threshold::Float64 = 1e-15)
    srows = dr.nstatic .+ (1:dr.nspred)
    A, B = dr.ghx[srows, :], dr.ghu[srows, :]
    C, D = dr.ghx[indy, :], dr.ghu[indy, :]
    ny, n = length(indy), size(A, 1)
    Vz = zeros(n, n)
    stationary = collect(1:ny)
    if n > 0
        ws = LRE.LyapdWs(n)
        k = LRE.lyapunov_symm!(Vz, Matrix(A), B * Σ * B', ws; unit_root_threshold = 2 - qz_criterium, complex_threshold = complex_threshold)
        Vz = (Vz + Vz') / 2
        U = Matrix(LRE.unit_root_schur_vectors(ws, k))
        size(U, 2) > 0 && (stationary = findall(r -> all(x -> abs(x) < schur_vec_tol, r), eachrow(C * U)))
    end
    Cs, Ds = C[stationary, :], D[stationary, :]
    Vy = fill(NaN, ny, ny)
    Vy[stationary, stationary] = Cs * Vz * Cs' + Ds * Σ * Ds'
    Vy[abs.(Vy) .< 1e-12] .= 0
    Vyi = fill(NaN, ny, ny, nlags)
    x = A * Vz * Cs' + B * Σ * Ds'
    for l in 1:nlags
        Vyi[stationary, stationary, l] = Cs * x
        x = A * x
    end
    Ey = fill(NaN, ny)
    Ey[stationary] = dr.ys[dr.order_var[indy[stationary]]]
    return Ey, Vy, Vyi
end

# the decision rule of the last solution of the model, of order `order`, or 1 if the model is linear
function moments_decision_rule(context::Context, order::Int)
    results = context.results.model_results[1]
    G = order == 1 || length(results.solution_derivatives) < 2 ? [results.linearrationalexpectations.g1] : results.solution_derivatives
    return StochSimulDecisionRule(context.models[1], G, length(G), copy(results.trends.endogenous_steady_state))
end

# the moments of GMM from the means and (auto)covariances of the observed variables
function gmm_model_moments(data::MomentsData, Ey, Vy, Vyi, prefilter::Bool)
    return map(data.moments) do m
        i = data.columns[m.endos[1]]
        length(m.endos) == 1 && return Ey[i]
        j = data.columns[m.endos[2]]
        lag = -m.lags[2]
        v = lag == 0 ? Vy[i, j] : Vyi[i, j, lag]
        return prefilter ? v : v + Ey[i] * Ey[j]
    end
end

# the moments of SMM from a simulation of the model; nothing if it is not finite
function smm_model_moments(context::Context, dr::StochSimulDecisionRule, data::MomentsData, options, shocks::SMMShocks, obs::Vector{Int})
    Σ = context.models[1].Sigma_e
    long = size(shocks.measurement, 1)
    drawn = findall(k -> Σ[k, k] != 0, axes(Σ, 1))
    scaled = zeros(size(shocks.structural))
    isempty(drawn) || (scaled[:, drawn] = shocks.structural[:, drawn] * cholesky(Symmetric(Σ[drawn, drawn], :U)).U)
    Y = simult_(dr.ys, dr, scaled; order = dr.order, pruning = options.solution.pruning)
    all(isfinite, Y) || return nothing
    y = permutedims(Y[obs, (end - long + 1):end])
    H = context.work.Sigma_m
    noisy = findall(k -> H[k, k] != 0, axes(H, 1))
    isempty(noisy) || (y[:, noisy] .+= shocks.measurement[:, noisy] * cholesky(Symmetric(H[noisy, noisy], :U)).U)
    return sample_moments!(fill(NaN, length(data.moments)), nothing, y, data.columns, data.moments, options)
end

"""
    moments_objective(context, data::MomentsData, options::MomOptions, weighting::MomentWeighting, lb, ub; penalty = nothing, shocks = nothing) -> f

The objective of GMM and SMM: `f(x) -> ` [`MomentsValue`](@ref) at the values `x` of the estimated parameters (Dynare.jl's order), with the bounds `lb`,
`ub`. Ported from matlab/+mom/objective_function.m (Dynare 7.2):

- the bounds, the covariance matrices, the steady state and the solution, with MATLAB's codes and penalties, as [`irf_matching_objective`](@ref)
  (at order 3 and with `k_order_solver` code 9 for every failure of the solution);
- GMM: the means and (auto)covariances of the pruned state space ([`first_order_moments`](@ref), [`pruned_state_space_system`](@ref));
- SMM: the moments of a simulation with `shocks` ([`SMMShocks`](@ref)) and measurement errors (code 180 if it is not finite);
- `Q = d'*W*d*weighting_matrix_scaling_factor`, `d` the moments of the data less those of the model (codes 177: infinite, 178: NaN), and the `penalty`
  ([`MomentsPenalty`](@ref)).

A linear model is solved at order 1 whatever the option `order`: MATLAB stops there at order 2 and above.
"""
function moments_objective(context::Context, data::MomentsData, options, weighting::MomentWeighting, lb::AbstractVector, ub::AbstractVector;
                           penalty::Union{Nothing, MomentsPenalty} = nothing, shocks::Union{Nothing, SMMShocks} = nothing)
    ensure_model_functions!(context)
    model = context.models[1]
    params = context.work.params
    params0 = copy(params)
    start = mode_search_steady_state_start(context)
    o = options.solution
    ws = StochSimulWs(context, o.order).dynamicws
    css_ws = ComputeStochSimulWs(context)
    obs = [context.symboltable[v].orderintype for v in context.work.observed_variables]
    nlags = maximum(maximum(m.lags) - minimum(m.lags) for m in data.moments)
    qz_criterium = o.LRE_options.generalized_schur.criterium
    gmm = options.method == "GMM"
    scale = sqrt(options.weighting_matrix_scaling_factor)
    return function (x::AbstractVector{Float64})
        k = findall(x .< lb)
        isempty(k) || return moments_failure(41, sum(abs2, lb[k] - x[k]))
        k = findall(x .> ub)
        isempty(k) || return moments_failure(42, sum(abs2, x[k] - ub[k]))
        copyto!(params, params0)
        reset_steady_state_start!(context, start)
        set_estimated_parameters!(context, x)
        code, distance = check_definiteness_estimation(context)
        code == 0 || return moments_failure(code, distance)
        dr = try
            compute_stoch_simul!(context, ws, css_ws, params, o; variance_decomposition = false)
            moments_decision_rule(context, o.order)
        catch e
            info = osr_failure(e, context, o)
            info === nothing && rethrow()
            # k_order_pert.m gives this code for every failure of the k-order solver
            (o.order > 2 || o.k_order_solver) && info[1] in (3, 4, 5, 6, 7, 8) && return moments_failure(9, 0.1)
            return moments_failure(info...)
        end
        model_moments = if gmm
            indy = dr.inv_order_var[obs]
            if dr.order == 1
                Ey, Vy, Vyi = first_order_moments(dr, model.Sigma_e, indy, nlags; qz_criterium = qz_criterium, schur_vec_tol = options.schur_vec_tol,
                                                  complex_threshold = options.lyapunov_complex_threshold)
            else
                p = pruned_state_space_system(dr, model.Sigma_e, indy, nlags; qz_criterium = qz_criterium)
                Ey, Vy, Vyi = p.E_y, p.Var_y, p.Var_yi
            end
            gmm_model_moments(data, Ey, Vy, Vyi, options.prefilter)
        else
            smm_model_moments(context, dr, data, options, shocks, obs)
        end
        model_moments === nothing && return moments_failure(180, 0.1)
        residuals = scale .* (weighting.Sw * (data.data - model_moments))
        Q = dot(residuals, residuals)
        isinf(Q) && return moments_failure(177, 0.1)
        isnan(Q) && return moments_failure(178, 0.1)
        return MomentsValue(Q + moments_penalty(penalty, x), 0, 0.0, Q, model_moments)
    end
end
