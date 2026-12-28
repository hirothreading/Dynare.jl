# The objective of impulse-response matching: matlab/+mom/objective_function.m (Dynare 7.2), the part of IRF_MATCHING with
# simulation_method = STOCH_SIMUL.

"""
    NoPrior()

The prior of a parameter of `estimated_params` without prior distribution (MATLAB's `pshape = 0`): its log density is 0. Only
`method_of_moments` accepts such parameters (a frequentist estimation).
"""
struct NoPrior <: ContinuousUnivariateDistribution end
Base.minimum(::NoPrior) = -Inf
Base.maximum(::NoPrior) = Inf
Distributions.insupport(::NoPrior, x::Real) = true
Distributions.logpdf(::NoPrior, x::Real) = 0.0
prior_logpdf(::NoPrior, x::Real) = 0.0

# estimated_params without a prior: accepted if the .mod file has a method_of_moments command
function parse_prior_distribution(::Val{0}, p)
    get(context.workspaces, :has_method_of_moments, false) ||
        error("estimated_params: $(prior_message_name(get_basic_parameters(p).name)) has no prior distribution: the estimation by maximum " *
              "likelihood is not supported by Dynare.jl (only method_of_moments accepts parameters without a prior)")
    return NoPrior()
end

# the estimation command after estimated_params without priors
function check_estimation_priors(context::Context)
    any(p -> p isa NoPrior, context.work.estimated_parameters.prior) &&
        error("estimation: the estimation by maximum likelihood (estimated_params without prior distributions) is not supported by Dynare.jl")
    return nothing
end

"""
    IRFMatchingValue

The outputs of the objective at a point: `fval`, minus the log posterior kernel (minus the log likelihood without priors); `info1`
and `info4`, MATLAB's error code and penalty (`info(1)`, `info(4)`; 0 if there is no error); `Q`, the weighted distance; `model_moments`, the model's
IRFs that are matched, and `irf_model_varobs`, the IRFs of all the observed variables (periods × observed variables × shocks; at order 1
only the shocks that are matched unless the objective is asked for all, the others `NaN`).
"""
struct IRFMatchingValue
    fval::Float64
    info1::Int
    info4::Float64
    Q::Float64
    model_moments::Vector{Float64}
    irf_model_varobs::Array{Float64, 3}
end
irf_matching_failure(info1, info4) = IRFMatchingValue(Inf, info1, info4, NaN, Float64[], zeros(0, 0, 0))

"""
    irf_matching_objective(context, data::IRFMatchingData, options::MomOptions, lb, ub; irf_draws = nothing, all_shocks = false)
        -> f

The objective of IRF matching: `f(x) -> ` [`IRFMatchingValue`](@ref) at the values `x` of the estimated parameters (Dynare.jl's
order), with the bounds `lb`, `ub`. Ported from matlab/+mom/objective_function.m (Dynare 7.2):

- the bounds and the covariance matrices (check_bounds_and_definiteness_estimation.m: codes 41 to 44, 71, 72), the steady state and the
  solution (compute_decision_rules.m; their codes and penalties as for `osr`, [`osr_failure`](@ref));
- the IRFs of all the variables to each shock (irf.m) with the Cholesky factor of `Sigma_e`; with `relative_irf`, divided by the size of the
  shock (times 100 at order 1, as `stoch_simul`); code 181 for explosive simulations at order 2 without pruning;
- `Q = d'*W*d` with `d` the data less the model's IRFs, the log likelihood `-n/2*log(2π) - Winv_logdet/2 - Q/2` and the log prior (codes 40, 45, 47, 50).

At order 2 the IRFs are averages over `replic` simulations. As in MATLAB each evaluation draws new shocks, so that the
objective is random; `irf_draws(shock index, replication)` gives them instead (after the Cholesky factor, as the argument of
[`irf`](@ref)). Every evaluation starts from the parameters and the steady state that `context` has when `f` is made.
"""
function irf_matching_objective(context::Context, data::IRFMatchingData, options::MomOptions, lb::AbstractVector, ub::AbstractVector;
                                irf_draws = nothing, all_shocks::Bool = false)
    ensure_model_functions!(context)
    model = context.models[1]
    results = context.results.model_results[1]
    params = context.work.params
    ep = context.work.estimated_parameters
    params0 = copy(params)
    start = mode_search_steady_state_start(context)
    o = options.solution
    ws = StochSimulWs(context, o.order).dynamicws
    css_ws = ComputeStochSimulWs(context)
    obs = [context.symboltable[v].orderintype for v in context.work.observed_variables]
    nx = model.exogenous_nbr
    shocks = all_shocks || o.order > 1 ? collect(1:nx) :
             sort(unique(cld(k, data.horizon * length(obs)) for k in data.index))
    n = length(data.data)
    return function (x::AbstractVector{Float64})
        k = findall(x .< lb)
        isempty(k) || return irf_matching_failure(41, sum(abs2, lb[k] - x[k]))
        k = findall(x .> ub)
        isempty(k) || return irf_matching_failure(42, sum(abs2, x[k] - ub[k]))
        copyto!(params, params0)
        reset_steady_state_start!(context, start)
        set_estimated_parameters!(context, x)
        code, penalty = check_definiteness_estimation(context)
        code == 0 || return irf_matching_failure(code, penalty)
        dr = try
            compute_stoch_simul!(context, ws, css_ws, params, o; variance_decomposition = false)
            G = o.order == 1 || length(results.solution_derivatives) < 2 ? [results.linearrationalexpectations.g1] :
                results.solution_derivatives
            StochSimulDecisionRule(model, G, length(G), copy(results.trends.endogenous_steady_state))
        catch e
            info = osr_failure(e, context, o)
            info === nothing && rethrow()
            return irf_matching_failure(info...)
        end
        Σ = model.Sigma_e
        cs = lower_cholesky_covariance(Σ; add_tiny_number = options.add_tiny_number_to_cholesky)
        irfs = fill(NaN, data.horizon, length(obs), nx)
        for i in shocks
            # MATLAB tests the option order here, not the order of the solution (1 for a linear model)
            e1 = o.order > 1 && o.relative_irf ? cs[:, i] ./ cs[i, i] ./ 100 : cs[:, i]
            draws = irf_draws === nothing ? nothing : (j -> irf_draws(i, j))
            y = irf(dr, e1, data.horizon, o.drop, o.replic, dr.order, o.pruning; draws = draws, Σ = Σ)
            o.order > 1 && !o.pruning && any(isnan, y) && return irf_matching_failure(181, 0.1)
            o.relative_irf && o.order == 1 && (y = 100 .* y ./ cs[i, i])
            for (v, r) in enumerate(obs), p in 1:data.horizon
                irfs[p, v, i] = y[r, p]
            end
        end
        model_moments = irfs[data.index]
        d = data.data - model_moments
        Q = dot(d, data.W * d)
        lnlik = n / 2 * log(1 / 2 / π) - data.Winv_logdet / 2 - Q / 2
        isinf(lnlik) && return irf_matching_failure(50, 0.1)
        isnan(lnlik) && return irf_matching_failure(45, 0.1)
        lnprior = logpriordensity(x, ep)
        isinf(lnprior) && return irf_matching_failure(40, 0.1)
        isnan(lnprior) && return irf_matching_failure(47, 0.1)
        return IRFMatchingValue(-(lnlik + lnprior), 0, 0.0, Q, model_moments, irfs)
    end
end

# MATLAB's get_error_message.m for the codes of this objective
function irf_matching_error_message(code::Integer)
    code == 8 && return "NaN or Inf values in the derivatives of the model"
    code == 9 && return "k_order_pert was unable to compute the solution"
    code == 19 && return "The steadystate file did not compute the steady state"
    code == 22 && return "The steady state has NaNs or Inf."
    code == 20 && return "Impossible to find the steady state. Either the model doesn't have a steady state, there are an infinity of steady states, or the guess values are too far from the solution"
    code == 21 && return "The steady state is complex."
    code == 23 && return "Parameters have been updated in the steadystate routine and some have complex values."
    code == 24 && return "Parameters have been updated in the steadystate routine and some are NaNs or Inf."
    code == 41 && return "one (many) parameter(s) do(es) not satisfy the lower bound"
    code == 42 && return "one (many) parameter(s) do(es) not satisfy the upper bound"
    code == 50 && return "Likelihood is Inf"
    code == 177 && return "the sum of squared residuals is Inf"
    code == 178 && return "the sum of squared residuals is NaN"
    code == 180 && return "SMM: simulation resulted in NaN/Inf. You may need to enable pruning."
    code == 181 && return "IRF Matching: simulated IRFs were explosive. Either reduce the shock size, use pruning, or set the approximation order to 1."
    return estimation_error_message(code)
end
