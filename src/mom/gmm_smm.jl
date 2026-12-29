# method_of_moments(mom_method = GMM | SMM): the estimation. Ported from matlab/+mom/run.m, mode_compute_gmm_smm.m, standard_errors.m, Jtest.m and
# transform_prior_to_laplace_prior.m (Dynare 7.2).

"""
    MomentsStage

A stage of the estimation: the `weighting_matrix` asked for (an element of the option), its upper Cholesky factor `Sw`, `optimal` (as in
[`MomentWeighting`](@ref)), the mode searches `steps` ([`MomModeStep`](@ref); MATLAB's `oo_.mom.verbose.gmm_stage_<i>_iter_<j>`) and the
`model_moments` at the end, from which the next stage computes its weighting matrix.
"""
struct MomentsStage
    weighting_matrix::String
    Sw::Matrix{Float64}
    optimal::Bool
    steps::Vector{MomModeStep}
    model_moments::Vector{Float64}
end

"""
    MomentsJTest

The test of overidentifying restrictions (MATLAB's `oo_.mom.J_test`): the statistic `j_stat`, `degrees_freedom` and the p-value `p_val`.
"""
struct MomentsJTest
    j_stat::Float64
    degrees_freedom::Int
    p_val::Float64
end

"""
    MomentsResults

The results of `method_of_moments` with `mom_method = GMM` or `SMM` (MATLAB's `oo_.mom`), with the parameters in Dynare.jl's order (`names`):
- `method`: `"GMM"` or `"SMM"`;
- `data::MomentsData`: the moments and their values in the data (`data_moments`, `m_data`);
- `mode`, `std_at_mode`, `covariance`: the estimates (`gmm_mode` or `smm_mode`), their standard errors (`gmm_std_at_mode`, `smm_std_at_mode`) and their asymptotic
  covariance matrix, `NaN` if a finite difference can't be computed; `fval`: the objective there;
- `stages`: one [`MomentsStage`](@ref) per element of `weighting_matrix` (`verbose`); the last one's `Sw` and `optimal` are `weighting_info`;
- `Q`, `model_moments`: the distance and the model's moments at the estimates; `jacobian`: the derivatives of the model's moments (moments × parameters),
  by finite differences or, with `analytic_standard_errors`, analytic (`model_moments_params_derivs`);
- `J_test::MomentsJTest`, or `nothing` with as many moments as parameters;
- `penalty`: the prior means and standard deviations of the penalized estimator (`prior.mean`, `prior.variance`), or `nothing`;
- `bounds`: the lower and the upper bound of each parameter in the searches;
- `parameters`: the values that the model is left with (the `mode`);
- `shocks`: the [`SMMShocks`](@ref) of the simulation, or `nothing`;
- `mode_check`: with the option of that name, the names, the `mode`, the `grid` of each parameter and there the `objective` and the `distance` (the objective
  less the change of the penalty from the mode);
- `files`: the graphs saved.
"""
Base.@kwdef mutable struct MomentsResults
    method::String
    names::Vector{String}
    data::MomentsData
    mode::Vector{Float64} = Float64[]
    std_at_mode::Vector{Float64} = Float64[]
    covariance::Matrix{Float64} = zeros(0, 0)
    fval::Float64 = NaN
    stages::Vector{MomentsStage} = MomentsStage[]
    Q::Float64 = NaN
    model_moments::Vector{Float64} = Float64[]
    jacobian::Matrix{Float64} = zeros(0, 0)
    J_test::Union{Nothing, MomentsJTest} = nothing
    penalty::Union{Nothing, MomentsPenalty} = nothing
    bounds::Matrix{Float64} = zeros(0, 2)
    parameters::Vector{Float64} = Float64[]
    shocks::Union{Nothing, SMMShocks} = nothing
    mode_check = nothing
    files::Vector{String} = String[]
end

# transform_prior_to_laplace_prior.m: only the means and the standard deviations of the priors count
function moments_penalty_from_priors(ep::EstimatedParameters)
    μ, σ = declared_prior_means(ep), declared_prior_stds(ep)
    if any(k -> prior_hyperparameters(ep, k)[1] != 3, 1:length(ep))
        println("\nNon-normal priors specified. Penalized estimation uses a Laplace type of approximation:\n" *
                "Only the prior mean and standard deviation are relevant, all other shape information, except for the parameter bounds, is ignored.\n")
    end
    flat = findall(isinf, σ)
    isempty(flat) ||
        println("The parameter(s) $(join(matlab_parameter_name.(get_parameter_names(ep)[flat]), ", ")) have infinite prior variance. This implies a flat prior.")
    return MomentsPenalty(μ, σ)
end

# The bounds of the estimated parameters in the blocks estimated_params and estimated_params_bounds of `statements`, the last ones given: the penalized
# estimator doesn't keep the support of the priors, which ep.lower_bound and ep.upper_bound include
function declared_bounds(context::Context, statements)
    ep = context.work.estimated_parameters
    lb, ub = copy(ep.lower_bound), copy(ep.upper_bound)
    for s in statements
        s["statementName"] in ("estimated_params", "estimated_params_bounds") || continue
        for p in s["params"]
            k = first(estimated_param_position(ep, p))
            k === nothing && continue
            lb[k], ub[k] = estimation_bounds(ep.parametertype[k], -Inf, Inf, dynare_parse_eval(p["lower_bound"], context),
                                             dynare_parse_eval(p["upper_bound"], context))
        end
    end
    return lb, ub
end

# The bounds: those of estimated_params and, with priors, those of the normal distributions that stand for them with prior_trunc cut
# (run.m, prior_bounds.m), then as irf_matching_bounds. A normal prior keeps its own bounds p3 and p4.
# `bounds`: those of estimated_params, without the support of the priors (declared_bounds)
function moments_bounds(ep::EstimatedParameters, prior_trunc::Float64, penalty::Union{Nothing, MomentsPenalty}, bounds = nothing)
    lb, ub = copy.(bounds === nothing ? (ep.lower_bound, ep.upper_bound) : bounds)
    if penalty !== nothing
        for k in eachindex(lb)
            pshape, p3, p4 = prior_hyperparameters(ep, k)
            l, u = pshape == 3 ? (p3, p4) : (-Inf, Inf)
            if prior_trunc > 0 && isfinite(penalty.std[k])
                d = Normal(penalty.mean[k], penalty.std[k])
                l, u = max(l, quantile(d, prior_trunc)), min(u, quantile(d, 1 - prior_trunc))
            end
            lb[k], ub[k] = max(lb[k], l), min(ub[k], u)
        end
    end
    for (k, t) in enumerate(ep.parametertype)
        t in (EstSDShock, EstVarShock, EstSDMeasurement, EstVarMeasurement) && (lb[k] = max(lb[k], 0.0))
        t in (EstCorrShock, EstCorrMeasurement) && ((lb[k], ub[k]) = (max(lb[k], -1.0), min(ub[k], 1.0)))
    end
    return lb, ub
end

# the weighting matrix of a file: the variable weighting_matrix of a .mat file
function read_weighting_matrix(name::AbstractString, moddir::AbstractString, n::Int)
    file = isempty(splitext(name)[2]) ? name * ".mat" : name
    candidates = isabspath(file) ? [file] : unique([joinpath(moddir, file), file])
    k = findfirst(isfile, candidates)
    W = k === nothing ? nothing : get(MAT.matread(candidates[k]), "weighting_matrix", nothing)
    W === nothing && error("method_of_moments: No matrix named 'weighting_matrix' could be found in $file !")
    W = W isa Number ? fill(Float64(W), 1, 1) : Matrix{Float64}(W)
    size(W) == (n, n) || error("method_of_moments: 'weighting_matrix' must be square and have $n rows and columns!")
    return W
end

"""
    stage_weighting_matrix(name, stage, data, model_moments, lag, moddir) -> (W, optimal)

The weighting matrix of a stage: the identity, the optimal matrix or its diagonal, around the moments of the data at stage 1 and those of the model at
the end of the stage before after it, or the one of a file. `optimal`: whether the standard errors and the J test may take it for the optimal one.
Ported from matlab/+mom/mode_compute_gmm_smm.m (Dynare 7.2).
"""
function stage_weighting_matrix(name::AbstractString, stage::Int, data::MomentsData, model_moments::Vector{Float64}, lag::Int, moddir::AbstractString)
    kind = lowercase(name)
    n = length(data.data)
    kind == "identity_matrix" && return Matrix{Float64}(I, n, n), false
    kind in ("diagonal", "optimal") || return read_weighting_matrix(name, moddir, n), false
    W = optimal_weighting_matrix(data.m_data, stage == 1 ? data.data : model_moments, lag)
    kind == "diagonal" && return Matrix(Diagonal(diag(W))), false
    return W, stage > 1
end

function print_stage_weighting_matrix(name::AbstractString, stage::Int, lag::Int)
    kind = lowercase(name)
    println("Estimation stage $stage")
    if kind == "identity_matrix"
        println("  - identity weighting matrix")
    elseif kind in ("diagonal", "optimal")
        println("  - $(kind == "diagonal" ? "diagonal of optimal" : "optimal") weighting matrix (Bartlett kernel with $lag lags)")
        println("    and using $(stage == 1 ? "data-moments as initial" : "previous stage") estimate of model-moments")
    else
        println("  - user-specified weighting matrix")
    end
end

function weighting_cholesky(W::Matrix{Float64}, what::AbstractString)
    F = all(isfinite, W) ? cholesky(Symmetric(W, :U); check = false) : nothing
    F !== nothing && issuccess(F) && return Matrix(F.U)
    error("method_of_moments: $what is not positive definite. Check whether your model implies stochastic singularity!")
end

"""
    gmm_smm_mode!(results, context, problem, weighting, x0, options; optimize = irf_matching_optimize, cmaes_rng = Random.default_rng()) -> x

The stages of the estimation, one per element of `weighting_matrix`, each with the mode searches of `mode_compute` and `additional_optimizer_steps`, each from the
end of the one before. Ported from matlab/+mom/mode_compute_gmm_smm.m (Dynare 7.2), which gives the optimizers the scalar objective (with `analytic_jacobian` and its gradient to csminwel and SolvOpt), except
`lsqnonlin` (13, not ported) the vector of weighted differences. `x0` and `x`: in MATLAB's order.
"""
function gmm_smm_mode!(results::MomentsResults, context::Context, problem::IRFMatchingProblem, weighting::MomentWeighting, x0::Vector{Float64},
                       options::MomOptions; optimize = irf_matching_optimize, cmaes_rng = Random.default_rng())
    iperm = problem.iperm
    names = matlab_parameter_name.(results.names)[problem.perm]
    f = problem.values[1]
    kinds = lowercase.(options.weighting_matrix)
    if length(kinds) > 1 && !any(in(("diagonal", "optimal")), kinds)
        println("\nYou did not specify the use of an optimal or diagonal weighting matrix. There is no point in running an iterated method of moments.")
    end
    x = copy(x0)
    fval = NaN
    model_moments = Float64[]
    for (stage, name) in enumerate(options.weighting_matrix)
        print_stage_weighting_matrix(name, stage, options.bartlett_kernel_lag)
        W, optimal = stage_weighting_matrix(name, stage, results.data, model_moments, options.bartlett_kernel_lag,
                                            model_folder(context))
        weighting.Sw, weighting.optimal = weighting_cholesky(W, "Specified 'weighting_matrix'"), optimal
        steps = MomModeStep[]
        for (k, optimizer) in enumerate(options.optimizers)
            if optimizer == 0
                fval = f(x).fval
                iterations, fcount, exitflag, message = 0, 1, 0, "no minimization"
            else
                r = optimize(context, problem, optimizer, x, options, names; cmaes_rng = cmaes_rng)
                x, fval = collect(Float64, r.x), r.fval
                iterations, fcount, message = r.iterations, r.fcount, r.message
                exitflag = r isa NewratResult ? r.exitflag : r.retcode
            end
            @printf("\nStage %d Iteration %d: Value of minimized moment distance objective function: %12.10f.\n", stage, k, fval)
            nostd = fill(NaN, length(x))
            options.verbose &&
                estimation_result_table(results.names, x[iperm], nostd, "FREQUENTIST $(options.method) (STAGE $stage ITERATION $k) VERBOSE")
            push!(steps, MomModeStep(optimizer, x[iperm], fval, iterations, fcount, exitflag, String(message), nostd))
        end
        value = f(x)
        value.info1 == 0 ||
            error("method_of_moments: the model has no solution at the end of stage $stage: " * irf_matching_error_message(value.info1))
        model_moments = value.model_moments
        push!(results.stages, MomentsStage(name, weighting.Sw, optimal, steps, model_moments))
    end
    results.fval = fval
    return x
end

# the derivatives of the model's moments by two-sided finite differences (standard_errors.m); nothing, with a warning, if one can't be computed
function numerical_moments_jacobian(f, x::Vector{Float64}, nmoments::Int, options::MomOptions, names::Vector{String})
    n = length(x)
    D = fill(NaN, nmoments, n)
    h = options.se_tolx
    for k in 1:n
        xp, xm = copy(x), copy(x)
        xp[k] += h
        xm[k] -= h
        p, m = f(xp), f(xm)
        if p.info1 != 0 || m.info1 != 0
            why = p.info1 == 42 ? "due to hitting the upper bound" : m.info1 == 41 ? "due to hitting the lower bound" :
                  "(" * join(irf_matching_error_message.(filter(!=(0), unique([p.info1, m.info1]))), "; ") * ")"
            @warn "method_of_moments: Cannot compute the Jacobian using finite differences for parameter $(names[k]) $why - no standard errors available."
            return nothing
        end
        D[:, k] = (p.model_moments - m.model_moments) ./ (2 * h)
    end
    return D
end

"""
    moments_standard_errors(f, x, model_moments, data, weighting, options, names; jacobian = nothing) -> (std, covariance, D)

The standard errors of the estimates `x` (MATLAB's order), their asymptotic covariance matrix and the derivatives `D` of the model's moments by two-sided
finite differences of step `se_tolx`, or `jacobian`, the analytic ones (`analytic_standard_errors`); all `NaN` where a point of the differences has no solution or is outside the bounds. With an optimal weighting matrix
`inv(D'*W*D)/T`, otherwise `inv(D'*W*D)*D'*W*S*W*D*inv(D'*W*D)/T`, `S` the inverse of the optimal matrix at the model's moments.
Ported from matlab/+mom/standard_errors.m (Dynare 7.2).

As in MATLAB, those of SMM aren't corrected for the randomness of the simulation: the asymptotic covariance has the factor
`1 + 1/simulation_multiple`, which standard_errors.m looks for in a field that doesn't exist.
"""
function moments_standard_errors(f, x::Vector{Float64}, model_moments::Vector{Float64}, data::MomentsData, weighting::MomentWeighting,
                                 options::MomOptions, names::Vector{String}; jacobian::Union{Nothing, Matrix{Float64}} = nothing)
    n = length(x)
    if jacobian === nothing
        println("\nComputing standard errors using numerical derivatives of moments")
        D = numerical_moments_jacobian(f, x, length(model_moments), options, names)
        D === nothing && return fill(NaN, n), fill(NaN, n, n), fill(NaN, length(model_moments), n)
    else
        println("\nComputing standard errors using analytical derivatives of moments")
        D = jacobian
        missing_derivatives = findall(c -> any(isnan, c), eachcol(D))
        if !isempty(missing_derivatives)
            foreach(k -> println("No standard errors available for parameter $(names[k])"), missing_derivatives)
            @warn "There are NaN in the analytical Jacobian of Moments. Check your bounds and/or priors, or use a different optimizer."
            return fill(NaN, n), fill(NaN, n, n), D
        end
    end
    W = weighting.Sw' * weighting.Sw
    A = moments_inverse(D' * W * D)
    if weighting.optimal
        covariance = A ./ data.nobs
    else
        S = moments_inverse(optimal_weighting_matrix(data.m_data, model_moments, options.bartlett_kernel_lag))
        covariance = A * D' * W * S * W * D * A ./ data.nobs
    end
    return [v >= 0 ? sqrt(v) : NaN for v in diag(covariance)], covariance, D
end

"""
    moments_jtest(f, x, value, data, weighting, options) -> MomentsJTest or nothing

Hansen's test of the overidentifying restrictions at `x`, where the objective is `value`: the number of observations times the distance with the optimal weighting
matrix. `nothing` with as many moments as parameters. Ported from matlab/+mom/Jtest.m (Dynare 7.2).

As in MATLAB: the statistic of SMM is multiplied by `1 + 1/simulation_multiple`, and with `penalized_estimator` it includes the penalty when the last weighting matrix
is not the optimal one (then the objective is evaluated again), not otherwise. Leaves `weighting` as it is.
"""
function moments_jtest(f, x::Vector{Float64}, value::MomentsValue, data::MomentsData, weighting::MomentWeighting, options::MomOptions)
    df = length(data.data) - length(x)
    df > 0 || return nothing
    if weighting.optimal
        distance = value.Q
    else
        Sw = weighting.Sw
        try
            weighting.Sw = weighting_cholesky(optimal_weighting_matrix(data.m_data, value.model_moments, options.bartlett_kernel_lag),
                                              "the optimal weighting matrix of the J test")
            distance = f(x).fval
        finally
            weighting.Sw = Sw
        end
    end
    correction = options.method == "SMM" ? 1 + 1 / options.simulation_multiple : 1.0
    j_stat = data.nobs * correction * distance / options.weighting_matrix_scaling_factor
    p_val = isfinite(j_stat) ? 1 - chisqcdf(df, j_stat) : j_stat == Inf ? 0.0 : NaN
    @printf("\nValue of J-test statistic: %f\n", j_stat)
    @printf("p-value of J-test statistic: %f\n", p_val)
    return MomentsJTest(j_stat, df, p_val)
end

# the checks of run.m before the data, in its order; whether the parameters have priors
function check_gmm_smm_inputs(context::Context, options::MomOptions)
    ep = context.work.estimated_parameters
    method = options.method
    length(ep) == 0 && error("method_of_moments: You need to provide an 'estimated_params' block!")
    isempty(matched_moments(context)) &&
        error("method_of_moments: You need to provide a 'matched_moments' block for 'mom_method=$method'!")
    if method == "GMM"
        any(in((EstSDMeasurement, EstVarMeasurement, EstCorrMeasurement)), ep.parametertype) &&
            error("method_of_moments: GMM estimation does not support measurement error(s) yet. Please specify them as a structural shock!")
        any(!iszero, context.work.Sigma_m) &&
            @warn "method_of_moments: the calibrated measurement errors are ignored by GMM (as in MATLAB Dynare). Please specify them as a structural shock."
    end
    bayesian = check_mom_inputs(context, method)
    if options.mcmc_replic > 0
        bayesian && error("method_of_moments: mh_replic > 0 is not supported by Dynare.jl with mom_method = $method")
        println("Setting 'mh_replic=0' as you did not declare priors.")
    end
    return bayesian
end

"""
    gmm_smm_estimation!(context, options, statements, use_calibration; smm_shocks = nothing, optimize = irf_matching_optimize, cmaes_rng = Random.default_rng(),
                        ntasks = mode_search_default_ntasks()) -> MomentsResults

`method_of_moments` with `mom_method = GMM` or `SMM`: the parameters of `estimated_params` that bring the model's moments of the block `matched_moments` closest to
those of the data. Ported from matlab/+mom/run.m (Dynare 7.2). With priors, the penalized estimator. The parameters and the
covariance matrices of the shocks and of the measurement errors are left at the estimates. `statements`: those before the command in the `.mod` file.

`smm_shocks`: the standard normal numbers of SMM ([`SMMShocks`](@ref), before `bounded_shock_support`), for example MATLAB's; by default
[`smm_shocks`](@ref) draws them from `seed`.
"""
function gmm_smm_estimation!(context::Context, options::MomOptions, statements, use_calibration::Bool; smm_shocks::Union{Nothing, SMMShocks} = nothing,
                             optimize = irf_matching_optimize, cmaes_rng = Random.default_rng(), ntasks::Integer = mode_search_default_ntasks())
    method = options.method
    ep = context.work.estimated_parameters
    println("\n==== Method of Moments Estimation ($method) ====\n")
    bayesian = check_gmm_smm_inputs(context, options)
    options.nodisplay && (GRAPH_DISPLAY[] = false)
    data = moments_data(context, options)
    length(data.data) < length(ep) &&
        error("method_of_moments: There must be at least as many moments as parameters for a $method estimation!")
    names = String.(get_parameter_names(ep))
    results = MomentsResults(method = method, names = names, data = data)
    x0 = irf_matching_initial_values(context, use_calibration, bayesian, method)
    perm = matlab_parameter_order(ep)
    iperm = invperm(perm)
    isempty(options.mode_file) || (x0 = mom_mode_file(context, options, names, perm, x0))
    if bayesian
        options.penalized_estimator ||
            println("\nPriors were specified, but the penalized_estimator-option was not set.\n" *
                    "Dynare sets penalized_estimator to 1. Conducting $method with penalty.")
        results.penalty = moments_penalty_from_priors(ep)
        if options.plot_priors && !options.nograph
            append!(results.files, plot_priors(context = context, formats = options.graph_format).files)
        end
    elseif options.penalized_estimator
        println("Penalized estimation turned off as you did not declare priors")
    end
    lb, ub = moments_bounds(ep, options.prior_trunc, results.penalty, declared_bounds(context, statements))
    results.bounds = hcat(lb, ub)
    check_irf_matching_start(ep, x0, lb, ub, false)
    if method == "SMM"
        shocks = smm_shocks === nothing ? Dynare.smm_shocks(context, options, data.nobs) : smm_shocks
        check_smm_shocks(context, shocks, options, data.nobs)
        results.shocks = bounded_shocks(shocks, options.bounded_shock_support)
    end

    start = mode_search_steady_state_start(context)
    derivation_mode = moments_derivation_mode(context, options, x0)
    weighting = MomentWeighting(Matrix{Float64}(I, length(data.data), length(data.data)), false)
    problem = moments_problem(context, results, options, weighting, lb, ub; ntasks = ntasks, derivation_mode = derivation_mode)
    f = problem.values[1]
    first_value = f(x0[perm])
    if first_value.info1 != 0
        println("method_of_moments: Error in computing the objective function for initial parameter values")
        error("method_of_moments: " * irf_matching_error_message(first_value.info1))
    end
    @printf("Initial value of the moment objective function with %4.1f times identity weighting matrix: %6.4f \n\n",
            options.weighting_matrix_scaling_factor, first_value.fval)
    print_moments_settings(options, length(ep), length(data.data), bayesian)

    x = with_one_blas_thread(length(problem.values) > 1) do
        gmm_smm_mode!(results, context, problem, weighting, x0[perm], options; optimize = optimize, cmaes_rng = cmaes_rng)
    end
    value = f(x)
    jacobian = nothing
    if options.analytic_standard_errors
        g = moments_jacobian(y -> f(y[perm]), context, data, options; mode = derivation_mode, steady_state_start = start)
        jacobian = last(g(x[iperm]))[:, perm]
    end
    std, covariance, D = moments_standard_errors(f, x, value.model_moments, data, weighting, options, matlab_parameter_name.(names)[perm]; jacobian = jacobian)
    results.mode, results.std_at_mode = x[iperm], std[iperm]
    results.covariance, results.jacobian = covariance[iperm, iperm], D[:, iperm]
    results.Q, results.model_moments = value.Q, value.model_moments
    estimation_result_table(names, results.mode, results.std_at_mode, method)
    warn_moments_covariance(covariance, x, problem, matlab_parameter_name.(names)[perm])
    if options.mode_check
        results.mode_check = moments_mode_check(problem, results, ep, options)
        options.nograph || append!(results.files, plot_moments_mode_check(context, results, options))
    end
    results.J_test = moments_jtest(f, x, value, data, weighting, options)
    # the model at the estimates
    f(x)
    results.parameters = copy(results.mode)
    reset_steady_state_start!(context, start)
    options.noprint || print(moments_comparison_table(results))
    context.workspaces[:method_of_moments] = results
    println("\n==== Method of Moments Estimation ($method) Completed ====\n")
    return results
end

# one objective per parallel task, each on its own copy of the context, the first on the context itself; with analytic_jacobian its gradient, on the context itself
function moments_problem(context::Context, results::MomentsResults, options::MomOptions, weighting::MomentWeighting, lb, ub; ntasks::Integer = 1,
                         derivation_mode::Integer = 0)
    perm = matlab_parameter_order(context.work.estimated_parameters)
    iperm = invperm(perm)
    ensure_model_functions!(context)
    contexts = vcat([context], [deepcopy(context) for _ in 2:ntasks])
    values = Function[(f = moments_objective(c, results.data, options, weighting, lb, ub; penalty = results.penalty, shocks = results.shocks);
                       x -> f(x[iperm])) for c in contexts]
    gradient = nothing
    if options.analytic_jacobian
        start = mode_search_steady_state_start(context)
        g = moments_jacobian(y -> values[1](y[perm]), context, results.data, options; mode = derivation_mode, steady_state_start = start)
        gradient = function (x)
            y = x[iperm]
            value, D = g(y)
            return moments_gradient(value, D, y, results.data, weighting, options, results.penalty)[perm], value.info1 != 0
        end
    end
    return IRFMatchingProblem(perm, iperm, lb[perm], ub[perm], values, gradient)
end

function check_smm_shocks(context::Context, shocks::SMMShocks, options::MomOptions, nobs::Int)
    long = smm_periods(options, nobs)
    nx, ny = context.models[1].exogenous_nbr, length(context.work.observed_variables)
    size(shocks.structural) == (long + options.burnin, nx) ||
        error("method_of_moments: smm_shocks: the structural shocks must be a matrix $(long + options.burnin) × $nx, not $(join(size(shocks.structural), " × "))")
    size(shocks.measurement) == (long, ny) ||
        error("method_of_moments: smm_shocks: the measurement errors must be a matrix $long × $ny, not $(join(size(shocks.measurement), " × "))")
    return nothing
end

# check_hessian_at_the_mode.m, on the inverse of the covariance matrix (run.m)
function warn_moments_covariance(covariance, x, problem::IRFMatchingProblem, names)
    all(isfinite, covariance) && isposdef(Symmetric(covariance, :U)) && return nothing
    at_bound = findall(k -> abs(x[k] - problem.ub[k]) < 1e-10 || abs(x[k] - problem.lb[k]) < 1e-10, eachindex(x))
    @warn "method_of_moments: the covariance matrix of the estimated parameters is not positive definite. You should try to change the initial values of the " *
          "parameters using the estimated_params_init block, or use another optimization routine." *
          (isempty(at_bound) ? "" : " The following parameters are at the bound: $(join(names[at_bound], ", ")).")
    return nothing
end
