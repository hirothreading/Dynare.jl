# Dynare's own simplex optimizer (Nelder-Mead with restarts): mode_compute = 8 of estimation, opt_algo = 8 of osr.
# Ported from Dynare 7.2 (Dynare Team, GPL-3+): matlab/optimization/simplex_optimization_routine.m, the simplex branch
# (case 8) of matlab/optimization/dynare_minimize_objective.m and the options_.simplex of matlab/default_option_values.m.
#
# MATLAB's routine calls the objective itself, not penalty_objective_function.m: the value at a point without solution is that
# of the objective (Inf for dsge_likelihood.m, 1e8 for osr.objective), without the penalty info(4). The objective here is a
# function `f(x)` returning `(value, nopenalty)`, MATLAB's first and third outputs.

"""
Options of the simplex optimizer, with the defaults of `options_.simplex` (matlab/default_option_values.m, Dynare 7.2):
`tolerance_x`, `tolerance_f`, `maxiter`, `maxfcall` (`nothing`: `maxfcallfactor` times the number of parameters),
`delta_factor` (the size of the initial simplex, relative to the start), `verbose`. `maxiter` and `maxfcall` hold for each of the
three rounds of the search, not for the whole.

The other fields are those of the routine that no option of Dynare sets: the coefficients of the reflection (`rho`), the
expansion (`chi`), the contraction (`psi`) and the shrinking (`sigma`), whether each is drawn at random at every
iteration (`randomize_*`), and the search along the expansion direction (`optimize_expansion`).
"""
Base.@kwdef struct SimplexOptions
    tolerance_x::Float64 = 1e-4
    tolerance_f::Float64 = 1e-4
    maxiter::Float64 = 10000        # as MATLAB, a number that needn't be an integer (Inf: no limit)
    maxfcallfactor::Float64 = 500
    maxfcall::Union{Nothing, Float64} = nothing
    delta_factor::Float64 = 0.05
    verbose::Bool = false
    rho::Float64 = 1.0
    chi::Float64 = 2.0
    psi::Float64 = 0.5
    sigma::Float64 = 0.5
    randomize_rho::Bool = false
    randomize_chi::Bool = false
    randomize_psi::Bool = false
    randomize_sigma::Bool = false
    optimize_expansion::Bool = true
    max_no_improvements::Union{Nothing, Float64} = nothing   # nothing: 10 times the number of parameters
end

"""
    simplex_options_from_optim(optim)

The options of the simplex optimizer with the keys of `optim` that `case 8` of
matlab/optimization/dynare_minimize_objective.m reads (Dynare 7.2): `MaxIter`, `TolFun`, `TolX`, `MaxFunEvals`,
`MaxFunEvalFactor`, `InitialSimplexSize` and `verbosity`. A key MATLAB doesn't know gives a warning, as in MATLAB.
"""
function simplex_options_from_optim(optim::AbstractString)
    kw = Dict{Symbol, Any}()
    isempty(optim) && return SimplexOptions()
    for (key, v) in read_key_value_string(optim)
        if key == "MaxIter"
            kw[:maxiter] = optim_number(key, v)
        elseif key == "TolFun"
            kw[:tolerance_f] = optim_number(key, v)
        elseif key == "TolX"
            kw[:tolerance_x] = optim_number(key, v)
        elseif key == "MaxFunEvals"
            kw[:maxfcall] = optim_number(key, v)
        elseif key == "MaxFunEvalFactor"
            kw[:maxfcallfactor] = optim_number(key, v)
        elseif key == "InitialSimplexSize"
            kw[:delta_factor] = optim_number(key, v)
        elseif key == "verbosity"
            kw[:verbose] = optim_number(key, v) != 0
        else
            @warn "simplex: Unknown option ($key)!"
        end
    end
    return SimplexOptions(; kw...)
end

"""
Result of the simplex optimizer: MATLAB's outputs `x, fval, exitflag, iter_count_total, func_count_total, message` (`retcode` is the
exit flag: 1, or 0 when the last round ended by `maxiter` or `maxfcall`).
"""
struct SimplexResult
    fval::Float64
    x::Vector{Float64}
    iterations::Int
    fcount::Int
    retcode::Int
    message::String
end

# MATLAB's eps and max: NaN for an infinite number, and NaN left out of the maximum
matlab_eps(x) = isfinite(x) ? eps(x) : NaN
matlab_max(a, b) = isnan(a) ? b : isnan(b) ? a : max(a, b)

# MATLAB's num2str of a number
function matlab_num2str(x::Real)
    isfinite(x) || return isnan(x) ? "NaN" : x > 0 ? "Inf" : "-Inf"
    isinteger(x) && return @sprintf("%.0f", x)
    digits = clamp(floor(Int, log10(abs(x))) + 5, 5, 16)
    return Printf.format(Printf.Format("%.$(digits)g"), Float64(x))
end

# MATLAB's sort of the vertices: stable, -0 equal to 0, NaN at the end
function simplex_sort!(v, fv)
    p = sortperm(fv; lt = (a, b) -> a < b || (isnan(b) && !isnan(a)), alg = MergeSort)
    fv .= fv[p]
    v .= v[:, p]
    return nothing
end

"""
    simplex_initialization(f, point, point_score, delta, zero_delta) -> (v, fv, delta, fcount)

Ported from the subfunction of matlab/optimization/simplex_optimization_routine.m (Dynare 7.2), with `check_delta = 1`: the
simplex around `point` whose vertex `j + 1` has the element `j` multiplied by `1 + delta[j]` (`zero_delta` in the place of a
zero), sorted by the value of the objective. A step to a point without solution is divided by 1.1 until there is one.

Difference from MATLAB: MATLAB divides `delta[j]` also where the element is zero and `zero_delta` is the step, so that it tries the
same point for ever. Here `zero_delta` is divided.
"""
function simplex_initialization(f, point::Vector{Float64}, point_score::Float64, delta::Union{Float64, Vector{Float64}}, zero_delta::Float64)
    fcount = 0
    n = length(point)
    v = zeros(n, n + 1)
    v[:, 1] = point
    fv = zeros(n + 1)
    fv[1] = point_score
    delta = delta isa Float64 ? fill(delta, n) : copy(delta)
    for j in 1:n
        while true
            y = copy(point)
            y[j] = y[j] != 0 ? (1 + delta[j])*y[j] : zero_delta
            v[:, j+1] = y
            fv[j+1], nopenalty = f(y)
            fcount += 1
            nopenalty && break
            if point[j] != 0
                delta[j] = delta[j]/1.1
            else
                zero_delta = zero_delta/1.1
            end
        end
    end
    simplex_sort!(v, fv)
    return v, fv, delta, fcount
end

const SIMPLEX_HEADER = "#Iter.      #FnCalls.   Best Value      Worst Value     Norm(f)        Norm(x)        Move"

# the line of an iteration, in MATLAB's formats
function simplex_print_iteration(iteration, func_count, f1, fend, critF, critX, move)
    iter_, fval_ = rpad(iteration, 10), rpad(func_count, 10)
    if isfinite(fend) && isfinite(f1)
        a = fend >= 0 && f1 > 0 ? " " : "  "
        b = fend < 0 ? "  " : " "
        @printf("%s  %s%s%12.7E%s%12.7E  %12.7E  %12.7E  %s\n", iter_, fval_, a, f1, b, fend, critF, critX, move)
    elseif isfinite(f1)
        @printf("%s  %s  %12.7E                                 %12.7E  %s\n", iter_, fval_, f1, critX, move)
    else
        @printf("%s  %s                                         %12.7E  %s\n", iter_, fval_, critX, move)
    end
    return nothing
end

"""
    simplex_optimization_routine(f, x0, options = SimplexOptions(); rng = MatlabTwister(0)) -> SimplexResult

Ported from matlab/optimization/simplex_optimization_routine.m (Dynare 7.2): minimizes `f` (`x -> (value, nopenalty)`, see the top
of this file) from `x0` by a Nelder-Mead search in at most three rounds. A round ends when the simplex and its values
are smaller than the tolerances, after `maxiter` iterations or `maxfcall` evaluations, or after more than `max_no_improvements`
iterations without improvement (the last round then goes on); the next one starts from a new simplex around the best point. An expansion that improves goes on along
its direction by steps of 2 per cent. `rng` is the source of the random coefficients of the `randomize_*` options (unused otherwise).

As in MATLAB:
- once a round has been too slow (`tooslow`), the flag stays: the rounds after it make one iteration each;
- where the point 1 per cent beyond the expansion isn't better than the expansion, the vertex becomes that point or a shorter
  step, even if the expansion itself was better;
- a limit on the evaluations is tested by equality at the end of an iteration: a search that jumps over it stops without another
  round.

Difference from MATLAB: a zero element of the start ([`simplex_initialization`](@ref)).
"""
function simplex_optimization_routine(f, x0::AbstractVector{Float64}, options::SimplexOptions = SimplexOptions(); rng = MatlabTwister(0))
    iter_count_total = 0
    func_count_total = 0
    verbose = options.verbose
    n = length(x0)                    # number_of_variables
    max_func_calls = options.maxfcall === nothing ? options.maxfcallfactor*n : options.maxfcall
    max_iterations = options.maxiter
    x_tolerance = options.tolerance_x
    f_tolerance = options.tolerance_f
    rho, chi, psi, sigma = options.rho, options.chi, options.psi, options.sigma
    lambda_rho, lambda_chi = 1/rho, 1/chi
    DELTA = options.delta_factor
    zero_delta = DELTA/200
    max_no_improvements = options.max_no_improvements === nothing ? 10.0*n : options.max_no_improvements

    evaluate(x) = (func_count_total += 1; Float64(f(x)[1]))
    initialize(point, score, delta) = begin
        v, fv, delta, fcount = simplex_initialization(f, point, score, delta, zero_delta)
        func_count_total += fcount
        v, fv, delta
    end
    restarted() = verbose && print("(Re)Start with a lager simplex based on the best current values for the control variables.\n\n", SIMPLEX_HEADER, "\n")
    announce(s) = verbose && print("\n", s, "\n\n")

    verbose && println("\nSimplex initialization...")
    initial_score, nopenalty = f(copy(x0))
    func_count_total += 1
    if !nopenalty
        println("Cannot initialize the simplex with the provided initial guess.\n")
        error("simplex_optimization_routine:: Initial condition is wrong!")
    end
    v, fv, delta = initialize(collect(x0), Float64(initial_score), DELTA)
    verbose && print("Done!\n\nObjective function value: ", matlab_num2str(fv[1]), "\n\n")
    func_count = n + 1
    iter_count = 1

    no_improvements = 0
    simplex_iterations = 1
    max_simplex_algo_iterations = 3
    simplex_algo_iterations = 1
    best_point = v[:, 1]
    best_point_score = fv[1]
    convergence = false
    tooslow = false
    iter_no_improvement_break = 0
    max_no_improvement_break = 1
    verbose && println(SIMPLEX_HEADER)
    critF = 1.0
    critX = 1.0

    while func_count < max_func_calls && iter_count < max_iterations && simplex_algo_iterations <= max_simplex_algo_iterations
        # the criteria of the previous iteration
        if critF <= matlab_max(f_tolerance, 10*matlab_eps(fv[1])) && critX <= matlab_max(x_tolerance, 10*matlab_eps(maximum(view(v, :, 1))))
            convergence = true
        end
        if critX <= x_tolerance^2 && critF > 1
            tooslow = true
        end
        options.randomize_rho && (rho = -log(only(matlab_rand(rng, 1)))/lambda_rho)
        options.randomize_chi && (chi = -log(only(matlab_rand(rng, 1)))/lambda_chi)
        options.randomize_psi && (psi = only(matlab_rand(rng, 1)))
        options.randomize_sigma && (sigma = only(matlab_rand(rng, 1)))
        # reflection
        xbar = v[:, 1]                # the average of the n best points
        for j in 2:n
            xbar .+= view(v, :, j)
        end
        xbar ./= n
        vend = v[:, n+1]
        xr = xbar .+ rho .* (xbar .- vend)
        fxr = evaluate(xr)
        func_count += 1
        if fxr < fv[1]
            xe = xbar .+ (rho*chi) .* (xbar .- vend)
            fxe = evaluate(xe)
            func_count += 1
            if fxe < fxr
                if options.optimize_expansion
                    # the best expansion, by steps of 2 per cent up or down
                    xeee_old = xbar .+ (rho*chi*1.01) .* (xbar .- vend)
                    fxeee_old = evaluate(xeee_old)
                    func_count += 1
                    up = fxeee_old < fxe
                    weight = up ? rho*chi*1.02 : rho*chi
                    while true
                        weight = up ? 1.02*weight : weight/1.02
                        xeee = xbar .+ weight .* (xbar .- vend)
                        fxeee = evaluate(xeee)
                        func_count += 1
                        (fxeee < fxeee_old && -(fxeee - fxeee_old) > f_tolerance*10*fxeee_old) || break
                        fxeee_old = fxeee
                        xeee_old = xeee
                    end
                    xe = xeee_old
                    fxe = fxeee_old
                    move = "expand-opt"
                else
                    move = "expand"
                end
                v[:, n+1] = xe
                fv[n+1] = fxe
            else
                v[:, n+1] = xr
                fv[n+1] = fxr
                move = "reflect-1"
            end
        elseif fxr < fv[n]
            v[:, n+1] = xr
            fv[n+1] = fxr
            move = "reflect-0"
        else
            if fxr < fv[n+1]
                xc = (1 + psi*rho) .* xbar .- (psi*rho) .* vend
                fxc = evaluate(xc)
                accept = fxc <= fxr
                move = accept ? "contract outside" : "shrink"
            else
                xc = (1 - psi) .* xbar .+ psi .* vend
                fxc = evaluate(xc)
                accept = fxc < fv[n+1]
                move = accept ? "contract inside" : "shrink"
            end
            func_count += 1
            if accept
                v[:, n+1] = xc
                fv[n+1] = fxc
            else
                for j in 2:n+1
                    x = v[:, 1] .+ sigma .* (v[:, j] .- v[:, 1])
                    v[:, j] = x
                    fv[j] = evaluate(x)
                end
                func_count += n
            end
        end
        simplex_sort!(v, fv)
        critF = NaN
        critX = NaN
        for j in 2:n+1
            critF = matlab_max(critF, abs(fv[1] - fv[j]))
            for i in 1:n
                critX = matlab_max(critX, abs(v[i, j] - v[i, 1]))
            end
        end
        if verbose
            simplex_iterations % 50 == 0 && println("\n", SIMPLEX_HEADER)
            simplex_print_iteration(simplex_iterations, func_count, fv[1], fv[n+1], critF, critX, move)
        end
        iter_count += 1
        iter_count_total += 1
        simplex_iterations += 1
        no_improvements = abs(best_point_score - fv[1]) < f_tolerance ? no_improvements + 1 : 0
        best_point = v[:, 1]
        best_point_score = fv[1]
        if no_improvements > max_no_improvements
            announce("NO SIGNIFICANT IMPROVEMENT AFTER $no_improvements ITERATIONS!")
            delta = delta .* 1.05
            v, fv, delta = initialize(best_point, best_point_score, delta)
            restarted()
            no_improvements = 0
            func_count += n
            iter_count += 1
            iter_count_total += 1
            iter_no_improvement_break += 1
            simplex_iterations += 1
        end
        if func_count == max_func_calls || iter_count == max_iterations || iter_no_improvement_break == max_no_improvement_break || convergence || tooslow
            v, fv, delta = initialize(best_point, best_point_score, DELTA)
            if func_count == max_func_calls
                announce("MAXIMUM NUMBER OF OBJECTIVE FUNCTION CALLS EXCEEDED ($(matlab_num2str(max_func_calls)))!")
            elseif iter_count == max_iterations
                announce("MAXIMUM NUMBER OF ITERATIONS EXCEEDED ($(matlab_num2str(max_iterations)))!")
            elseif iter_no_improvement_break == max_no_improvement_break
                announce("MAXIMUM NUMBER OF SIMPLEX REINITIALIZATION EXCEEDED ($max_no_improvement_break)!")
                iter_no_improvement_break = 0
                if simplex_algo_iterations == max_simplex_algo_iterations
                    max_no_improvements = Inf   # the last round goes on until convergence
                    continue
                end
            elseif tooslow
                announce("CONVERGENCE NOT ACHIEVED AFTER $simplex_iterations ITERATIONS! IMPROVING TOO SLOWLY!")
            else
                announce("CONVERGENCE ACHIEVED AFTER $simplex_iterations ITERATIONS!")
            end
            simplex_algo_iterations < max_simplex_algo_iterations || break
            # the next round
            delta = delta .* 1.05
            v, fv, delta = initialize(best_point, best_point_score, delta)
            restarted()
            convergence = false
            no_improvements = 0
            func_count = n
            iter_count = 1
            simplex_iterations += 1
            simplex_algo_iterations += 1
        end
    end

    calls = func_count >= max_func_calls
    iterations = iter_count >= max_iterations
    message = calls || iterations ? "" : "The function converged to a solution x."
    calls && (message *= "Maximum number of objective function calls has been exceeded!")
    iterations && (message *= "Maximum number of iterations has been exceeded!")
    verbose && println(message)
    return SimplexResult(fv[1], v[:, 1], iter_count_total, func_count_total, calls || iterations ? 0 : 1, message)
end

"""
    posterior_mode_simplex!(context, initialvalue, observations, varobs; options = SimplexOptions(),
                            ntasks = mode_search_default_ntasks())

The posterior mode search of `estimation` with `mode_compute = 8`: Dynare's simplex optimizer
([`simplex_optimization_routine`](@ref)) from `initialvalue`, on the parameters in MATLAB's order (as newrat). The search is
serial. The mode, its standard deviations and covariance (the inverse of MATLAB's hessian.m Hessian, which
matlab/estimation/dynare_estimation_1.m computes after it as after csminwel) and the Laplace approximation are stored as for
newrat, the Hessian evaluated by `ntasks` parallel tasks.
"""
function posterior_mode_simplex!(context, initialvalue, observations, varobs; options = SimplexOptions(),
                                 ntasks::Integer = mode_search_default_ntasks())
    start = mode_search_steady_state_start(context)
    f = newrat_objective(context, observations, varobs; steady_state_start = start)
    perm = matlab_parameter_order(context.work.estimated_parameters)
    iperm = invperm(perm)
    f_matlab_order = x -> f(x[iperm])
    objective = simplex_objective(f_matlab_order)
    _, hessian = mode_search_workers(context, observations, varobs, f_matlab_order, iperm, ntasks; start = start)
    return with_one_blas_thread(ntasks > 1) do
        res = simplex_optimization_routine(objective, Float64.(collect(initialvalue))[perm], options)
        mode = res.x[iperm]
        (res, posterior_mode_after_search!(context, mode, observations, varobs; workers = hessian,
                                           steady_state_start = start)...)
    end
end

# an objective of newrat (value, info(1), info(4), ...) as the simplex sees dsge_likelihood.m: Inf and the exit flag 0 where there is
# no solution
simplex_objective(f) = x -> (out = f(x); (out[1], out[2] == 0))
