# Simulated annealing (Corana et al., 1987; Goffe, Ferrier and Rogers, 1994): mode_compute = 2 of estimation, opt_algo = 2 of osr.
#
# Ported from MATLAB Dynare 7.2 (GPL-3): matlab/optimization/simulated_annealing.m (E.G. Tsionas, 1995; Thomas Werner, 1995-2002; Giovanni
# Lombardo, 2002-2015; Dynare Team, 2015-2025), the case 2 of matlab/optimization/dynare_minimize_objective.m and options_.saopt of
# matlab/default_option_values.m (Dynare Team). Left out: the maximization (`maximizer_indicator`, 0 in Dynare).
#
# The routine draws uniform numbers only (`rand`), which MatlabTwister (csminwel.jl) reproduces: the search is MATLAB's, draw for draw.

"""
Options of simulated annealing, with the defaults of `options_.saopt` (matlab/default_option_values.m, Dynare 7.2):
`initial_temperature`; `rt`, the factor of the temperature; `ns`, the number of cycles over the parameters between two adjustments of the
steps; `nt`, the number of these adjustments before the temperature changes (so `ns*nt` times the number of parameters evaluations for each temperature);
`initial_step_length` and `step_length_c`, the coefficient of its adjustment, the same for all the parameters; `neps` and `tolfun`: the
search ends when the values at the end of the last `neps` temperatures and the best one are within `tolfun`; `maxiter`, the largest number of
*evaluations*; `verbosity` (0: nothing; 1: a summary for each temperature; 2: and each adjustment of the steps; 3: and each evaluation);
`summary`: the numbers of draws at the end are printed.
"""
Base.@kwdef struct AnnealingOptions
    neps::Int = 10
    rt::Float64 = 0.1
    maxiter::Float64 = 100000       # as MATLAB, numbers that needn't be integers
    tolfun::Float64 = 1e-8
    initial_temperature::Float64 = 15
    ns::Float64 = 10
    nt::Float64 = 10
    step_length_c::Float64 = 0.1
    initial_step_length::Float64 = 1
    verbosity::Float64 = 1
    summary::Bool = true
end

"""
    annealing_options_from_optim(optim; silent_optimizer = false, command = "estimation")

The options of simulated annealing with the keys of `optim` that `case 2` of matlab/optimization/dynare_minimize_objective.m reads
(Dynare 7.2): `neps`, `rt`, `MaxIter`, `TolFun`, `verbosity`, `initial_temperature`, `ns`, `nt`, `step_length_c` and
`initial_step_length`. A key MATLAB doesn't know gives a warning, as in MATLAB (whose text names another optimizer: "solveopt").
`command` is the name for the messages.
"""
function annealing_options_from_optim(optim::AbstractString; silent_optimizer::Bool = false, command::AbstractString = "estimation")
    kw = Dict{Symbol, Any}()
    fields = Dict("neps" => :neps, "rt" => :rt, "MaxIter" => :maxiter, "TolFun" => :tolfun, "verbosity" => :verbosity,
                  "initial_temperature" => :initial_temperature, "ns" => :ns, "nt" => :nt, "step_length_c" => :step_length_c,
                  "initial_step_length" => :initial_step_length)
    for (key, v) in (isempty(optim) ? Pair{String, Any}[] : read_key_value_string(optim))
        if haskey(fields, key)
            v isa Real || error("$command: optim: the value of $key must be a number (got '$v')")
            key == "neps" && !isinteger(v) && error("$command: optim: the value of neps must be an integer (got $v)")
            kw[fields[key]] = key == "neps" ? Int(v) : Float64(v)
        else
            @warn "simulated annealing: Unknown option ($key)!"
        end
    end
    silent_optimizer && (kw[:verbosity] = 0.0; kw[:summary] = false)
    return AnnealingOptions(; kw...)
end

"""
Result of simulated annealing: the best point `x` and its value `fval`, the number of evaluations (`iterations` and `fcount`, as
dynare_minimize_objective.m gives it twice), the exit flag `retcode` (0: the criteria are met; 1: `maxiter`) and `message`; the numbers of
`accepted` and `out_of_bounds` draws, the last `temperature` and `step_length`.
"""
struct AnnealingResult
    fval::Float64
    x::Vector{Float64}
    iterations::Int
    fcount::Int
    retcode::Int
    message::String
    accepted::Int
    out_of_bounds::Int
    temperature::Float64
    step_length::Vector{Float64}
end

"""
    matlab_uniform_stream!(context) -> MatlabTwister

MATLAB's global stream of uniform numbers for the optimizers of a `.mod` file, shared by its `osr` commands and the searches by simulated annealing of
`estimation`: a second search goes on where the first one stopped. It starts again from the seed of `set_dynare_seed` when that
seed has changed. Only MATLAB's default algorithm (`mt19937ar`) is reproduced: the others are replaced by it. The draws of
other commands, which come from Julia's generator, don't move this stream (they move MATLAB's).
"""
function matlab_uniform_stream!(context::Context)
    state = osr_state(context)
    streams = get(context.workspaces, :dynare_random_streams, nothing)
    seed = streams === nothing ? 0 : streams.seed
    if seed != state.seed
        state.seed = seed
        state.rng = MatlabTwister(mod(seed, 2^32))
    end
    return state.rng
end

"""
    annealing_bounds(bounds, n, huge_number) -> (lb, ub)

The bounds of simulated annealing (set_bounds_to_finite_values of dynare_minimize_objective.m): an infinite one is replaced by minus or
plus `huge_number` (`options_.huge_number`). `bounds`: a matrix with the lower and the upper bound of each parameter in its rows, or `nothing`
(`osr` without an `osr_params_bounds` block): infinite bounds.
"""
function annealing_bounds(bounds, n::Int, huge_number::Float64)
    limits = bounds === nothing || isempty(bounds) ? repeat([-Inf Inf], n) : Matrix{Float64}(bounds)
    size(limits) == (n, 2) || error("simulated annealing: the bounds must be a matrix with $n rows and 2 columns")
    return [isinf(l) ? -huge_number : l for l in limits[:, 1]], [isinf(u) ? huge_number : u for u in limits[:, 2]]
end

annealing_vector(v) = join(matlab_num2str.(v), "  ")

function annealing_print_start(names, lb, x0, ub, o)
    @printf("\nNumber of parameters= %d, initial temperatur= %4.3f \n", length(x0), o.initial_temperature)
    @printf("rt=  %4.3f; TolFun=  %4.3f; ns=  %4.3f;\n", o.rt, o.tolfun, o.ns)
    @printf("nt=  %4.3f; neps=  %4.3f; MaxIter=  %s\n", o.nt, o.neps, matlab_num2str(o.maxiter))
    @printf("Initial step length(vm): %4.3f; step_length_c: %4.3f\n", o.initial_step_length, o.step_length_c)
    @printf("%-20s  %-6s    %-6s    %-6s\n", "Name:", "LB;", "Start;", "UB;")
    for i in eachindex(x0)
        @printf("%-20s  %6.4f;   %6.4f;  %6.4f;\n", names[i], lb[i], x0[i], ub[i])
    end
end

function annealing_print_temperature(t, xopt, vm, fopt, nup, ndown, nrej, lnobds, nnew)
    half = (length(xopt) + 1) ÷ 2
    println("\nIntermediate results before next temperature reduction")
    println("current temperature         ", matlab_num2str(t))
    println("Min function value so far   ", matlab_num2str(-fopt))
    println("Total moves                 ", nup + ndown + nrej)
    println("Downhill                    ", nup)
    println("Accepted uphill             ", ndown)
    println("Rejected uphill             ", nrej)
    println("Trials out of bounds        ", lnobds)
    println("New minima this temperature ", nnew)
    println("Current optimal x1           ", annealing_vector(xopt[1:half]))
    println("Current optimal x2           ", annealing_vector(xopt[half+1:end]))
    println("Strength(vm)                ", annealing_vector(vm), "\n")
end

"""
    simulated_annealing(f, x0, lb, ub, options = AnnealingOptions(); rng = MatlabTwister(0), names = ...) -> AnnealingResult

Minimizes `f` from `x0` between the finite bounds `lb` and `ub` by simulated annealing. `f(x)` returns the value, or a tuple whose first element is the
value (Dynare gives this optimizer the objective without the penalty that csminwel gets); it may be `Inf` or NaN, but such a point is
never accepted from one with a value. Ported from matlab/optimization/simulated_annealing.m and the case 2 of
matlab/optimization/dynare_minimize_objective.m (Dynare 7.2).

One parameter moves at a time, by a uniform draw within its step length; a point outside the bounds is replaced by a uniform draw between them. A better point is
accepted, a worse one with the probability `exp(-difference/temperature)`. Every temperature starts from the best point so far.
`rng` is the source of the uniform draws ([`MatlabTwister`](@ref): MATLAB's; an `AbstractRNG` or a function `n -> draws`
can be given instead). `names`: the names of the parameters for the messages.

As in MATLAB:
- `maxiter` counts evaluations, and the last one is not used even if it is the best;
- the adjustment of the steps after `ns` cycles makes them longer above 60 per cent of accepted points and shorter below 40.

Where MATLAB prints a message and then stops because its caller misses the results (a start outside the bounds, a temperature that isn't
positive), the message is the error.
"""
function simulated_annealing(f, x0::AbstractVector{<:Real}, lb::AbstractVector{<:Real}, ub::AbstractVector{<:Real},
                             options::AnnealingOptions = AnnealingOptions(); rng = MatlabTwister(0), names = ["x$i" for i in eachindex(x0)])
    n = length(x0)
    ns, nt, c, tolfun, verbosity = options.ns, options.nt, options.step_length_c, options.tolfun, options.verbosity
    verbosity != 0 && annealing_print_start(names, lb, x0, ub, options)
    t = options.initial_temperature
    t <= 0 && error("simulated annealing: The initial temperature is not positive. Reset the variable t")
    (any(x0 .> ub) || any(x0 .< lb)) && error("simulated annealing: Initial condition out of bounds")
    draw() = only(matlab_rand(rng, 1))
    # the search maximizes minus the objective
    evaluate(y) = -Float64(first(f(copy(y))))
    x = Vector{Float64}(x0)
    xp = zeros(n)
    vm = fill(options.initial_step_length, n)
    accepted, out_of_bounds, evaluations = 0, 0, 0
    nacp = zeros(Int, n)
    fstar = fill(1e20, max(options.neps, 1))
    fx = evaluate(x)
    evaluations += 1
    xopt, fopt = copy(x), fx
    fstar[1] = fx
    fp = NaN
    function finish(retcode, message)
        options.summary && @printf("Accepted draws = %d\nTotal draws = %d\nOut of bounds draws = %d\n", accepted, evaluations, out_of_bounds)
        return AnnealingResult(-fopt, xopt, evaluations, evaluations, retcode, message, accepted, out_of_bounds, t, vm)
    end
    if verbosity > 1
        println("\ninitial x    ", annealing_vector(x), "\ninitial f    ", matlab_num2str(-fx))
    end
    while true     # a temperature
        nup = nrej = nnew = ndown = lnobds = 0
        m = 1
        while m <= nt
            j = 1
            while j <= ns
                for h in 1:n
                    for i in 1:n
                        xp[i] = i == h ? x[i] + (draw()*2 - 1)*vm[i] : x[i]
                        if xp[i] < lb[i] || xp[i] > ub[i]
                            xp[i] = lb[i] + (ub[i] - lb[i])*draw()
                            lnobds += 1
                            out_of_bounds += 1
                            verbosity >= 3 && evaluations > 1 &&
                                println("\nCurrent x    ", annealing_vector(x), "\nCurrent f    ", matlab_num2str(-fx), "\nTrial x      ",
                                        annealing_vector(xp), "\nPoint rejected since out of bounds")
                        end
                    end
                    fp = evaluate(xp)
                    evaluations += 1
                    verbosity >= 3 &&
                        println("Current x    ", annealing_vector(x), "\nCurrent f   ", matlab_num2str(-fx), "\nTrial x     ",
                                annealing_vector(xp), "\nResulting f ", matlab_num2str(-fp))
                    if evaluations >= options.maxiter
                        message = "Too many function evaluations; consider increasing optim.MaxIter or optim.TolFun or decreasing optim.nt or optim.rt. These results are likely to be poor"
                        (verbosity != 0 || options.summary) && println("\n", message)
                        return finish(1, message)
                    end
                    if fp >= fx
                        verbosity >= 3 && println("point accepted")
                        copyto!(x, xp)
                        fx = fp
                        accepted += 1
                        nacp[h] += 1
                        nup += 1
                        if fp > fopt
                            verbosity >= 3 && println("new optimum")
                            copyto!(xopt, xp)
                            fopt = fp
                            nnew += 1
                        end
                    elseif draw() < exp((fp - fx)/t)
                        verbosity >= 3 && println("though higher, point accepted")
                        copyto!(x, xp)
                        fx = fp
                        accepted += 1
                        nacp[h] += 1
                        ndown += 1
                    else
                        nrej += 1
                        verbosity >= 3 && println("higher point rejected")
                    end
                end
                j += 1
            end
            # steps for which about half of the points are accepted
            for i in 1:n
                ratio = nacp[i]/ns
                if ratio > 0.6
                    vm[i] = vm[i]*(1 + c*(ratio - 0.6)/0.4)
                elseif ratio < 0.4
                    vm[i] = vm[i]/(1 + c*((0.4 - ratio)/0.4))
                end
                vm[i] > ub[i] - lb[i] && (vm[i] = ub[i] - lb[i])
            end
            verbosity >= 2 &&
                println("intermediate results after step length adjustment\nnew step length(vm)  ", annealing_vector(vm),
                        "\ncurrent optimal x    ", annealing_vector(xopt), "\ncurrent x            ", annealing_vector(x))
            fill!(nacp, 0)
            m += 1
        end
        verbosity >= 1 && annealing_print_temperature(t, xopt, vm, fopt, nup, ndown, nrej, lnobds, nnew)
        fstar[1] = fx
        if fopt - fstar[1] <= tolfun && !any(v -> abs(fx - v) > tolfun, fstar)
            message = "SA achieved termination criteria."
            verbosity >= 1 && println(message)
            return finish(0, message)
        end
        t = options.rt*t
        for i in length(fstar):-1:2
            fstar[i] = fstar[i-1]
        end
        fx = fopt
        copyto!(x, xopt)
    end
end

# the options of the command estimation: the temperatures are printed only with 'verbosity' in optim, as with its other optimizers
# (MATLAB prints them by default)
function estimation_annealing_options(optim::AbstractString)
    asked = !isempty(optim) && any(p -> p.first == "verbosity" && p.second != 0, read_key_value_string(optim))
    return annealing_options_from_optim(optim; silent_optimizer = !asked)
end

"""
    posterior_mode_annealing!(context, initialvalue, observations, varobs; options = AnnealingOptions(verbosity = 0, summary = false),
                              rng = matlab_uniform_stream!(context), ntasks = mode_search_default_ntasks())

The posterior mode search of `estimation` with `mode_compute = 2`: simulated annealing ([`simulated_annealing`](@ref)) from `initialvalue`, on
the parameters in MATLAB's order (as newrat), within the bounds that MATLAB gives it ([`mode_search_bounds`](@ref), the infinite ones
replaced by `huge_number`). The value is `Inf` where there is no solution (dsge_likelihood.m), without a penalty. The search is serial. The mode, its
standard deviations and covariance (the inverse of MATLAB's hessian.m Hessian, which matlab/estimation/dynare_estimation_1.m computes
after it as after csminwel, Dynare 7.2) and the Laplace approximation are stored as for newrat, the Hessian evaluated by `ntasks`
parallel tasks. The draws are MATLAB's ([`matlab_uniform_stream!`](@ref)).
"""
function posterior_mode_annealing!(context, initialvalue, observations, varobs;
                                   options = AnnealingOptions(verbosity = 0, summary = false), rng = matlab_uniform_stream!(context),
                                   ntasks::Integer = mode_search_default_ntasks())
    ep = context.work.estimated_parameters
    start = mode_search_steady_state_start(context)
    f = newrat_objective(context, observations, varobs; steady_state_start = start)
    perm = matlab_parameter_order(ep)
    iperm = invperm(perm)
    f_matlab_order = x -> f(x[iperm])
    lb, ub = annealing_bounds(hcat(mode_search_bounds(context)...)[perm, :], length(perm), current_huge_number(context))
    _, hessian = mode_search_workers(context, observations, varobs, f_matlab_order, iperm, ntasks; start = start)
    return with_one_blas_thread(ntasks > 1) do
        res = simulated_annealing(f_matlab_order, Float64.(collect(initialvalue))[perm], lb, ub, options; rng = rng,
                                  names = matlab_parameter_name.(get_parameter_names(ep))[perm])
        mode = res.x[iperm]
        (res, posterior_mode_after_search!(context, mode, observations, varobs; workers = hessian,
                                           steady_state_start = start)...)
    end
end
