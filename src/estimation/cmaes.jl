# CMA-ES, the evolution strategy with covariance matrix adaptation: the optimizer of mode_compute = 9 and opt_algo = 9.
#
# Ported from MATLAB Dynare 7.2 (GPL-3): matlab/optimization/cmaes.m (version 3.60.beta, Nikolaus Hansen, 2001-2012; Dynare
# Team, 2012-2025), the case 9 of matlab/optimization/dynare_minimize_objective.m and options_.cmaes of
# matlab/default_option_values.m (Dynare Team).
#
# Only what a call by Dynare can reach is here. Left out: the options that neither Dynare nor `optim` sets (Restarts, noise handling,
# active CMA, EvalParallel, DiagonalOnly, StopFunEvals, StopIter, DiffMinChange, ...), the output files, the plots, the resumption of a
# saved run and the file signals.par, with which a user can stop MATLAB's search.

"""
    CmaesOptions

Options of [`cmaes`](@ref), with the defaults of matlab/default_option_values.m (`options_.cmaes`) and cmaes.m (Dynare 7.2):
`maxiter` (`nothing`: `1e3*(N+5)^2/sqrt(population size)`), `maxfunevals`, `tolfun` (range of the values of the last generations),
`tolx` (standard deviations of the search), `verbose` (messages at the start, every 10 generations and at the end).
"""
Base.@kwdef struct CmaesOptions
    maxiter::Union{Nothing, Float64} = nothing
    maxfunevals::Float64 = Inf
    tolfun::Float64 = 1e-7
    tolx::Float64 = 1e-7
    verbose::Bool = true
end

"""
    cmaes_options_from_optim(optim; silent_optimizer = false, command = "estimation")

The options of [`cmaes`](@ref) with the keys of `optim` that the case 9 of dynare_minimize_objective.m reads (Dynare 7.2): `MaxIter`,
`MaxFunEvals`, `TolFun`, `TolX`, `verbosity` (0: silent; another value changes nothing), `SaveFiles` (no effect: this port writes no
file, and neither does MATLAB, where another value than 0 doesn't turn the files on) and `CMAESResume` (1 raises an error: a saved run can't be
resumed). A key MATLAB doesn't know gives a warning, as in MATLAB. `command` is the name for the messages.
"""
function cmaes_options_from_optim(optim::AbstractString; silent_optimizer::Bool = false, command::AbstractString = "estimation")
    kw = Dict{Symbol, Any}()
    number(key, v) = v isa Real ? Float64(v) : error("$command: optim: the value of $key must be a number (got '$v')")
    for (key, v) in (isempty(optim) ? Pair{String, Any}[] : read_key_value_string(optim))
        if key == "MaxIter"
            kw[:maxiter] = number(key, v)
        elseif key == "MaxFunEvals"
            kw[:maxfunevals] = number(key, v)
        elseif key == "TolFun"
            kw[:tolfun] = number(key, v)
        elseif key == "TolX"
            kw[:tolx] = number(key, v)
        elseif key == "verbosity"
            number(key, v) == 0 && (kw[:verbose] = false)
        elseif key == "SaveFiles"
            number(key, v)
        elseif key == "CMAESResume"
            number(key, v) == 1 && error("$command: optim: 'CMAESResume' = 1 (cmaes) is not supported")
        else
            @warn "cmaes: Unknown option ($key)!"
        end
    end
    silent_optimizer && (kw[:verbose] = false)
    return CmaesOptions(; kw...)
end

"""
    CmaesResult

The result of [`cmaes`](@ref), what dynare_minimize_objective.m takes from cmaes.m: the best point `x` of the whole search and its
value `fval` (cmaes.m's `bestever`), the number of generations `iterations`, the number of evaluations `fcount` (those that
returned NaN are not counted), the return code `retcode` (1: `tolfun` or `tolx`; 2: `warnconditioncov` alone; -1: any other
reason) and `message`, the stopping criteria met, separated by spaces.
"""
struct CmaesResult
    fval::Float64
    x::Vector{Float64}
    iterations::Int
    fcount::Int
    retcode::Int
    message::String
end

"""
    cmaes_draw!(z, rng, B)

Fills `z` with the next vector of independent standard normal draws of [`cmaes`](@ref). `B` holds the eigenvectors of the covariance matrix
of the search; the new point is `xmean + sigma*B*Diagonal(d)*z`, `d` the square roots of the eigenvalues. A random number generator doesn't
need `B`. The parity test does: the signs of eigenvectors, and the basis when eigenvalues are equal, depend on the
LAPACK library, so that MATLAB's `z` gives MATLAB's point only with MATLAB's `B`; `B*z` doesn't depend on it.
"""
cmaes_draw!(z::AbstractVector{Float64}, rng::AbstractRNG, B::AbstractMatrix{Float64}) = randn!(rng, z)

"""
    cmaes_initial_sigma(bounds) -> H0

The initial standard deviation of each parameter, as the case 9 of dynare_minimize_objective.m sets it: 0.2 times the distance between
the bounds (the rows of `bounds`), 0.01 without two finite bounds, the largest ones reduced until the ratio of the largest to the smallest is at
most 1e6.
"""
function cmaes_initial_sigma(bounds::AbstractMatrix{Float64})
    H0 = [isfinite(u - l) ? (u - l)*0.2 : 0.01 for (l, u) in eachrow(bounds)]
    # (MATLAB's loop doesn't end if one of them is zero)
    any(iszero, H0) && error("cmaes: the lower and the upper bound of a parameter are equal")
    any(<(0), H0) && error("cmaes: the lower bound of a parameter is greater than its upper bound")
    while maximum(H0)/minimum(H0) > 1e6
        largest = maximum(H0)
        H0[H0 .== largest] .= 0.9*largest
    end
    return H0
end

# myrange of cmaes.m: MATLAB's max and min leave NaN out (the histories start with NaN)
function cmaes_range(vs...)
    lo, hi = Inf, -Inf
    n = 0
    for v in vs, x in v
        isnan(x) && continue
        lo, hi = min(lo, x), max(hi, x)
        n += 1
    end
    return n == 0 ? NaN : hi - lo
end

# MATLAB's median, to the last bit: the middle of two values is a + (b - a)/2
function cmaes_median(v)
    s = sort(v)
    n = length(s)
    isodd(n) && return s[(n + 1) ÷ 2]
    a, b = s[n ÷ 2], s[n ÷ 2 + 1]
    return a == b ? a : a + (b - a)/2
end

# myprctile of cmaes.m, for sorted values and one percentile
function cmaes_percentile(sorted, p)
    n = length(sorted)
    p <= 100*(0.5/n) && return sorted[1]
    p >= 100*((n - 0.5)/n) && return sorted[n]
    available(i) = 100*(i - 0.5)/n
    i = findlast(i -> p > available(i), 1:n)
    return sorted[i] + (sorted[i+1] - sorted[i])*(p - available(i))/(available(i+1) - available(i))
end

# MATLAB's mod for a divisor that isn't an integer: 0 when the ratio is an integer up to rounding
function cmaes_mod(x::Real, y::Real)
    q = x/y
    return abs(q - round(q)) <= eps(q) ? 0.0 : x - floor(q)*y
end

"""
    cmaes(f, x0, bounds = nothing, options = CmaesOptions(); rng = Random.default_rng(), trace = nothing) -> CmaesResult

Minimizes `f` from `x0` with CMA-ES. `f(x)` returns the value, or a tuple whose first element is the value (the other elements are not
used: Dynare gives this optimizer the objective without the penalty that csminwel gets). `bounds`: a matrix with the lower and the upper bound of
each parameter in its rows, or `nothing`. The points that `f` gets, and the result, are always within the bounds.

`f` may return `Inf`. Where it returns NaN another point is drawn at once, without end if all the values are NaN (a warning every
100 draws), as in MATLAB.

Ported from matlab/optimization/cmaes.m as called by the case 9 of matlab/optimization/dynare_minimize_objective.m (Dynare 7.2); see the
top of this file for what is left out. The search is random: `rng` is an `AbstractRNG` or any source of draws with a method of
[`cmaes_draw!`](@ref). MATLAB's normal draws can't be reproduced, so a search ends at MATLAB's optimum only up to the tolerances.
`trace`, if given, is called at the end of each generation with its state (a named tuple; its arrays are used again by the next one).
"""
function cmaes(f, x0::AbstractVector{<:Real}, bounds::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
               options::CmaesOptions = CmaesOptions(); rng = Random.default_rng(), trace = nothing)
    N = length(x0)
    N == 0 && error("Initial search point, and problem dimension, not determined")
    # cmaes.m keeps the covariance matrix diagonal from this size on
    N >= 1000 && error("cmaes: 1000 parameters or more are not supported")
    limits = bounds === nothing || isempty(bounds) ? repeat([-Inf Inf], N) : Matrix{Float64}(bounds)
    size(limits) == (N, 2) || error("cmaes: the bounds must be a matrix with $N rows and 2 columns")
    lb, ub = limits[:, 1], limits[:, 2]
    insigma = cmaes_initial_sigma(limits)
    verbose = options.verbose
    objective(x) = Float64(first(f(x)))
    # (as MATLAB, a NaN coordinate stays)
    clip(x, i) = x < lb[i] ? lb[i] : x > ub[i] ? ub[i] : x

    # selection
    lambda = 4 + floor(Int, 3*log(N))
    mu = lambda ÷ 2
    weights = log(mu + 0.5) .- log.(1:mu)
    mueff = sum(weights)^2/sum(abs2, weights)
    weights ./= sum(weights)
    # adaptation
    cc = (4 + mueff/N)/(N + 4 + 2*mueff/N)
    cs = (mueff + 2)/(N + mueff + 3)
    ccov1 = 2/((N + 1.3)^2 + mueff)
    ccovmu = min(1 - ccov1, 2*(mueff - 2 + 1/mueff)/((N + 2)^2 + mueff))
    damps = 1 + 2*max(0, sqrt((mueff - 1)/(N + 1)) - 1) + cs
    chiN = sqrt(N)*(1 - 1/(4*N) + 1/(21*N^2))
    # stopping criteria
    maxiter = something(options.maxiter, 1e3*(N + 5)^2/sqrt(lambda))
    tolupx = 1e3*maximum(insigma)
    tolhistfun = 1e-11

    # state
    xmean = Vector{Float64}(x0)
    xold = copy(xmean)
    sigma = maximum(insigma)
    pc, ps = zeros(N), zeros(N)
    diagD = insigma/maximum(insigma)
    diagC = diagD.^2
    B = Matrix{Float64}(I, N, N)
    BD = Matrix(Diagonal(diagD))
    C = Matrix(Diagonal(diagC))
    hist = fill(NaN, 10 + ceil(Int, 3*10*N/lambda))
    histbest, histmedian = Float64[], Float64[]
    maxhist = 120 + ceil(30*N/lambda)

    # boundaries
    bounded = any(>(-Inf), lb) || any(<(Inf), ub)
    isbounded = findall((lb .> -Inf) .| (ub .< Inf))
    maxdx = bounded ? (ub .- lb)./2 : fill(Inf, N)
    bnd_weights = zeros(N)
    dfithist = [1.0]
    validfitval = false
    iniphase = true
    if bounded
        x_in = [clip(xmean[i], i) for i in 1:N]
        x_in == xmean || @warn "cmaes: Initial point was out of bounds, corrected"
        xmean = x_in
        # (the case of the longer warning of cmaes.m on SIGMA: the reduction of cmaes_initial_sigma)
        any(i -> isfinite(ub[i] - lb[i]) && insigma[i] < (ub[i] - lb[i])*0.2, 1:N) &&
            @warn "cmaes: the widths of the bounds are very different: the initial standard deviation is much smaller than the widest ones"
    end

    counteval, countevalNaN = 0, 0
    best_x, best_f = copy(xmean), Inf
    hist[1] = objective(copy(xmean))
    counteval += 1
    hist[1] < best_f && (best_f = hist[1])
    verbose && @printf("  n=%d: (%d,%d)-CMA-ES(mu_eff=%.1f)\n", N, mu, lambda, mueff)

    arz, arx, arxvalid = zeros(N, lambda), zeros(N, lambda), zeros(N, lambda)
    arpos = zeros(N, mu)
    raw = zeros(lambda)
    equal_generations = zeros(Int, 10 + N)
    stopflag = String[]
    countiter = 0
    evals = counteval
    while isempty(stopflag)
        countiter += 1
        # new points; another one where the value is NaN
        for k in 1:lambda
            tries = 0
            z, x, xv = view(arz, :, k), view(arx, :, k), view(arxvalid, :, k)
            while true
                cmaes_draw!(z, rng, B)
                mul!(x, BD, z)
                x .= xmean .+ sigma.*x
                for i in 1:N
                    xv[i] = clip(x[i], i)
                end
                raw[k] = objective(xv[:])
                isnan(raw[k]) || break
                tries += 1
                countevalNaN += 1
                tries % 100 == 0 && @warn "cmaes: $tries NaN objective function values at evaluation $counteval"
            end
            counteval += 1
        end

        # penalty of the points outside the bounds
        sel = copy(raw)
        meanC = sum(diagC)/N
        if bounded
            sorted = sort(raw)
            val = (cmaes_percentile(sorted, 75) - cmaes_percentile(sorted, 25))/N/meanC/sigma^2
            if !isfinite(val)
                verbose && @warn "cmaes: Non-finite fitness range" maxlog = 1
                val = maximum(dfithist)
            elseif val == 0       # all the points are out of the bounds
                val = minimum(x for x in dfithist if x > 0)
            elseif !validfitval   # the first sensible value
                empty!(dfithist)
                validfitval = true
            end
            length(dfithist) < 20 + (3*N)/lambda || popfirst!(dfithist)
            push!(dfithist, val)
            outside = [xmean[i] < lb[i] ? -1 : xmean[i] > ub[i] ? 1 : 0 for i in 1:N]
            if any(!iszero, outside)
                if iniphase
                    w = 2.0002*cmaes_median(dfithist)
                    for i in isbounded
                        bnd_weights[i] = w/(diagC[i]/meanC)
                    end
                    validfitval && countiter > 2 && (iniphase = false)
                end
                # larger weights where the mean is far outside and moves away
                for i in 1:N
                    outside[i] == 0 && continue
                    tx = xmean[i] - clip(xmean[i], i)
                    if abs(tx) > 3*max(1, sqrt(N)/mueff)*sigma*sqrt(diagC[i]) && sign(tx) == sign(xmean[i] - xold[i])
                        bnd_weights[i] *= 1.2^min(1, mueff/10/N)
                    end
                end
            end
            for k in 1:lambda
                sel[k] += sum(bnd_weights[i]*(arxvalid[i, k] - arx[i, k])^2 for i in 1:N)
            end
        end

        # sort (equal values in the order of the draws)
        idx = sortperm(raw; alg = MergeSort, lt = <)
        idxsel = sortperm(sel; alg = MergeSort, lt = <)
        raw_sorted, sel_sorted = raw[idx], sel[idxsel]
        pop!(hist)
        pushfirst!(hist, raw_sorted[1])
        if !(length(histbest) < maxhist || (countiter % 5 == 0 && length(histbest) < 2e4))
            pop!(histbest)
            pop!(histmedian)
        end
        pushfirst!(histbest, raw_sorted[1])
        pushfirst!(histmedian, cmaes_median(raw_sorted))

        # new mean
        parents = view(idxsel, 1:mu)
        copyto!(xold, xmean)
        xmean = arx[:, parents]*weights
        zmean = arz[:, parents]*weights

        # evolution paths
        ps = (1 - cs)*ps + sqrt(cs*(2 - cs)*mueff)*(B*zmean)
        hsig = norm(ps)/sqrt(1 - (1 - cs)^(2*countiter))/chiN < 1.4 + 2/(N + 1)
        pc = (1 - cc)*pc + hsig*(sqrt(cc*(2 - cc)*mueff)/sigma)*(xmean - xold)

        # covariance matrix
        arpos .= (view(arx, :, parents) .- xold)./sigma
        C = (1 - ccov1 - ccovmu + (1 - hsig)*ccov1*cc*(2 - cc))*C + ccov1*(pc*pc') + ccovmu*(arpos*(weights.*arpos'))
        diagC = diag(C)

        # step size
        sigma *= exp(min(1, (norm(ps)/chiN - 1)*cs/damps))

        # eigenvalues and eigenvectors
        negative = false
        if ccov1 + ccovmu > 0 && cmaes_mod(countiter, 1/(ccov1 + ccovmu)/N/10) < 1
            C = Matrix(Symmetric(C, :U))
            all(isfinite, C) || error("cmaes: the covariance matrix of the search is not finite")
            values, B = LinearAlgebra.LAPACK.syev!('V', 'U', copy(C))
            minimum(values) <= 0 && push!(stopflag, "warnconditioncov")
            maximum(values) > 1e14*minimum(values) && push!(stopflag, "warnconditioncov")
            # a negative eigenvalue (rounding) stops the search; its square root is imaginary in MATLAB
            negative = values[1 + countiter % N] < 0
            diagD = sqrt.(abs.(values))
            BD = B.*diagD'
        end

        # sigma and C to the same order of magnitude
        if sigma > 1e10*maximum(diagD)
            fac = sigma/maximum(diagD)
            sigma /= fac
            pc *= fac
            diagD *= fac
            C *= fac^2
            BD = B.*diagD'
            diagC *= fac^2
        end

        # numerical errors
        any(i -> sigma*sqrt(diagC[i]) > maxdx[i], 1:N) && (sigma = minimum(maxdx[i]/sqrt(diagC[i]) for i in 1:N))
        any(i -> xmean[i] == xmean[i] + 0.2*sigma*sqrt(diagC[i]), 1:N) && push!(stopflag, "warnnoeffectcoord")
        axis = 1 + countiter % N
        !negative && all(i -> xmean[i] == xmean[i] + 0.1*sigma*BD[i, axis], 1:N) && push!(stopflag, "warnnoeffectaxis")
        # equal values: MATLAB's rule is more than a third of the last generations, but its record of them starts with zeros, so that
        # the first time stops the search during the first 3*(10 + N) generations
        if sel_sorted[1] == sel_sorted[1 + ceil(Int, 0.1 + lambda/4)]
            pushfirst!(equal_generations, countiter)
            pop!(equal_generations)
            equal_generations[end] > countiter - 3*length(equal_generations) && push!(stopflag, "equalfunvals")
        end
        countiter > 2 && cmaes_range(hist, sel_sorted[1]) == 0 && push!(stopflag, "warnequalfunvalhist")

        # the best point so far
        evals = counteval
        if hist[1] < best_f
            best_f = hist[1]
            best_x = arxvalid[:, idx[1]]
        end

        # stopping criteria
        raw_sorted[1] == -Inf && push!(stopflag, "fitness")
        counteval >= options.maxfunevals && push!(stopflag, "maxfunevals")
        countiter >= maxiter && push!(stopflag, "maxiter")
        all(i -> sigma*max(abs(pc[i]), sqrt(diagC[i])) < options.tolx, 1:N) && push!(stopflag, "tolx")
        any(c -> sigma*sqrt(c) > tolupx, diagC) && push!(stopflag, "tolupx")
        sigma*maximum(diagD) == 0 && push!(stopflag, "bug")
        countiter > 2 && cmaes_range(sel_sorted, hist) <= options.tolfun && push!(stopflag, "tolfun")
        countiter >= length(hist) && cmaes_range(hist) <= tolhistfun && push!(stopflag, "tolhistfun")
        l = length(histbest) ÷ 3
        if countiter > N*(5 + 100/lambda) && length(histbest) > 100 &&
           cmaes_median(view(histmedian, 1:l)) >= cmaes_median(view(histmedian, length(histmedian)-l:length(histmedian))) &&
           cmaes_median(view(histbest, 1:l)) >= cmaes_median(view(histbest, length(histbest)-l:length(histbest)))
            push!(stopflag, "stagnation")
        end

        trace === nothing || trace((; countiter, counteval, countevalNaN, sigma, raw = raw_sorted[1], sel = sel_sorted[1],
                                    best = best_f, xmean, diagC, weights = bnd_weights))
        if verbose
            (countiter == 1 || countiter % 100 == 0) &&
                println("Iterat, #Fevals:   Function Value    (median,worst) |Axis Ratio|idx:Min SD idx:Max SD")
            if countiter < 3 || countiter % 10 == 0 || !isempty(stopflag)
                sd = sigma*sqrt.(diagC)
                @printf("%5d , %6d : %.13e +(%.0e,%.0e) | %4.2e | %2d:%.1e %2d:%.1e\n", countiter, counteval, hist[1],
                        cmaes_median(raw_sorted) - hist[1], raw_sorted[end] - hist[1], maximum(diagD)/minimum(diagD),
                        argmin(sd), minimum(sd), argmax(sd), maximum(sd))
            end
        end
    end

    # the mean of the last generation may be better than the best point
    x_end = [clip(xmean[i], i) for i in 1:N]
    f_end = objective(copy(x_end))
    if f_end < best_f
        best_x, best_f = x_end, f_end
    end
    if verbose
        println("#Fevals:   bestever.f     | stopflag")
        @printf("%7d: %.11e | %s\n", counteval + 1, best_f, join(stopflag, " "))
    end
    retcode = "tolfun" in stopflag || "tolx" in stopflag ? 1 : all(==("warnconditioncov"), stopflag) ? 2 : -1
    return CmaesResult(best_f, best_x, countiter, evals + 1, retcode, join(stopflag, " "))
end

# the options of the command estimation: the generations are printed only with 'verbosity' in optim, as with its other optimizers
# (MATLAB prints them by default)
function estimation_cmaes_options(optim::AbstractString)
    asked = !isempty(optim) && any(p -> p.first == "verbosity" && p.second != 0, read_key_value_string(optim))
    return cmaes_options_from_optim(optim; silent_optimizer = !asked)
end

"""
    posterior_mode_cmaes!(context, initialvalue, observations, varobs; options = CmaesOptions(), rng = Random.default_rng(),
                          trace = nothing, ntasks = mode_search_default_ntasks())

The posterior mode search of `estimation` with `mode_compute = 9`: CMA-ES ([`cmaes`](@ref)) from `initialvalue`, on the parameters in
MATLAB's order (as newrat), within the bounds that MATLAB gives it ([`mode_search_bounds`](@ref)). The value is `Inf` where there is no solution
(dsge_likelihood.m), without a penalty. The search is serial. The mode, its standard deviations and covariance (the inverse of MATLAB's
hessian.m Hessian, which matlab/estimation/dynare_estimation_1.m computes after it as after csminwel, Dynare 7.2) and the Laplace
approximation are stored as for newrat, the Hessian evaluated by `ntasks` parallel tasks.

`rng` is the source of the draws (see [`cmaes`](@ref)): by default Julia's default generator, which every run of a `.mod` file seeds and
`set_dynare_seed` changes, so that the same file gives the same mode. MATLAB's draws can't be reproduced.
"""
function posterior_mode_cmaes!(context, initialvalue, observations, varobs; options = CmaesOptions(), rng = Random.default_rng(),
                               trace = nothing, ntasks::Integer = mode_search_default_ntasks())
    start = mode_search_steady_state_start(context)
    f = newrat_objective(context, observations, varobs; steady_state_start = start)
    perm = matlab_parameter_order(context.work.estimated_parameters)
    iperm = invperm(perm)
    f_matlab_order = x -> f(x[iperm])
    bounds = hcat(mode_search_bounds(context)...)[perm, :]
    _, hessian = mode_search_workers(context, observations, varobs, f_matlab_order, iperm, ntasks; start = start)
    return with_one_blas_thread(ntasks > 1) do
        res = cmaes(f_matlab_order, Float64.(collect(initialvalue))[perm], bounds, options; rng = rng, trace = trace)
        mode = res.x[iperm]
        (res, posterior_mode_after_search!(context, mode, observations, varobs; workers = hessian,
                                           steady_state_start = start)...)
    end
end
