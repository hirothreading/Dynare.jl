# The csminwel optimizer (mode_compute = 4) and the `optim` option of the estimation command.
# Ported from Dynare 7.2's matlab/optimization/ (Dynare Team, GPL-3+; csminwel is Christopher
# Sims' optimizer): csminwel1.m, numgrad2.m, numgrad3.m, numgrad3_.m, numgrad5.m, numgrad5_.m, the csminwel and newrat branches of
# dynare_minimize_objective.m and matlab/utilities/general/read_key_value_string.m. csminit1.m and
# bfgsi1.m are shared with newrat (newrat.jl).
#
# The objective is a function `f(x)` returning `(fval, info1, info4, dlik)` as for newrat (see
# newrat.jl); csminwel uses the value and, through penalty_objective_function, the penalty.

"""
    read_key_value_string(s)

Ported from matlab/utilities/general/read_key_value_string.m (Dynare 7.2): the key-value pairs
of an `optim = (...)` option, as a vector of `key => value`. `s` is the option as the
preprocessor writes it in the JSON (`''MaxIter'',200,''TolFun'',1e-5`: quotes doubled). A value
that is a number or `true`/`false` (MATLAB's `str2num`) is returned as a `Float64`; any other
value as the string without its quotes (and without the brackets of a `'(...)'` sublist).
"""
function read_key_value_string(s::AbstractString)
    s = replace(s, "''" => "'")
    s = replace(s, r",\s*" => ",")
    count(==('('), s) == count(==(')'), s) ||
        error("read_key_value_string: The number of opening and closing brackets does not match!")
    # commas inside a '(...)' sublist don't separate pairs
    commas = Int[]
    depth = 0
    for (i, c) in pairs(s)
        if c == '(' && i > 1 && s[prevind(s, i)] == '\''
            depth += 1
        elseif c == ')' && depth > 0 && i < lastindex(s) && s[nextind(s, i)] == '\''
            depth -= 1
        elseif c == ',' && depth == 0
            push!(commas, i)
        end
    end
    iseven(length(commas)) && error("read_key_value_string: Wrong number of Key-Value pairs!")
    bounds = vcat(0, commas, lastindex(s) + 1)
    items = [strip(s[bounds[k]+1:bounds[k+1]-1]) for k in 1:length(bounds)-1]
    pairs_ = Pair{String, Any}[]
    for k in 1:2:length(items)
        key = strip(items[k], '\'')
        v = items[k+1]
        value = if v == "true"
            1.0
        elseif v == "false"
            0.0
        elseif (x = tryparse(Float64, v)) !== nothing
            x
        elseif startswith(v, "'(") && endswith(v, ")'")
            String(v[3:end-2])
        else
            String(strip(v, '\''))
        end
        push!(pairs_, String(key) => value)
    end
    return pairs_
end

optim_number(key, v) = v isa Real ? Float64(v) :
    error("estimation: optim: the value of $key must be a number (got '$v')")

"""
    newrat_options_from_optim(optim; analytic_derivation = false)

The options of newrat (mode_compute = 5) with the keys of `optim` that the newrat branch of
matlab/optimization/dynare_minimize_objective.m reads (Dynare 7.2): `MaxIter`, `TolFun`,
`TolGstep`, `verbosity`, and `Hessian` (1, the default), `robust` (false), `SaveFiles` (0) and
`TolGstepRel` (NaN): other values of these four are not ported and raise an error. A key MATLAB
doesn't know gives a warning, as in MATLAB. With `analytic_derivation`, `TolFun` is by default 1e-7
(`options_.newrat.tolerance.f_analytic`) and `Hessian` can only be 0.
"""
function newrat_options_from_optim(optim::AbstractString; analytic_derivation::Bool = false)
    o = analytic_derivation ? NewratOptions(tolerance_f = 1e-7) : NewratOptions()
    isempty(optim) && return o
    kw = Dict{Symbol, Any}(f => getfield(o, f) for f in fieldnames(NewratOptions))
    for (key, v) in read_key_value_string(optim)
        if key == "MaxIter"
            kw[:maxiter] = Int(optim_number(key, v))
        elseif key == "TolFun"
            kw[:tolerance_f] = optim_number(key, v)
        elseif key == "TolGstep"
            kw[:gstep_tolerance] = optim_number(key, v)
        elseif key == "verbosity"
            kw[:verbose] = optim_number(key, v) != 0
        elseif key == "Hessian"
            analytic_derivation && optim_number(key, v) != 0 &&
                error("newrat: analytic_derivation is incompatible with numerical Hessian. Using analytic Hessian")
            analytic_derivation || optim_number(key, v) == 1 ||
                error("estimation: optim: 'Hessian' = $v (newrat's outer-product or mixed Hessian) is not supported yet (only 1)")
        elseif key == "robust"
            optim_number(key, v) == 0 || error("estimation: optim: 'robust' = true (newrat) is not supported yet")
        elseif key == "SaveFiles"
            optim_number(key, v) == 0 || error("estimation: optim: 'SaveFiles' = $v (newrat) is not supported yet (only 0)")
        elseif key == "TolGstepRel"
            error("estimation: optim: 'TolGstepRel' (newrat) is not supported yet")
        else
            @warn "newrat: Unknown option ($key)!"
        end
    end
    return NewratOptions(; kw...)
end

"""
Options of csminwel (mode_compute = 4), with the defaults of matlab/default_option_values.m and
dynare_minimize_objective.m (Dynare 7.2): `H0` the initial inverse Hessian (`1e-4 I`), `crit`
(`options_.csminwel.tolerance.f`), `nit` (`options_.csminwel.maxiter`), the numerical gradient
`method` (`options_.gradient_method`, 2: numgrad2.m; 3, 5, 13, 15: see [`numgrad`](@ref)) and its step `epsilon`
(`options_.gradient_epsilon`).
"""
Base.@kwdef struct CsminwelOptions
    H0::Union{Nothing, Matrix{Float64}} = nothing   # nothing: 1e-4 I
    crit::Float64 = 1e-7
    nit::Int = 1000
    method::Int = 2
    epsilon::Float64 = 1e-6
    verbose::Bool = false
end

"""
    csminwel_options_from_optim(optim, n)

The options of csminwel with the keys of `optim` that the csminwel branch of
dynare_minimize_objective.m reads (Dynare 7.2): `MaxIter`, `TolFun`, `NumgradEpsilon`,
`verbosity`, `InitialInverseHessian` (a string MATLAB evaluates: here `eye(n)*c`, `c*eye(n)` or
a number `c` times the identity), `NumgradAlgorithm` (2, 3, 5, 13 or 15: [`numgrad`](@ref)) and
`SaveFiles` (0 only). A key MATLAB doesn't know gives a warning, as in MATLAB.
"""
function csminwel_options_from_optim(optim::AbstractString, n::Integer)
    kw = Dict{Symbol, Any}()
    isempty(optim) && return CsminwelOptions()
    for (key, v) in read_key_value_string(optim)
        if key == "MaxIter"
            kw[:nit] = Int(optim_number(key, v))
        elseif key == "TolFun"
            kw[:crit] = optim_number(key, v)
        elseif key == "NumgradEpsilon"
            kw[:epsilon] = optim_number(key, v)
        elseif key == "verbosity"
            kw[:verbose] = optim_number(key, v) != 0
        elseif key == "NumgradAlgorithm"
            optim_number(key, v) in (2, 3, 5, 13, 15) ||
                error("estimation: optim: 'NumgradAlgorithm' = $v (csminwel): Unknown method for gradient evaluation! (the values are 2, 3, 5, 13 and 15)")
            kw[:method] = Int(v)
        elseif key == "SaveFiles"
            optim_number(key, v) == 0 || error("estimation: optim: 'SaveFiles' = $v (csminwel) is not supported yet (only 0)")
        elseif key == "InitialInverseHessian"
            kw[:H0] = csminwel_initial_inverse_hessian(v, n)
        else
            @warn "csminwel: Unknown option ($key)!"
        end
    end
    return CsminwelOptions(; kw...)
end

function csminwel_initial_inverse_hessian(v, n)
    v isa Real && return Float64(v) * Matrix{Float64}(I, n, n)
    number = raw"([0-9.]+(?:[eE][-+]?[0-9]+)?)"
    s = replace(String(v), r"\s" => "")
    for re in (Regex("^eye\\((\\d+)\\)\\*$number\$"), Regex("^$number\\*eye\\((\\d+)\\)\$"))
        m = match(re, s)
        m === nothing && continue
        k, c = occursin(r"^eye", s) ? (parse(Int, m[1]), parse(Float64, m[2])) : (parse(Int, m[2]), parse(Float64, m[1]))
        k == n || error("estimation: optim: 'InitialInverseHessian' is $k × $k, the number of estimated parameters is $n")
        return c * Matrix{Float64}(I, n, n)
    end
    error("estimation: optim: 'InitialInverseHessian' = '$v' is not supported yet (only eye(n)*c or c*eye(n))")
end

"""
    numgrad2(f, f0, x, penalty, epsilon; workers = nothing)

Ported from matlab/optimization/numgrad2.m (Dynare 7.2): forward differences of the penalized
objective with step `epsilon`. Returns `(g, badg)`. With `workers` (an [`FDWorkers`](@ref)), the
`n` evaluations are made in parallel, then combined as in the serial code (same result).
"""
function numgrad2(f, f0, x, penalty, epsilon; workers = nothing)
    fd_parallel(workers, length(x)) && return numgrad2_parallel(f0, x, penalty, epsilon, workers)
    x = copy(x)
    n = length(x)
    g = zeros(n)
    badg = false
    for i in 1:n
        xiold = x[i]
        x[i] = x[i] + epsilon
        fh, _, _ = newrat_penalty_objective(f, x, penalty)
        g0 = (fh - f0) / epsilon
        if abs(g0) < 1e15
            g[i] = g0
        else
            g[i] = 0.0
            badg = true
        end
        x[i] = xiold
    end
    return g, badg
end

function numgrad2_parallel(f0, x, penalty, epsilon, workers)
    n = length(x)
    fh = zeros(n)
    logs = fd_run!(n, workers) do i, g
        xi = copy(x)
        xi[i] = x[i] + epsilon
        fh[i], _, _ = newrat_penalty_objective(g, xi, penalty)
    end
    fd_record!(workers, logs)
    g = zeros(n)
    badg = false
    for i in 1:n
        g0 = (fh[i] - f0) / epsilon
        if abs(g0) < 1e15
            g[i] = g0
        else
            g[i] = 0.0
            badg = true
        end
    end
    return g, badg
end

"""
    numgrad(method, f, f0, x, penalty, epsilon; workers = nothing, verbose = false)

The numerical gradient of the penalized objective that csminwel1.m's `get_num_grad` calls for the value `method` of
`NumgradAlgorithm` (`options_.gradient_method`). Returns `(g, badg)`. Ported from matlab/optimization/ (Dynare 7.2):

- 2: numgrad2.m, forward differences ([`numgrad2`](@ref));
- 3: numgrad3.m, `(f(x+h) - f(x-h)) / 2h`;
- 5: numgrad5.m, `(8(f(x+h) - f(x-h)) + f(x-2h) - f(x+2h)) / 12h`;
- 13: numgrad3_.m, as 3, but 0 where `f0` is below both values;
- 15: numgrad5_.m, as 5, but 0 where the values increase on both sides of `x`. numgrad5_.m doesn't put a parameter back to its value
  after its derivative: the derivatives of the parameters after it are taken with it at `x - 2h` (a fault of Dynare's, reproduced: with
  `h = 1e-6` it changes the gradient little).

numgrad3_.m prints a message for each zero derivative: here with `verbose` only. With `workers` (an [`FDWorkers`](@ref)), the evaluations
are made in parallel, then combined as in the serial code (same result).
"""
function numgrad(method::Integer, f, f0, x, penalty, epsilon; workers = nothing, verbose::Bool = false)
    method == 2 && return numgrad2(f, f0, x, penalty, epsilon; workers = workers)
    method in (3, 5, 13, 15) || error("csminwel1: Unknown method for gradient evaluation!")
    n = length(x)
    h = epsilon
    steps = method in (3, 13) ? (h, -h) : (h, -h, 2 * h, -2 * h)
    # the points, in MATLAB's order
    points = Vector{Float64}[]
    y = collect(Float64, x)
    for i in 1:n
        for s in steps
            p = copy(y)
            p[i] = y[i] + s
            push!(points, p)
        end
        method == 15 && (y[i] += last(steps))
    end
    values = zeros(length(points))
    if fd_parallel(workers, length(points))
        logs = fd_run!(length(points), workers) do k, g
            values[k], _, _ = newrat_penalty_objective(g, points[k], penalty)
        end
        fd_record!(workers, logs)
    else
        for (k, p) in enumerate(points)
            values[k], _, _ = newrat_penalty_objective(f, p, penalty)
        end
    end
    g = zeros(n)
    badg = false
    for i in 1:n
        v = view(values, (i-1)*length(steps)+1:i*length(steps))
        g0 = if method in (3, 13)
            (v[1] - v[2]) / (2 * h)
        else
            (8 * (v[1] - v[2]) + v[4] - v[3]) / (12 * h)
        end
        if (method == 13 && f0 < v[1] && f0 < v[2]) || (method == 15 && f0 < v[1] < v[3] && f0 < v[2] < v[4])
            verbose && @printf("Gradient w.r.t. parameter number %3d (x=%16.8f,h=%16.8f): set to 0 (f0=%16.8f,g0=%16.8f)\n", i, x[i], h, f0, g0)
            g0 = 0.0
        end
        if abs(g0) < 1e15
            g[i] = g0
        else
            g[i] = 0.0
            badg = true
        end
    end
    return g, badg
end

"The evaluations that csminwel1.m counts for a gradient of `n` parameters ([`numgrad`](@ref))."
numgrad_count(method::Integer, n::Integer) = method == 2 ? n : method in (3, 13) ? 2n : 4n

"""
    MatlabTwister(seed = 0)

MATLAB's `rand` with `rng(seed, 'twister')`: the Mersenne Twister MT19937 (Matsumoto and
Nishimura's mt19937ar, `init_genrand`, MATLAB's seed 0 being 5489) and its 53-bit doubles
(`genrand_res53`). csminwel1 uses it for the random perturbation of its "cliff" branch, so that a
run draws MATLAB's numbers (MATLAB Dynare starts estimation with seed 0).
"""
mutable struct MatlabTwister
    mt::Vector{UInt32}
    mti::Int
end
function MatlabTwister(seed::Integer = 0)
    s = seed == 0 ? UInt32(5489) : UInt32(seed)
    mt = Vector{UInt32}(undef, 624)
    mt[1] = s
    for i in 2:624
        mt[i] = UInt32(1812433253) * (mt[i-1] ⊻ (mt[i-1] >> 30)) + UInt32(i - 1)
    end
    return MatlabTwister(mt, 625)
end
function genrand_int32!(r::MatlabTwister)
    mt = r.mt
    if r.mti > 624
        for kk in 1:624
            y = (mt[kk] & 0x80000000) | (mt[mod1(kk + 1, 624)] & 0x7fffffff)
            mt[kk] = mt[mod1(kk + 397, 624)] ⊻ (y >> 1) ⊻ (isodd(y) ? 0x9908b0df : 0x00000000)
        end
        r.mti = 1
    end
    y = mt[r.mti]
    r.mti += 1
    y ⊻= y >> 11
    y ⊻= (y << 7) & 0x9d2c5680
    y ⊻= (y << 15) & 0xefc60000
    y ⊻= y >> 18
    return y
end
function matlab_rand(r::MatlabTwister)
    a = genrand_int32!(r) >> 5
    b = genrand_int32!(r) >> 6
    return (Float64(a) * 67108864.0 + Float64(b)) * (1.0 / 9007199254740992.0)
end
matlab_rand(r::MatlabTwister, n::Integer) = [matlab_rand(r) for _ in 1:n]
matlab_rand(r::AbstractRNG, n::Integer) = rand(r, n)
# any other source of draws: a function of the number of draws
matlab_rand(r, n::Integer) = r(n)

"Result of csminwel1: MATLAB's outputs `fh, xh, gh, H, itct, fcount, retcodeh, message`."
struct CsminwelResult
    fval::Float64
    x::Vector{Float64}
    g::Vector{Float64}
    H::Matrix{Float64}
    iterations::Int
    fcount::Int
    retcode::Int
    message::String
end

const CSMINWEL_MESSAGES = Dict(0 => "normal step", 1 => "zero gradient",
                               6 => "smallest step still improving too slow, reversed gradient",
                               5 => "largest step still improving too fast",
                               4 => "back and forth on step length never finished",
                               2 => "back and forth on step length never finished",
                               3 => "smallest step still improving too slow",
                               7 => "warning: possible inaccuracy in H matrix",
                               8 => "warning: iteration count termination")

"""
    csminwel1(f, x0, options = CsminwelOptions(); rng = MatlabTwister(0), gradient = nothing)

Ported from matlab/optimization/csminwel1.m (Dynare 7.2), as dynare_minimize_objective.m calls
it for `mode_compute = 4`: numerical gradient ([`numgrad`](@ref), numgrad2.m by default), or with `gradient`, `x -> (g, badg)`, the
analytic gradient of the option `analytic_derivation`. Minimizes `f`
(see the top of this file) from `x0`. The "cliff" branch perturbs the search direction with
random numbers (MATLAB's `rand`), drawn from `rng`: by default MATLAB's own stream with seed 0
([`MatlabTwister`](@ref)); an `AbstractRNG` or a function `n -> draws` can be given instead.

With `gradient`, as in MATLAB, the gradients after a "cliff" (of the points `x2`, `x3`) and the one of the last
branch are taken at `x1` (a fault of csminwel1.m, lines 167, 200 and 254).
"""
function csminwel1(f, x0::AbstractVector{Float64}, options::CsminwelOptions = CsminwelOptions();
                   rng = MatlabTwister(0), workers = nothing, gradient = nothing)
    nx = length(x0)
    H0 = options.H0 === nothing ? 1e-4 * Matrix{Float64}(I, nx, nx) : options.H0
    crit = options.crit
    nit = options.nit
    epsilon = options.epsilon
    verbose = options.verbose
    penalty = 1e8
    fcount = 0
    f0, cost_flag, _ = newrat_penalty_objective(f, x0, penalty)
    fcount += 1
    if cost_flag != 1
        verbose && println("Bad initial parameter.")
        return CsminwelResult(f0, collect(x0), Float64[], H0, 0, fcount, -1, "Bad initial parameter.")
    end
    grad(fx, x) = gradient === nothing ? numgrad(options.method, f, fx, x, penalty, epsilon; workers = workers, verbose = verbose) : gradient(x)
    ngrad = gradient === nothing ? numgrad_count(options.method, nx) : 1      # evaluations that MATLAB counts for a gradient
    g, badg = grad(f0, x0)
    fcount += gradient === nothing ? ngrad : 0    # MATLAB: the gradient comes with the first evaluation
    x = collect(x0)
    fx = f0
    H = copy(H0)
    itct = 0
    done = false
    fh = fx
    xh = x
    gh = Float64[]      # MATLAB: gh = [] before the loop
    retcodeh = 0
    message = ""
    while !done
        penalty = fx
        g1 = g2 = g3 = Float64[]
        badg1 = badg2 = badg3 = true
        verbose && @printf("f at the beginning of new iteration, %20.10f\n", fx)
        itct += 1
        f1, x1, fc, retcode1 = csminit1(f, x, penalty, fx, g, badg, H, verbose)
        fcount += fc
        local f2, x2, f3, x3, retcode2, retcode3
        if retcode1 != 1
            if retcode1 == 2 || retcode1 == 4
                wall1 = true
                badg1 = true
            else
                g1, badg1 = grad(f1, x1)
                fcount += ngrad
                wall1 = badg1
            end
            if wall1
                Hcliff = H + Diagonal(diag(H) .* matlab_rand(rng, nx))
                verbose && println("Cliff.  Perturbing search direction.")
                f2, x2, fc, retcode2 = csminit1(f, x, penalty, fx, g, badg, Hcliff, verbose)
                fcount += fc
                if f2 < fx
                    if retcode2 == 2 || retcode2 == 4
                        wall2 = true
                        badg2 = true
                    else
                        g2, badg2 = grad(f2, gradient === nothing ? x2 : x1)
                        fcount += ngrad
                        wall2 = badg2
                    end
                    if wall2
                        verbose && println("Cliff again.  Try traversing")
                        if norm(x2 - x1) < 1e-13
                            f3, x3, badg3, retcode3 = fx, x, true, 101
                        else
                            gcliff = ((f2 - f1) / (norm(x2 - x1)^2)) * (x2 - x1)
                            f3, x3, fc, retcode3 = csminit1(f, x, penalty, fx, gcliff, false,
                                                            Matrix{Float64}(I, nx, nx), verbose)
                            fcount += fc
                            if retcode3 == 2 || retcode3 == 4
                                badg3 = true
                            else
                                g3, badg3 = grad(f3, gradient === nothing ? x3 : x1)
                                fcount += ngrad
                            end
                        end
                    else
                        f3, x3, badg3, retcode3 = fx, x, true, 101
                    end
                else
                    f3, x3, badg3, retcode3 = fx, x, true, 101
                end
            else
                f2, f3, badg2, badg3, retcode2, retcode3 = fx, fx, true, true, 101, 101
                x2 = x3 = x
            end
        else
            f2, f3, f1 = fx, fx, fx
            x2 = x3 = x
            retcode2 = retcode3 = retcode1
        end
        # MATLAB keeps gh from the previous iteration when none of the three candidates is
        # taken (`nogh = isempty(gh)` is then false after the first iteration). Where MATLAB
        # leaves x2, x3 (and badg2) from an earlier iteration, they are x here: csminit1 never
        # returns a value above f, so the stale ones are never selected
        if f3 < fx - crit && !badg3 && f3 < f2 && f3 < f1
            fh, xh, gh, badgh, retcodeh = f3, x3, g3, badg3, retcode3
        elseif f2 < fx - crit && !badg2 && f2 < f1
            fh, xh, gh, badgh, retcodeh = f2, x2, g2, badg2, retcode2
        elseif f1 < fx - crit && !badg1
            fh, xh, gh, badgh, retcodeh = f1, x1, g1, badg1, retcode1
        else
            fh, ih = findmin([f1, f2, f3])
            xh = (x1, x2, x3)[ih]
            retcodeh = (retcode1, retcode2, retcode3)[ih]
            nogh = isempty(gh)
            badgh = true
            if nogh
                gh, badgh = grad(fh, gradient === nothing ? xh : x1)
                fcount += ngrad
            end
        end
        stuck = abs(fh - fx) < crit
        if !badg && !badgh && !stuck
            H = bfgsi1(H, gh - g, xh - x)
        end
        verbose && @printf("Improvement on iteration %d = %18.9f\n", itct, fx - fh)
        if itct > nit
            verbose && println("iteration count termination")
            done = true
            retcodeh = 8
        elseif stuck
            verbose && println("improvement < crit termination")
            done = true
        end
        haskey(CSMINWEL_MESSAGES, retcodeh) || error("Unaccounted Case, please contact the developers")
        message = CSMINWEL_MESSAGES[retcodeh]
        (verbose || done) && verbose && println(message)
        fx = fh
        x = xh
        g = gh
        badg = badgh
    end
    return CsminwelResult(fh, xh, gh, H, itct, fcount, retcodeh, message)
end
