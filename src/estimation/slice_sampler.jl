# The slice sampler of the estimation command (posterior_sampling_method = 'slice') and the options of the posterior samplers.
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3+): matlab/estimation/slice_sampler.m, rotated_slice_sampler.m, the slice case of
# posterior_sampler_iteration.m, check_posterior_sampler_options.m, and what posterior_sampler_initialization.m, posterior_sampler_core.m,
# dynare_estimation_1.m and dynare_estimation_init.m do for this sampler. The algorithm is Neal's (2003) univariate slice sampler with
# stepping out (C. Planas and A. Rossi, 2014, for the step).
#
# Left out, with an error that names the option: the estimation of the initial states (draw_init_state_from_smoother,
# draw_init_state_with_rotated_slice), the maximizations in the place of draws (maximize, maximize_using_mh_bounds).
#
# The sampler draws uniform numbers (and draws from the prior in rare cases). Those of each chain are MATLAB's (MatlabTwister, csminwel.jl): a
# chain that starts where MATLAB's does is MATLAB's chain, draw for draw.

#############################################################################################
# The options
#############################################################################################

"""
    SliceOptions

The options of the slice sampler (`posterior_sampler_options = (...)` with `posterior_sampling_method = 'slice'`), with MATLAB
Dynare 7.2's defaults (`options_.posterior_sampler_options.slice`, matlab/default_option_values.m):
- `initial_step_size`: the width of the interval that is stepped out, as a share of the distance between the bounds;
- `rotated`: draws along the eigenvectors of a covariance matrix, that of the previous MCMC (`use_mh_covariance_matrix` with
  `load_mh_file`) or the inverse Hessian at the mode (`slice_initialize_with_mode`);
- `mode_files`: a `.mat` file whose matrix `xparams` has a mode in each column: each iteration first draws along the lines between
  the mode nearest to the last draw and the others, then parameter by parameter (it implies `rotated`);
- `slice_initialize_with_mode`: the mode search runs first, and the chains start around the mode instead of the prior;
- `use_prior_draws`: each iteration first tries up to 10 draws from the prior, until an iteration accepts none;
- `fast_likelihood_evaluation_for_rejection` (and its `_penalty`): see [`slice_options`](@ref);
- `save_tmp_file`: the draws are saved as they are made (for `mh_recover`); `save_iter_info_file`: `slice_iter_info_<chain>.jls`.
"""
Base.@kwdef struct SliceOptions
    initial_step_size::Float64 = 0.8
    rotated::Bool = false
    mode_files::String = ""
    slice_initialize_with_mode::Bool = false
    use_mh_covariance_matrix::Bool = false
    use_prior_draws::Bool = false
    fast_likelihood_evaluation_for_rejection::Bool = false
    fast_likelihood_evaluation_for_rejection_penalty::Float64 = 10.0
    save_tmp_file::Bool = true
    save_iter_info_file::Bool = true
end

"""
    RWMHOptions

The options of `posterior_sampler_options = (...)` with the random-walk Metropolis-Hastings (`options_.posterior_sampler_options.rwmh`,
matlab/default_option_values.m, Dynare 7.2): `student_degrees_of_freedom`, 0 with the normal proposal (`proposal_distribution`),
`use_mh_covariance_matrix`, `scale_file` and `save_tmp_file`.
"""
Base.@kwdef struct RWMHOptions
    student_degrees_of_freedom::Int = 0
    use_mh_covariance_matrix::Bool = false
    scale_file::String = ""
    save_tmp_file::Bool = false
end

# the samplers of check_posterior_sampler_options.m that Dynare.jl doesn't have
const UNSUPPORTED_POSTERIOR_SAMPLERS = ("tailored_random_block_metropolis_hastings", "independent_metropolis_hastings")

"""
    posterior_sampler_options(method, sampling_opt) -> SliceOptions, RWMHOptions, OnlineOptions or SMCSamplerOptions

The options `posterior_sampling_method` and `posterior_sampler_options` (as the preprocessor writes them in the JSON) of the
`estimation` command. A sampler or an option of MATLAB's that Dynare.jl doesn't have raises an error that names it; an option MATLAB doesn't
know gives its warning ("Unknown option").
"""
function posterior_sampler_options(method::AbstractString, sampling_opt::AbstractString = "")
    method in UNSUPPORTED_POSTERIOR_SAMPLERS &&
        error("estimation: posterior_sampling_method = '$method' is not supported yet (only 'random_walk_metropolis_hastings', 'slice', 'online', 'hssmc', 'dsmh' and 'dime_mcmc')")
    list = isempty(sampling_opt) ? Pair{String, Any}[] : read_key_value_string(sampling_opt)
    method == "online" && return online_options(list)      # nonlinear_filters/online.jl
    smc = smc_sampler_options(method, list)      # smc_samplers.jl
    smc === nothing || return smc
    method in ("slice", "random_walk_metropolis_hastings") ||
        error("estimation: Unknown posterior_sampling_method option $method")
    return method == "slice" ? slice_options(list) : rwmh_options(list)
end

sampler_number(key, v) = v isa Real ? Float64(v) :
    error("estimation: posterior_sampler_options: the value of $key must be a number (got '$v')")
sampler_flag(key, v) = sampler_number(key, v) != 0
sampler_name(key, v) = v isa AbstractString && !isempty(v) ? String(v) :
    error("estimation: posterior_sampler_options: the value of $key must be a name in quotes (got $v)")

"""
    slice_options(list) -> SliceOptions

The case 'slice' of matlab/estimation/check_posterior_sampler_options.m (Dynare 7.2). `initial_step_size` must be strictly between 0 and 1
(the manual says "in the interval [0,1]"). With `fast_likelihood_evaluation_for_rejection` MATLAB stops the piecewise Kalman filter
as soon as an upper bound of the likelihood is `penalty` log points below what the draw needs. This rejects the draws that the complete
evaluation rejects, so the chains are the same: Dynare.jl accepts the option and evaluates the likelihood completely.
"""
function slice_options(list)
    kw = Dict{Symbol, Any}()
    for (key, v) in list
        if key in ("rotated", "slice_initialize_with_mode", "use_mh_covariance_matrix", "use_prior_draws", "save_tmp_file",
                   "save_iter_info_file", "fast_likelihood_evaluation_for_rejection")
            kw[Symbol(key)] = sampler_flag(key, v)
        elseif key == "fast_likelihood_evaluation_for_rejection_penalty"
            kw[Symbol(key)] = sampler_number(key, v)
        elseif key == "mode_files"
            kw[:mode_files] = sampler_name(key, v)
        elseif key == "initial_step_size"
            0 < sampler_number(key, v) < 1 || error("estimation: posterior_sampler_options: slice initial_step_size must be between 0 and 1")
            kw[:initial_step_size] = Float64(v)
        elseif key in ("draw_init_state_from_smoother", "draw_init_state_with_rotated_slice", "maximize", "maximize_using_mh_bounds")
            sampler_flag(key, v) &&
                error("estimation: posterior_sampler_options: the option $key of the slice sampler is not supported yet")
        elseif key == "mode_compute"
            # read by MATLAB with maximize only
            error("estimation: posterior_sampler_options: the option mode_compute of the slice sampler (used with maximize) is not supported yet")
        elseif key == "mode"
            error("estimation: posterior_sampler_options: the option mode of the slice sampler is not supported " *
                  "(a .mod file can't give it a matrix); give the modes in a file with mode_files")
        else
            @warn "slice_sampler: Unknown option ($key)!"
        end
    end
    isempty(get(kw, :mode_files, "")) || (kw[:rotated] = true)
    return SliceOptions(; kw...)
end

# the case 'random_walk_metropolis_hastings' of check_posterior_sampler_options.m
function rwmh_options(list)
    kw = Dict{Symbol, Any}()
    student, df = false, 3
    for (key, v) in list
        if key == "proposal_distribution"
            name = lowercase(string(v))
            name in ("rand_multivariate_student", "rand_multivariate_normal") ||
                error("estimation: posterior_sampler_options: the proposal_distribution option to estimation takes either " *
                      "rand_multivariate_student or rand_multivariate_normal as options")
            student = name == "rand_multivariate_student"
        elseif key == "student_degrees_of_freedom"
            x = sampler_number(key, v)
            x > 0 && isinteger(x) ||
                error("estimation: posterior_sampler_options: the student_degrees_of_freedom takes a positive integer argument")
            df = Int(x)
        elseif key in ("use_mh_covariance_matrix", "save_tmp_file")
            kw[Symbol(key)] = sampler_flag(key, v)
        elseif key == "scale_file"
            kw[:scale_file] = sampler_name(key, v)
        else
            @warn "rwmh_sampler: Unknown option ($key)!"
        end
    end
    return RWMHOptions(; student_degrees_of_freedom = student ? df : 0, kw...)
end

"""
    current_posterior_sampler(context)

The options of the posterior sampler of the `estimation` command that is running ([`SliceOptions`](@ref) or [`RWMHOptions`](@ref));
outside it, the random-walk Metropolis-Hastings with its defaults.
"""
current_posterior_sampler(context::Context) = get(context.workspaces, :posterior_sampler, RWMHOptions())::Union{SliceOptions, RWMHOptions}

"""
    slice_runs_alone(sampler, options)

Whether the estimation command runs the slice sampler without a mode search or a mode: with `posterior_sampling_method = 'slice'`, unless
`slice_initialize_with_mode`, MATLAB sets `mode_compute = 0` and starts from the prior (check_posterior_sampler_options.m and
`mh_posterior_mode_estimation` in dynare_estimation_1.m, Dynare 7.2). It does so only when an MCMC is asked for:
with `mh_replic = 0` the command is the usual one.
"""
slice_runs_alone(sampler, options) = sampler isa SliceOptions && !sampler.slice_initialize_with_mode &&
                                     (options.mcmc_replic > 0 || options.load_mh_file)

# The checks of check_posterior_sampler_options.m that need the other options of the command
function check_posterior_sampler(sampler::SliceOptions, options)
    options.mcmc_replic > 0 || options.load_mh_file || return nothing
    sampler.slice_initialize_with_mode && options.mode_compute == 0 && isempty(options.mode_file) &&
        error("estimation: The option \"slice_initialize_with_mode\" is inconsistent with mode_compute=0 or empty mode_file.")
    if sampler.rotated && isempty(sampler.mode_files) && !sampler.slice_initialize_with_mode &&
       !(options.load_mh_file && sampler.use_mh_covariance_matrix)
        error("estimation: Rotated slice cannot start: there is no previous MCMC to load (load_mh_file and use_mh_covariance_matrix) " *
              "or the Hessian at the mode is not computed (slice_initialize_with_mode)")
    end
    sampler.use_mh_covariance_matrix && !(options.load_mh_file && sampler.rotated && isempty(sampler.mode_files)) &&
        @warn "posterior_sampler_options: use_mh_covariance_matrix has no effect without load_mh_file and rotated (as in MATLAB Dynare)"
    return nothing
end
function check_posterior_sampler(sampler::RWMHOptions, options)
    sampler.use_mh_covariance_matrix && !options.load_mh_file &&
        @warn "posterior_sampler_options: use_mh_covariance_matrix has no effect without load_mh_file (as in MATLAB Dynare)"
    return nothing
end

# a .mat file named with or without its extension, in the folder of the .mod file or the current one
function sampler_file(name::AbstractString, moddir::AbstractString, option::AbstractString)
    for dir in (moddir, pwd()), file in (name, name * ".mat")
        path = isabspath(file) ? file : joinpath(dir, file)
        isfile(path) && return path
    end
    error("estimation: posterior_sampler_options: the file $name of the option $option does not exist")
end

# the scale of the option scale_file (check_posterior_sampler_options.m: the variable Scale)
function read_scale_file(name::AbstractString, moddir::AbstractString)
    path = sampler_file(name, moddir, "scale_file")
    vars = MAT.matread(path)
    haskey(vars, "Scale") || error("estimation: posterior_sampler_options: scale_file: there is no variable Scale in $path")
    return Float64(matlab_number(vars["Scale"]))
end

# the modes of the option mode_files (check_posterior_sampler_options.m: the variable xparams, parameters in MATLAB's order)
function read_mode_files(name::AbstractString, moddir::AbstractString, npar::Int)
    path = sampler_file(name, moddir, "mode_files")
    vars = MAT.matread(path)
    haskey(vars, "xparams") || error("estimation: posterior_sampler_options: mode_files: there is no variable xparams in $path")
    x = matlab_matrix(vars["xparams"])
    size(x, 2) >= 2 ||
        error("estimation: Variable xparams loaded in file <$path> has size [$(size(x, 1))x$(size(x, 2))]: it must contain at least " *
              "two columns, to allow multi-modal sampling.")
    size(x, 1) == npar || error("estimation: Variable xparams loaded in file <$path> has $(size(x, 1)) rows, the model estimates $npar parameters")
    return [x[:, j] for j in axes(x, 2)]
end

#############################################################################################
# The random numbers
#############################################################################################

"""
    SliceRandom(uniforms::MatlabTwister, other)

The random numbers of a chain of the slice sampler: the uniform numbers are MATLAB's (`rand` with the generator `mt19937ar`), and the
draws from priors that are not uniform, which MATLAB makes with its toolbox's functions, come from the Julia generator `other`.
"""
struct SliceRandom{R<:AbstractRNG} <: MHRandomSource
    uniforms::MatlabTwister
    other::R
end
mh_rand(s::SliceRandom) = matlab_rand(s.uniforms)
mh_randn!(s::SliceRandom, z) = randn!(s.other, z)

# a chain continued from a run of the random-walk Metropolis-Hastings of Dynare.jl, whose stream is not MATLAB's
slice_random(s::SliceRandom) = s
slice_random(s::MHDefaultRandom) = SliceRandom(MatlabTwister(rand(s.rng, UInt32)), Xoshiro(rand(s.rng, UInt64)))
slice_random(s::MHRandomSource) = s

"""
    slice_chain_seeds(seed, nblck)

The seeds of the chains (matlab/estimation/posterior_sampler_initialization.m, Dynare 7.2): MATLAB adds `j` to the seed of the chain before,
so that with `seed` 0 they are 1, 3, 6, 10, ...
"""
slice_chain_seeds(seed::Integer, nblck::Integer) = [seed + (j * (j + 1)) ÷ 2 for j in 1:nblck]
slice_twister(seed::Integer) = MatlabTwister(mod(seed, 2^32))
function slice_seed(context::Context)
    streams = get(context.workspaces, :dynare_random_streams, nothing)
    return streams === nothing ? 0 : streams.seed
end

# MATLAB's randperm(n, n): the stream gives n - 1 numbers, and the i-th element is inserted at a place drawn among the first i
function slice_randperm(rng::MHRandomSource, n::Int)
    p = collect(1:n)
    for i in 2:n
        j = 1 + floor(Int, i * mh_rand(rng))
        p[i] = p[j]
        p[j] = i
    end
    return p
end

"""
    slice_prior_draw(context, perm)

The function `rng -> draw` that draws all the parameters from their priors truncated by `prior_trunc` (matlab/@dprior/draw.m,
Dynare 7.2), in MATLAB's order. The uniform priors use the uniform numbers of the chain, drawn again all together when one is outside its bounds, as
MATLAB's.
"""
function slice_prior_draw(context::Context, perm)
    ep = context.work.estimated_parameters
    lb, ub = mcmc_prior_bounds(context)
    lb, ub = lb[perm], ub[perm]
    hyper = [prior_hyperparameters(ep, k) for k in perm]
    uniform = findall(h -> h[1] == 5, hyper)
    others = setdiff(eachindex(perm), uniform)
    return function (rng::MHRandomSource)
        x = fill(NaN, length(perm))
        while !isempty(uniform)
            for k in uniform
                _, _, _, p6, p7 = hyper[k]
                x[k] = mh_rand(rng) * (p7 - p6) + p6
            end
            all(k -> lb[k] <= x[k] <= ub[k], uniform) && break
        end
        for k in others
            x[k] = prior_draw(rng.other, ep, perm[k])
            while !(lb[k] <= x[k] <= ub[k])
                x[k] = prior_draw(rng.other, ep, perm[k])
            end
        end
        return x
    end
end

#############################################################################################
# The sampler
#############################################################################################

"""
    SliceSetup

What the iterations of the slice sampler need, the parameters in MATLAB's order: the `options`, the bounds `lb` and `ub`, the width `step` of the
interval of each parameter, the names, the `modes` of the option `mode_files` (none: empty), the directions `directions` (columns)
and the widths `direction_steps` of the rotated sampler, and `prior_draw(rng)`, a draw from the prior.
"""
struct SliceSetup{F}
    options::SliceOptions
    lb::Vector{Float64}
    ub::Vector{Float64}
    step::Vector{Float64}
    names::Vector{String}
    modes::Vector{Vector{Float64}}
    directions::Matrix{Float64}
    direction_steps::Vector{Float64}
    prior_draw::F
end

"""
    slice_directions(covariance) -> (V, steps)

The directions of the rotated slice sampler and the widths of their intervals, three standard deviations
(matlab/estimation/check_posterior_sampler_options.m, Dynare 7.2: `[V1, D] = eig(invhess)`, `WR = sqrt(diag(D))*3`), in the order of the
eigenvalues. The signs of the eigenvectors depend on the LAPACK library: here the largest element of each is positive, so that the
draws don't depend on the machine. Where MATLAB has the opposite sign, its draws are others from the same distribution.
"""
function slice_directions(covariance::AbstractMatrix)
    w, V = eigen(Symmetric(Matrix{Float64}(covariance)))
    all(>=(0), w) || error("estimation: the covariance matrix of the rotated slice sampler is not positive semidefinite")
    for v in eachcol(V)
        v[argmax(abs.(v))] < 0 && (v .*= -1)
    end
    return V, 3 .* sqrt.(w)
end

function SliceSetup(options::SliceOptions, lb, ub, names, prior_draw; modes = Vector{Float64}[], covariance = nothing,
                    directions = options.rotated && isempty(modes) ? slice_directions(covariance) : (zeros(length(lb), 0), Float64[]))
    if any(isinf, lb) || any(isinf, ub)
        println("some priors are unbounded and prior_trunc is set to zero")
        error("The option \"slice\" is inconsistent with prior_trunc=0.")
    end
    V, steps = directions
    return SliceSetup(options, collect(Float64, lb), collect(Float64, ub), options.initial_step_size .* (ub .- lb), collect(String, names),
                      [collect(Float64, m) for m in modes], Matrix{Float64}(V), collect(Float64, steps), prior_draw)
end

"""
    SliceChain(setup; try_prior_draws = setup.options.use_prior_draws)

The state of a chain between two iterations: whether draws from the prior are still tried (`use_prior_draws`), the log posterior kernel
at the last draw (`NaN` before the first evaluation) and MATLAB's information on the last iteration
(`mytxt`, `neval`, `it`, `theta`, `fxsim` of `slice_iter_info_<chain>.mat`).
"""
mutable struct SliceChain
    try_prior_draws::Bool
    logpost::Float64
    messages::Matrix{String}
    evaluations::Vector{Int}
    it::Int
    theta::Vector{Float64}
end
SliceChain(s::SliceSetup; try_prior_draws::Bool = s.options.use_prior_draws) =
    SliceChain(try_prior_draws, NaN, fill("", length(s.lb), 3), Int[], 0, Float64[])

"""
    rotated_slice_iteration(f, theta, fx, setup, rng, evaluations) -> (theta, fxsim)

One draw along each direction (ported from matlab/estimation/rotated_slice_sampler.m, Dynare 7.2). `f` is the log posterior kernel,
`fx` its value at `theta` (`NaN`: not evaluated yet). The number of evaluations of each direction is added to `evaluations`, counted as MATLAB, which evaluates again the
point where each direction starts. A direction that doesn't move a parameter puts no limit on the interval (MATLAB: `NaN` when the parameter is
on its bound).
"""
function rotated_slice_iteration(f, theta0::Vector{Float64}, fx::Float64, s::SliceSetup, rng::MHRandomSource, evaluations::Vector{Int})
    theta = copy(theta0)
    V, steps = s.directions, s.direction_steps
    if !isempty(s.modes)
        distance = [sqrt(sum(abs2, theta .- m)) for m in s.modes]
        r = argmin(distance)
        columns = [(m .- s.modes[r]) ./ norm(m .- s.modes[r]) for (j, m) in enumerate(s.modes) if j != r]
        V = reduce(hcat, columns)[:, slice_randperm(rng, length(columns))]
        steps = Float64[]
    end
    fxsim = fx
    for it in axes(V, 2)
        base = copy(theta)
        v = view(V, :, it)
        XLB, XUB = -Inf, Inf
        for i in eachindex(v)
            v[i] == 0 && continue
            a, b = minmax((s.lb[i] - base[i]) / v[i], (s.ub[i] - base[i]) / v[i])
            XLB = max(XLB, a)
            XUB = min(XUB, b)
        end
        W = isempty(steps) ? XUB - XLB : steps[it]
        fxold = isnan(fxsim) ? f(theta) : fxsim
        n = 1
        Z = fxold + log(mh_rand(rng))
        # stepping out
        L = max(XLB, 0.0 - W * mh_rand(rng))
        R = min(XUB, L + W)
        at(x) = (theta .= base .+ x .* v; n += 1; f(theta))
        while L > XLB
            at(L) <= Z && break
            L = max(XLB, L - W)
        end
        while R < XUB
            at(R) <= Z && break
            R = min(XUB, R + W)
        end
        # sampling from the interval
        fxsim = Z - 1
        while fxsim < Z
            x = L + mh_rand(rng) * (R - L)
            fxsim = at(x)
            x > 0 ? (R = x) : (L = x)
        end
        push!(evaluations, n)
    end
    return theta, fxsim
end

"""
    slice_iteration!(chain, f, theta, setup, rng) -> (theta, fxsim, evaluations)

One iteration of the slice sampler from `theta`: a draw of each parameter in turn (ported from matlab/estimation/slice_sampler.m,
Dynare 7.2). `f` is the log posterior kernel (`-Inf` where there is no solution). Returns the new draw, its log posterior kernel and the number of evaluations
counted as MATLAB (Dynare.jl makes fewer: it doesn't evaluate again the point where each parameter starts). As in MATLAB:
- a step ends at the bounds, and after 30 steps to one side the interval goes to the bound (moved inside by up to 300 times
  `sqrt(eps())` while the posterior there is infinite; the step then ends, where MATLAB's goes back to the bound and never ends if
  the posterior is above the slice);
- an iteration that reaches a parameter at a point without solution starts again from a draw of the prior;
- when the interval of a parameter becomes shorter than 1e-6, the parameter keeps its value, and at the end of the iteration up
  to 10 Metropolis draws from the prior are tried for these parameters;
- with `use_prior_draws`, up to 10 such draws of all the parameters before the iteration.
With `rotated` the iteration is [`rotated_slice_iteration`](@ref), followed by this one with `mode_files`. With `use_prior_draws` and
`fast_likelihood_evaluation_for_rejection` MATLAB evaluates the last draw in the place of the draw from the prior, and so accepts the latter whatever
its density: Dynare.jl evaluates the draw from the prior.
"""
function slice_iteration!(chain::SliceChain, f, theta0::AbstractVector{Float64}, s::SliceSetup, rng::MHRandomSource)
    npar = length(theta0)
    theta = collect(Float64, theta0)
    fxsim = chain.logpost
    before = Int[]
    if s.options.rotated
        theta, fxsim = rotated_slice_iteration(f, theta, fxsim, s, rng, before)
        if isempty(s.modes)
            chain.logpost, chain.evaluations, chain.it, chain.theta = fxsim, before, length(before), copy(theta)
            return theta, fxsim, sum(before)
        end
    end
    inside(x) = all(s.lb .<= x .<= s.ub)
    if chain.try_prior_draws
        # MATLAB compares with the posterior of the last draw, also after the rotated iteration
        last_posterior = isnan(chain.logpost) ? f(collect(Float64, theta0)) : chain.logpost
        best, x = metropolis_prior_draws(f, last_posterior + log(mh_rand(rng)), s, rng, () -> begin
            candidate = s.prior_draw(rng)
            inside(candidate) ? candidate : nothing
        end)
        if x !== nothing
            theta, fxsim = x, best
        else
            chain.try_prior_draws = false
        end
    end
    messages = fill("", npar, 3)
    neval = zeros(Int, npar)
    slow = falses(npar)
    it = 0
    while it < npar
        it += 1
        neval[it] = 0
        s.lb[it] == s.ub[it] && continue
        fxold = isnan(fxsim) ? f(theta) : fxsim
        if !isfinite(fxold)
            println("slice_sampler:: Iteration $it started with bad parameter set (fval is inf or nan)")
            icount = 0
            while !isfinite(fxold) && icount < 1000
                icount += 1
                theta = s.prior_draw(rng)
                inside(theta) && (fxold = f(theta))
            end
            it = 1
            neval[it] = 0
        end
        XLB, XUB, W, xold = s.lb[it], s.ub[it], s.step[it], theta[it]
        at(x) = (theta[it] = x; f(theta))
        # 1. the slice
        neval[it] += 1
        Z = fxold + log(mh_rand(rng))
        # 2. stepping out
        L = max(XLB, xold - W * mh_rand(rng))
        R = min(XUB, L + W)
        messages[it, 1] = ""
        while L > XLB
            fxl = at(L)
            neval[it] += 1
            fxl <= Z && break
            L = max(XLB, L - W)
            if neval[it] > 30
                L = XLB
                fxl = at(L)
                icount = 0
                while !isfinite(fxl) && icount < 300
                    icount += 1
                    L += sqrt(eps())
                    fxl = at(L)
                end
                messages[it, 1] = "Getting L for [$(s.names[it])] is taking too long."
                # (MATLAB steps out again from there, without end while the posterior is above the slice)
                L == XLB || (neval[it] += 1; break)
            end
        end
        neval1 = neval[it]
        messages[it, 2] = ""
        while R < XUB
            fxr = at(R)
            neval[it] += 1
            fxr <= Z && break
            R = min(XUB, R + W)
            if neval[it] > neval1 + 30
                R = XUB
                fxr = at(R)
                icount = 0
                while !isfinite(fxr) && icount < 300
                    icount += 1
                    R -= sqrt(eps())
                    fxr = at(R)
                end
                messages[it, 2] = "Getting R for [$(s.names[it])] is taking too long."
                # (MATLAB steps out again from there, without end while the posterior is above the slice)
                R == XUB || (neval[it] += 1; break)
            end
        end
        # 3. sampling from the interval
        fxsim = Z - 1
        messages[it, 3] = ""
        while fxsim < Z
            x = L + mh_rand(rng) * (R - L)
            fxsim = at(x)
            neval[it] += 1
            x > xold ? (R = x) : (L = x)
            if R - L < 1e-6 && fxsim < Z
                println("The sampling for parameter [$(s.names[it])] is taking too long as the sampling set is too tight. Check the prior.")
                messages[it, 3] = "Sampling [$(s.names[it])] is taking too long."
                slow[it] = true
                theta[it] = xold
                fxsim = fxold
                break
            end
        end
        if !isfinite(fxsim)
            theta[it] = xold
            fxsim = fxold
            println("SLICE: posterior density is infinite. Reset values at initial ones.")
        end
    end
    if any(slow)
        isnan(fxsim) && (fxsim = f(theta))
        best, x = metropolis_prior_draws(f, fxsim + log(mh_rand(rng)), s, rng, () -> begin
            candidate = copy(theta)
            draw = s.prior_draw(rng)
            candidate[slow] = draw[slow]
            all(s.lb[slow] .<= candidate[slow] .<= s.ub[slow]) ? candidate : nothing
        end; strict = true)
        x === nothing || ((theta, fxsim) = (x, best))
    end
    chain.logpost, chain.messages, chain.evaluations, chain.it, chain.theta = fxsim, messages, neval, it, copy(theta)
    return theta, fxsim, sum(before) + sum(neval)
end

# Up to 10 candidates with a finite posterior, until one is above the threshold Z1: (its posterior, the candidate), or (_, nothing).
# When the last draw has no posterior (Z1 = -Inf) the first candidate is taken: MATLAB stops there with an error (best_candidate is
# undefined), in the use the manual gives for use_prior_draws.
function metropolis_prior_draws(f, Z1::Float64, s::SliceSetup, rng, draw; strict::Bool = false)
    best, x = -Inf, nothing
    attempts = 0
    while (x === nothing || best < Z1) && attempts < 10
        attempts += 1
        local candidate, value
        while true
            candidate = draw()
            candidate === nothing && continue
            value = f(candidate)
            isfinite(value) && break
        end
        value > best && ((best, x) = (value, candidate))
    end
    accepted = strict ? best > Z1 : best >= Z1
    return best, accepted ? x : nothing
end

"""
    slice_sample_chain!(draws, logpo2, logpost, x0, setup, rng; chain = SliceChain(setup), after_draw = nothing) -> evaluations

Runs one chain of the slice sampler from `x0`, filling `draws` (iterations × parameters) and `logpo2`
(matlab/estimation/posterior_sampler_core.m and posterior_sampler_iteration.m, Dynare 7.2). An error in the log posterior
gives `-Inf`, as a point without solution (except [`OccbinUnsupportedError`](@ref) and `ModelFunctionsError`), and so does `NaN`
(dsge_likelihood.m gives an infinite value). `after_draw(i, evaluations)`, if given, is called after draw `i` is stored. Returns the
number of evaluations, as MATLAB counts them (`feval_this_chain`).
"""
function slice_sample_chain!(draws, logpo2, logpost, x0, s::SliceSetup, rng::MHRandomSource; chain::SliceChain = SliceChain(s),
                             after_draw = nothing)
    f = function (x)
        lp = try
            logpost(x)
        catch e
            e isa Union{OccbinUnsupportedError, ModelFunctionsError, InterruptException} && rethrow()
            -Inf
        end
        return isnan(lp) ? -Inf : Float64(lp)
    end
    theta = collect(Float64, x0)
    evaluations = 0
    for i in axes(draws, 1)
        theta, lp, n = slice_iteration!(chain, f, theta, s, rng)
        view(draws, i, :) .= theta
        logpo2[i] = lp
        evaluations += n
        after_draw === nothing || after_draw(i, evaluations)
    end
    return evaluations
end

#############################################################################################
# The chains of the estimation command
#############################################################################################

"""
    slice_start(context) -> (start, covariance)

Where the slice sampler starts without a mode (`mh_posterior_mode_estimation` in matlab/estimation/dynare_estimation_1.m, Dynare 7.2): the prior mode, or the prior
mean of a parameter whose prior has no mode or has it outside the bounds, and the prior variances (1 where infinite). In Dynare.jl's order.
"""
function slice_start(context::Context)
    ep = context.work.estimated_parameters
    lb, ub = mode_search_bounds(context)
    p1, p2 = declared_prior_means(ep), declared_prior_stds(ep)
    x = [prior_mode(p) for p in ep.prior]
    for k in eachindex(x)
        # MATLAB's mode of a uniform prior is NaN
        (isnan(x[k]) || prior_hyperparameters(ep, k)[1] == 5 || !(lb[k] <= x[k] <= ub[k])) && (x[k] = p1[k])
    end
    return collect(Float64, x), Matrix(Diagonal([isinf(p) ? 1.0 : p^2 for p in p2]))
end

"""
    slice_initial_values(logpost, prior_draw, lb, ub, nblck, rng) -> (x, logpost)

The initial points of several chains without a proposal covariance (matlab/estimation/posterior_sampler_initialization.m, Dynare 7.2): draws from
the prior within its bounds until the posterior is finite.
"""
function slice_initial_values(logpost, prior_draw, lb, ub, nblck::Int, rng::MHRandomSource)
    x, lp = zeros(nblck, length(lb)), zeros(nblck)
    for j in 1:nblck
        # MATLAB: 101 draws, then 9 more with messages on mh_init_scale_factor, which has no effect here
        found = false
        for _ in 1:110
            candidate = prior_draw(rng)
            all(lb .<= candidate .<= ub) || continue
            value = logpost(candidate)
            isfinite(value) || continue
            x[j, :], lp[j] = candidate, value
            found = true
            break
        end
        found || error("MCMC: unable to find a starting value for chain $j: the posterior is infinite at the draws from the prior")
    end
    return x, lp
end

"""
    slice_covariance(options, covariance; load, previous)

The covariance matrix behind a run of the slice sampler (check_posterior_sampler_options.m, Dynare 7.2), or `nothing`: with
`load_mh_file` and `use_mh_covariance_matrix` that of the previous draws; `nothing` for a new run from the prior without `rotated`; else
`covariance`, the inverse Hessian at the mode or the prior variances.
"""
function slice_covariance(o::SliceOptions, covariance; load::Bool = false, previous = nothing)
    load && o.use_mh_covariance_matrix && return previous
    (o.rotated || load || o.slice_initialize_with_mode) || return nothing
    return covariance
end

"""
    slice_function_evaluations(context)

The number of evaluations of the posterior per iteration of each chain in the last run of the slice sampler, as MATLAB counts them
(`record.FunctionEvalPerIteration`); `nothing` before one.
"""
slice_function_evaluations(context::Context) = get(context.workspaces, :slice_function_evaluations, nothing)

# The mode after the slice sampler: the draw with the largest posterior (marginal_density.m: fill_mh_mode with NaN standard deviations)
function store_slice_mode!(context::Context, chains_m::MHChains, options::MHOptions, iperm; new_draws::Bool, alone::Bool)
    results = context.results.model_results[1].estimation
    (new_draws || isempty(results.posterior_mode)) || return nothing
    mode = mh_covariance_matrix(chains_m, options)[3][iperm]
    results.posterior_mode = mode
    results.posterior_mode_std = fill(NaN, length(mode))
    alone && (results.posterior_mode_covariance = Matrix{Float64}(undef, 0, 0))
    return nothing
end
