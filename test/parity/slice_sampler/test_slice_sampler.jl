# Parity test of the slice sampler (posterior_sampling_method = 'slice') and of the options of posterior_sampler_options against MATLAB
# Dynare 7.2: README.md.
using Dynare
using LinearAlgebra
using Dynare.Printf: @printf
using Dynare.Random: Xoshiro
using Test

include(joinpath("..", "measured_noise.jl"))

const SL_DIR = @__DIR__
const SL_TOL = 1e-10            # draws, relative to the largest value of each parameter, and statistics of the chains
const SL_LOGPOST_TOL = 1e-9     # |Julia - MATLAB| <= SL_LOGPOST_TOL * max(1, |MATLAB|)

sl_num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)
sl_lines(file) = [l for l in eachline(joinpath(SL_DIR, file)) if !isempty(l) && !startswith(l, "#")]
sl_cases(file) = [String.(split(l, '|')) for l in sl_lines(file)]
# (case, session) => (quantity, index) => values
function sl_fixtures(file)
    d = Dict{Tuple{String, Int}, Dict{Tuple{String, Int}, Vector{Float64}}}()
    for l in sl_lines(file)
        f = split(l, ',')
        t = get!(() -> Dict{Tuple{String, Int}, Vector{Float64}}(), d, (String(f[1]), parse(Int, f[2])))
        t[(String(f[3]), parse(Int, f[4]))] = sl_num.(f[5:end])
    end
    return d
end
const SL_INFO = Dict((String(f[1]), parse(Int, f[2]), String(f[3])) => String(f[4]) for f in (split(l, ','; limit = 4) for l in sl_lines("info.csv")))
sl_rows(fx, q) = (n = count(k -> k[1] == q, keys(fx)); n == 0 ? zeros(0, 0) : reduce(vcat, [transpose(fx[(q, i)]) for i in sort([k[2] for k in keys(fx) if k[1] == q])]))
sl_gap(j, m) = size(j) == size(m) ? maximum((isequal(a, b) || a == b ? 0.0 : isnan(a) || isnan(b) ? Inf : abs(a - b) / max(1.0, abs(b)) for (a, b) in zip(j, m)); init = 0.0) : Inf
# the draws in columns: relative to the largest value of each parameter
sl_draw_gap(j, m) = size(j) == size(m) ? maximum(maximum(abs, j[:, k] .- m[:, k]) / maximum(abs, m[:, k]) for k in axes(m, 2)) : Inf
sl_quiet(f) = redirect_stdout(f, devnull)
sl_next(t::Dynare.MatlabTwister) = Dynare.matlab_rand(Dynare.MatlabTwister(copy(t.mt), t.mti))

# The directions of the rotated sampler, MATLAB's: the signs of the eigenvectors depend on the LAPACK library, and Dynare.jl's may be
# the opposite; the rest is compared
function sl_directions(covariance, V1, WR)
    V, steps = Dynare.slice_directions(covariance)
    @test sl_gap(V .* sign.(sum(V .* V1; dims = 1)), V1) <= 1e-9
    @test sl_gap(steps, WR) <= 1e-9
    @test all(v -> maximum(v) == maximum(abs, v), eachcol(V))
    return V1, WR
end

# the random numbers MATLAB drew, where the prior is not uniform or for the random-walk Metropolis-Hastings
mutable struct SliceReplay <: Dynare.MHRandomSource
    uniforms::Vector{Float64}
    normals::Vector{Float64}
    prior::Matrix{Float64}
    iu::Int
    in::Int
    ip::Int
end
SliceReplay(; uniforms = Float64[], normals = Float64[], prior = zeros(0, 0)) = SliceReplay(uniforms, normals, prior, 0, 0, 0)
Dynare.mh_rand(s::SliceReplay) = s.uniforms[s.iu += 1]
function Dynare.mh_randn!(s::SliceReplay, z)
    for i in eachindex(z)
        z[i] = s.normals[s.in += 1]
    end
    return z
end
sl_prior(s::SliceReplay) = s.prior[s.ip += 1, :]

#############################################################################################
# The sampler on analytic densities (slice_objective.m, the same operations)
#############################################################################################
sl_quadratic(a, b, c) = a*a + 0.5*(b*b) + 2*(c*c) + 0.8*(a*b) - 0.6*(b*c)
const SL_OBJECTIVES = Dict{String, Function}(
    "quadratic" => sl_quadratic,
    "narrow" => (a, b, c) -> 1000*sl_quadratic(a, b, c),
    "wall" => (a, b, c) -> a > 1 ? Inf : sl_quadratic(a, b, c),
    "flat_edge" => (a, b, c) -> a > 1 - 1e-6 || a < -1 + 1e-6 ? Inf : 0.01*sl_quadratic(a, b, c),
    "flat_wide_edge" => (a, b, c) -> a > 0.9 || a < -0.9 ? Inf : 0.01*sl_quadratic(a, b, c),
    "island" => (a, b, c) -> (q = sl_quadratic(a, b, c); b > 0.8 ? q - 1 : b != 0 ? q + 50 : q),
    "two_modes" => (a, b, c) -> min(8*((a - 1)*(a - 1) + (b - 1)*(b - 1) + c*c), 8*((a + 1)*(a + 1) + (b + 1)*(b + 1) + c*c) + 0.5))

function sl_replay_setup(c, fx)
    _, objective, bounds, start, prior, opts, _ = c
    b = [parse.(Float64, split(r)) for r in split(bounds, ';')]
    lb, ub = first.(b), last.(b)
    kw = Dict{Symbol, Any}()
    modes = Vector{Float64}[]
    for e in split(opts, ';'; keepempty = false)
        key, v = split(e, '=')
        key == "initial_step_size" && (kw[:initial_step_size] = parse(Float64, v))
        key == "use_prior_draws.status" && (kw[:use_prior_draws] = v == "1")
        key == "rotated" && (kw[:rotated] = v == "1")
        if key == "modes"
            kw[:rotated] = true
            modes = [[1, 1, 0], [-1, -1, 0], [1.5, -0.5, 0.5], [-0.3, 0.8, -1]][1:parse(Int, v)]
        end
    end
    rotated = haskey(fx, ("V1", 0)) ? (; directions = sl_directions(reshape(fx[("invhess", 0)], 3, 3), reshape(fx[("V1", 0)], 3, 3), fx[("WR", 0)])) : (;)
    setup = Dynare.SliceSetup(Dynare.SliceOptions(; kw...), lb, ub, ["a", "b", "c"], sl_prior; modes = modes, rotated...)
    g = SL_OBJECTIVES[objective]
    return setup, x -> -g(x...), parse.(Float64, split(start))
end

# Starting points of Smets and Wouters far from the posterior mode (prior mode and draws from the prior: shocks ten times too small for the
# data, log posteriors of -4000 to -13000), where MATLAB's multivariate Kalman filter is ill conditioned: its value moves by 3e-6 to 3e-4 when the
# parameters change by 1e-13 (noise.csv, make_noise.m), and its univariate filter (kalman_algo = 2) gives Dynare.jl's value. The
# measured-noise criterion applies there. The chains of the other cases start from the same points.
const SL_ILL_CONDITIONED = [("one", 1), ("two", 1), ("two", 2)]
const SL_NOISE = Dict((String(f[1]), parse(Int, f[2])) => (base = sl_num(f[4]), move = sl_num(f[5])) for f in (split(l, ',') for l in sl_lines("noise.csv")))
function sl_check_initial(label, julia, matlab)
    k = findfirst(key -> SL_NOISE[key].base == matlab, SL_ILL_CONDITIONED)
    if k === nothing
        @test sl_gap([julia], [matlab]) <= SL_LOGPOST_TOL
    else
        c = measured_noise_check("$label: start", julia, matlab, SL_NOISE[SL_ILL_CONDITIONED[k]].move)
        @test c.ok && c.listable
    end
end

@testset "Slice sampler (MATLAB Dynare 7.2)" begin
D = Dynare
@test measured_noise_machine(joinpath(SL_DIR, "noise.csv")) == measured_noise_machine(joinpath(SL_DIR, "fixtures.csv"))

@testset "analytic densities: $(c[1])" for c in sl_cases("replays.txt")
    name = c[1]
    fx = sl_fixtures("replays.csv")[(name, 1)]
    setup, f, start = sl_replay_setup(c, fx)
    @test (setup.options.rotated && isempty(setup.modes)) == haskey(fx, ("V1", 0))
    m = sl_rows(fx, "draw")
    failed = SL_INFO[(name, 1, "replay_failed")]
    n = size(m, 1)
    rng = SliceReplay(; uniforms = fx[("uniforms", 0)], prior = sl_rows(fx, "prior_draw"))
    chain = D.SliceChain(setup)
    draws, lp = zeros(max(n, 1), 3), zeros(max(n, 1))
    if isempty(failed)
        evaluations = Int[]
        sl_quiet(() -> D.slice_sample_chain!(draws, lp, f, start, setup, rng; chain = chain, after_draw = (i, e) -> push!(evaluations, e)))
        @test sl_draw_gap(draws, m[:, 1:3]) <= 1e-13
        @test sl_gap(lp, m[:, 4]) <= 1e-13
        @test diff(vcat(0, evaluations)) == m[:, 5]
        @test rng.iu == length(rng.uniforms) && rng.ip == size(rng.prior, 1)
        @test chain.try_prior_draws == (only(fx[("try_prior", 0)]) != 0)
        haskey(SL_INFO, (name, 1, "mytxt1_1_1")) &&
            @test chain.messages == [SL_INFO[(name, 1, "mytxt1_$(i)_$(j)")] for i in 1:3, j in 1:3]
    elseif name == "flat_edge"
        # MATLAB never ends: the interval moved inside the bound is stepped out again. Dynare.jl goes on
        @test failed == "slice_objective: limit"
        rng = D.SliceRandom(D.MatlabTwister(7), Xoshiro(1))
        messages = String[]
        @test D.slice_sample_chain!(zeros(20, 3), zeros(20), f, start, setup, rng; chain = chain,
                                    after_draw = (i, e) -> append!(messages, chain.messages[1, 1:2])) < 20000
        @test "Getting L for [a] is taking too long." in messages && "Getting R for [a] is taking too long." in messages
    else
        # MATLAB stops at a starting point without posterior with use_prior_draws; Dynare.jl takes the first draw from the prior
        @test name == "prior_draws_bad" && occursin("best_candidate", failed)
        draw = [0.5, -0.2, 0.1]
        rng = SliceReplay(; uniforms = fill(0.5, 1000), prior = Matrix(draw'))
        x, value = D.metropolis_prior_draws(f, -Inf, setup, rng, () -> sl_prior(rng))[2:-1:1]
        @test x == draw && value == f(draw)
        other = D.SliceSetup(setup.options, setup.lb, setup.ub, setup.names, r -> [6 * D.mh_rand(r) - 3 for _ in 1:3])
        rng = D.SliceRandom(D.MatlabTwister(7), Xoshiro(1))
        D.slice_sample_chain!(draws, lp, f, start, other, rng)
        @test all(isfinite, lp) && draws[1, 1] <= 1
    end
end

#############################################################################################
# The estimation command
#############################################################################################
sl_common = Dict("sw" => "datafile='usmodel_data.csv', first_obs=1, nobs=80, plot_priors=0, nograph",
                     "nkm" => "datafile='nkm_data.csv', first_obs=1, nobs=120, plot_priors=0, nograph")
fixtures = sl_fixtures("fixtures.csv")
cases = Dict(c[1] => c for c in sl_cases("cases.txt"))

# runs `session` of a case with Dynare.jl in the folder `tmp`; f(context) while the folder exists
function sl_run(name, session, tmp; edit = identity)
    _, model, sessions = cases[name]
    options = replace(split(sessions, ";;")[session], "<o>" => sl_common[first(split(model, '_'))])
    common = read(joinpath(SL_DIR, "..", "sw2007", "sw2007_common.inc"), String)
    write(joinpath(tmp, "sw2007_model.inc"), first(split(common, r"^estimated_params;"m)))
    for f in (joinpath("sw2007", "usmodel_data.csv"), joinpath("occbin_nkm", "NKM_common.inc"), joinpath("occbin_nkm", "nkm_data.csv"))
        cp(joinpath(SL_DIR, "..", f), joinpath(tmp, basename(f)); force = true)
    end
    for f in ("sw_four_mode.mat", "sw_four_modes.mat", "sw_four_scale.mat")
        cp(joinpath(SL_DIR, f), joinpath(tmp, f); force = true)
    end
    write(joinpath(tmp, "$name.mod"), read(joinpath(SL_DIR, "$model.mod"), String) * "\nestimation($(edit(options)));\n")
    return sl_quiet(() -> cd(() -> dynare(joinpath(tmp, "$name.mod"), "stoponerror"), tmp))
end
function sl_observations(context, model, tmp)
    varobs = context.work.observed_variables
    file, nobs = startswith(model, "sw") ? ("usmodel_data.csv", 80) : ("nkm_data.csv", 120)
    return D.get_transposed_data!(context, joinpath(tmp, file), D.EstimationOptions().data, varobs, D.Undated(1), D.Undated(typemin(Int)), nobs), varobs
end
sl_results(context) = context.results.model_results[1].estimation
matlab_draws(fx, nblck) = [sl_rows(fx, "draw$b") for b in 1:nblck]
nblocks(fx) = count(k -> k[1] == "next_rand", keys(fx))

# the draws of chain b and their log posterior (MATLAB's order) against MATLAB's
function sl_check_draws(label, draws, logpost, m)
    npar = size(m, 2) - 1
    gap, lpgap = sl_draw_gap(draws, m[:, 1:npar]), sl_gap(logpost, m[:, end])
    @printf("  %-22s %3d draws: relative gap %.1e, log posterior %.1e\n", label, size(m, 1), gap, lpgap)
    @test gap <= SL_TOL
    @test lpgap <= SL_LOGPOST_TOL
end
# the statistics of an estimation in Dynare.jl's results against MATLAB's oo_
function sl_check_statistics(context, fx; slice = true)
    r = sl_results(context)
    perm = D.matlab_parameter_order(context.work.estimated_parameters)
    s = r.mh_statistics
    for (q, v) in (("posterior_mean", s.mean), ("posterior_median", s.median), ("posterior_variance", s.var), ("posterior_hpdinf", s.hpd_lb),
                   ("posterior_hpdsup", s.hpd_ub))
        @test sl_gap(v[perm], fx[(q, 0)]) <= 1e-9
    end
    # with as many kept draws as parameters or fewer their covariance is singular, and MATLAB's estimate, made with its inverse, is noise
    # (NaN for nkm_pkf: 9 draws of 9 parameters)
    replic, npar, nblck = size(r.mh_chains.draws)
    kept = (replic - D.mh_first_draw(replic, only(fx[("mh_drop", 0)])) + 1) * nblck
    kept > npar && @test sl_gap([s.log_marginal_density_mhm], fx[("mhm", 0)]) <= 1e-8
    if slice
        @test sl_gap(r.posterior_mode[perm], fx[("posterior_mode", 0)]) <= SL_TOL
        @test all(isnan, r.posterior_mode_std) && all(isnan, fx[("posterior_std_at_mode", 0)])
        @test s.acceptance_ratio == fx[("acceptance", 0)]
    end
end
function sl_check_bounds(context, fx)
    perm = D.matlab_parameter_order(context.work.estimated_parameters)
    @test D.current_prior_trunc(context) == only(fx[("prior_trunc", 0)])
    lb, ub = D.mcmc_prior_bounds(context)
    slb, sub = D.mode_search_bounds(context)
    gaps = [sl_gap(lb[perm] ./ fx[("prior_lb", 0)], ones(length(perm))), sl_gap(ub[perm] ./ fx[("prior_ub", 0)], ones(length(perm))),
            sl_gap(slb[perm], fx[("lb", 0)]), sl_gap(sub[perm], fx[("ub", 0)])]
    @test maximum(gaps) <= 1e-9
end
function sl_iter_info(tmp, name, b, fx)
    info = D.deserialize(joinpath(tmp, name, "metropolis", "slice_iter_info_$b.jls"))
    @test info.neval == fx[("info_neval", b)] && info.it == only(fx[("info_it", b)])
    @test sl_gap(info.theta, fx[("info_theta", b)]) <= SL_TOL && sl_gap([info.fxsim], fx[("info_fxsim", b)]) <= SL_LOGPOST_TOL
end

# one chain from the prior mode, or several from uniform priors: the command alone gives MATLAB's chains
@testset "the command gives MATLAB's chains: $name" for name in ("one", "uniform", "bound", "small_step", "modes", "nkm_pkf", "nkm_pkf_fast", "recover")
    session = name == "recover" ? 2 : 1       # MATLAB's run stopped and completed with mh_recover is Dynare.jl's uninterrupted run
    fx = fixtures[(name, session)]
    mktempdir() do tmp
        context = sl_run(name, 1, tmp)
        perm = D.matlab_parameter_order(context.work.estimated_parameters)
        sl_check_bounds(context, fx)
        chains = sl_results(context).mh_chains
        for (b, m) in enumerate(matlab_draws(fx, nblocks(fx)))
            haskey(fx, ("initial", b)) && @test sl_gap(chains.initial[b, perm], fx[("initial", b)]) <= 1e-12
            haskey(fx, ("initial", b)) && sl_check_initial("$name, chain $b", chains.initial_logpost[b], only(fx[("initial_logpost", b)]))
            sl_check_draws("$name, chain $b", chains.draws[:, perm, b], chains.logpost[:, b], m)
            file = D.deserialize(joinpath(tmp, name, "metropolis", "$(name)_mh_blck$b.jls"))
            @test file.chain.draws == chains.draws[:, perm, b] && sl_next(file.chain.rng.uniforms) == only(fx[("next_rand", b)])
            info = SL_INFO[(name, session, "iter_info$b")] == "1"
            @test isfile(joinpath(tmp, name, "metropolis", "slice_iter_info_$b.jls")) == info
            info && sl_iter_info(tmp, name, b, fx)
        end
        name == "recover" || @test D.slice_function_evaluations(context) == fx[("evaluations", 0)]
        sl_check_statistics(context, fx)
        name == "bound" && @test fx[("prior_mean", 0)][4] < fx[("lb", 0)][4]       # it starts outside the bounds
        name == "nkm_pkf_fast" && @test matlab_draws(fx, 1) == matlab_draws(fixtures[("nkm_pkf", 1)], 1)
    end
end

# the chains with MATLAB's starting points and, where it drew from the prior, its draws
@testset "from MATLAB's starting points: $name" for name in ("two", "bad_start", "prior_draws", "nkm_ivf", "from_mode", "hessian", "mh_cov")
    session = name == "mh_cov" ? 2 : 1
    fx = fixtures[(name, session)]
    model = cases[name][2]
    mktempdir() do tmp
        # the model and the posterior; the options come from the command
        context = sl_run(name, 1, tmp; edit = o -> replace(o, r"mh_replic=\d+" => "mh_replic=0", r", mode_compute=0(?!, mode_file)" => ", mode_compute=0"))
        observations, varobs = sl_observations(context, model, tmp)
        context.workspaces[:prior_trunc] = only(fx[("prior_trunc", 0)])
        sl_check_bounds(context, fx)
        s = D.mh_setup(context, observations, varobs)
        npar = length(s.perm)
        text = split(cases[name][3], ";;")[session]
        opt = match(r"posterior_sampler_options=\((.*)\)$", text)
        options = D.posterior_sampler_options("slice", opt === nothing ? "" : replace(opt.captures[1], "'" => "''"))
        nblck = nblocks(fx)
        m = matlab_draws(fx, nblck)
        replic = size(m[1], 1)
        prior = haskey(fx, ("prior_draw", 1)) ? sl_rows(fx, "prior_draw") : zeros(0, 0)
        ep = context.work.estimated_parameters
        covariance = haskey(fx, ("invhess", 0)) ? reshape(fx[("invhess", 0)], npar, npar) : nothing
        setup = D.SliceSetup(options, s.proposal_bounds..., D.matlab_parameter_name.(D.get_parameter_names(ep)[s.perm]),
                             isempty(prior) ? D.slice_prior_draw(context, s.perm) : sl_prior;
                             (covariance === nothing ? (;) : (; directions = sl_directions(covariance, reshape(fx[("V1", 0)], npar, npar), fx[("WR", 0)])))...)
        if name == "mh_cov"
            # MATLAB's files of the random-walk Metropolis-Hastings, its covariance, its streams
            storage = D.MHStorage(joinpath(SL_DIR, "metropolis_mh_cov"), "mh_cov")
            state = sl_quiet(() -> D.mh_load_state(storage, npar, replic, nblck; slice = true))
            @test D.mh_first_kept_draw(storage, 300, 0.9) == 76       # mh_drop of the first session, 0.25
            @test sl_gap(D.mh_previous_covariance(state.draws, 76, 300), covariance) <= 1e-13
            rngs = state.rngs
        else
            x = reduce(vcat, [transpose(fx[("initial", b)]) for b in 1:nblck])
            lp = [s.logpost(x[b, :]) for b in 1:nblck]
            for b in 1:nblck
                sl_check_initial("$name, chain $b", lp[b], only(fx[("initial_logpost", b)]))
            end
            record = D.MHRecord(npar, nblck, [replic], zeros(0, 0), NaN, x, lp, Any[], zeros(Int, nblck), false)
            state = D.MHState([zeros(0, npar) for _ in 1:nblck], [Float64[] for _ in 1:nblck], x, lp, Any[nothing for _ in 1:nblck],
                              zeros(Int, nblck), fill(replic, nblck), replic, record)
            replay = SliceReplay(; uniforms = get(fx, ("uniforms", 0), Float64[]), prior = prior)
            # MATLAB's streams, or the numbers that the sampler drew where others were drawn from the same streams: draws from the prior, or
            # the random steps of the solver of the inversion filter (csolve.m)
            rngs = haskey(fx, ("uniforms", 0)) ? Any[replay for _ in 1:nblck] :
                   Any[D.SliceRandom(D.slice_twister(seed), Xoshiro(1)) for seed in D.slice_chain_seeds(0, nblck)]
        end
        evaluations = zeros(Int, nblck)
        chains = sl_quiet(() -> D.mh_run_chains(state, fill(s.logpost, nblck), rngs, s.proposal_bounds...; slice = setup, evaluations = evaluations))
        n0 = size(chains.draws, 1) - replic
        for b in 1:nblck
            sl_check_draws("$name, chain $b", chains.draws[n0+1:end, :, b], chains.logpost[n0+1:end, b], m[b])
            rngs[b] isa SliceReplay || @test sl_next(rngs[b].uniforms) == only(fx[("next_rand", b)])
        end
        rngs[1] isa SliceReplay && @test rngs[1].iu == length(rngs[1].uniforms) && rngs[1].ip == size(prior, 1)
        @test evaluations ./ replic == fx[("evaluations", 0)]
        D.store_mh_results!(context, chains, D.MHOptions(drop = only(fx[("mh_drop", 0)])), s.iperm)
        D.store_slice_mode!(context, chains, D.MHOptions(drop = only(fx[("mh_drop", 0)])), s.iperm; new_draws = true, alone = true)
        sl_check_statistics(context, fx)
    end
end

# MATLAB's files of a first session in the metropolis folder of `name`, for load_mh_file
function sl_matlab_files(from, name, tmp)
    folder = mkpath(joinpath(tmp, name, "metropolis"))
    for f in readdir(joinpath(SL_DIR, "metropolis_$from"))
        cp(joinpath(SL_DIR, "metropolis_$from", f), joinpath(folder, replace(f, from => name; count = 1)); force = true)
    end
    return folder
end

@testset "load_mh_file: the command continues MATLAB's files: $name" for name in ("two", "mh_cov")
    fx = fixtures[(name, 2)]
    first_session = fixtures[(name, 1)]
    mktempdir() do tmp
        sl_matlab_files(name, name, tmp)
        # MATLAB's warning when the first session was one of the Metropolis-Hastings
        context = name == "two" ? sl_run(name, 2, tmp) :
                  (@test_logs (:warn, r"The posterior_sampling_method slice selected differs from the random_walk_metropolis_hastings") match_mode = :any sl_run(name, 2, tmp))
        perm = D.matlab_parameter_order(context.work.estimated_parameters)
        chains = sl_results(context).mh_chains
        n = [size(sl_rows(first_session, "draw1"), 1), size(sl_rows(fx, "draw1"), 1)]
        @test size(chains.draws, 1) == sum(n) && fx[("sessions", 0)] == n
        for b in 1:2
            @test chains.draws[1:n[1], perm, b] == sl_rows(first_session, "draw$b")[:, 1:end-1]
            name == "two" && sl_check_draws("$name, session 2, chain $b", chains.draws[n[1]+1:end, perm, b], chains.logpost[n[1]+1:end, b],
                                            sl_rows(fx, "draw$b"))
        end
        if name == "two"
            @test D.slice_function_evaluations(context) == fx[("evaluations", 0)]
            sl_check_statistics(context, fx)
        else
            # the command's directions have Dynare.jl's signs, so that its draws may not be MATLAB's (compared above with MATLAB's directions):
            # they are those of the sampler with these directions, MATLAB's streams and the covariance of the draws that MATLAB kept
            observations, varobs = sl_observations(context, "sw_four", tmp)
            s = D.mh_setup(context, observations, varobs)
            storage = D.MHStorage(joinpath(SL_DIR, "metropolis_mh_cov"), "mh_cov")
            state = sl_quiet(() -> D.mh_load_state(storage, length(perm), n[2], 2; slice = true, display = false))
            setup = D.SliceSetup(D.SliceOptions(rotated = true), s.proposal_bounds..., fill("", length(perm)), sl_prior;
                                 covariance = reshape(fx[("invhess", 0)], length(perm), length(perm)))
            expected = D.mh_run_chains(state, fill(s.logpost, 2), state.rngs, s.proposal_bounds...; slice = setup)
            @test sl_gap(chains.draws[:, perm, :], expected.draws) <= 1e-9
            @test sl_gap(chains.logpost, expected.logpost) <= SL_LOGPOST_TOL
        end
    end
end

#############################################################################################
# The random-walk Metropolis-Hastings: its options in posterior_sampler_options, with MATLAB's random numbers
#############################################################################################
@testset "random-walk Metropolis-Hastings: $name" for name in ("rwmh_cov", "rwmh_student")
    session = name == "rwmh_cov" ? 2 : 1
    fx = fixtures[(name, session)]
    mktempdir() do tmp
        context = sl_run(name, 1, tmp; edit = o -> replace(o, r"mh_replic=\d+" => "mh_replic=0"))
        observations, varobs = sl_observations(context, "sw_four", tmp)
        r = sl_results(context)
        text = split(cases[name][3], ";;")[session]
        sampler = D.posterior_sampler_options("random_walk_metropolis_hastings",
                                              replace(match(r"posterior_sampler_options=\((.*)\)$", text).captures[1], "'" => "''"))
        rng = SliceReplay(; uniforms = fx[("uniforms", 0)], normals = fx[("normals", 0)])
        m = matlab_draws(fx, 2)
        jscale = name == "rwmh_cov" ? 0.8 : D.read_scale_file(sampler.scale_file, tmp)
        @test all(==(jscale), fx[("jscale", 0)])
        folder = name == "rwmh_cov" ? sl_matlab_files("mh_cov", name, tmp) : joinpath(tmp, name, "metropolis")
        options = D.MHOptions(replic = size(m[1], 1), nblck = 2, jscale = jscale, drop = only(fx[("mh_drop", 0)]))
        # with MATLAB's proposal covariance at the mode (the Hessian of the mode file)
        sl_quiet(() -> D.posterior_sampler!(context, observations, varobs, r.posterior_mode, r.posterior_mode_covariance; options = options, rng = rng,
                                            storage = D.MHStorage(folder, name), load = session == 2, sampler = sampler))
        @test rng.iu == length(rng.uniforms) && rng.in == length(rng.normals)
        npar = length(r.posterior_mode)
        record = D.deserialize(D.mh_history_file(D.MHStorage(folder, name)))
        @test sl_gap(triu(record.proposal_chol), reshape(fx[("proposal_chol", 0)], npar, npar)) <= 1e-9
        perm = D.matlab_parameter_order(context.work.estimated_parameters)
        n0 = size(r.mh_chains.draws, 1) - options.replic
        for b in 1:2
            sl_check_draws("$name, chain $b", r.mh_chains.draws[n0+1:end, perm, b], r.mh_chains.logpost[n0+1:end, b], m[b])
        end
        @test r.mh_statistics.acceptance_ratio == fx[("acceptance", 0)]
        sl_check_statistics(context, fx; slice = false)
    end
end

#############################################################################################
# Dynare.jl's own runs (no comparison with MATLAB)
#############################################################################################
@testset "load_mh_file, mh_recover and threads: Dynare.jl's files" begin
    mktempdir() do tmp
        context = sl_run("two", 1, tmp; edit = o -> replace(o, r"mh_replic=\d+" => "mh_replic=0"))
        observations, varobs = sl_observations(context, "sw_four", tmp)
        r = sl_results(context)
        context.workspaces[:prior_trunc] = 1e-10
        start, covariance = D.slice_start(context)
        storage = D.MHStorage(joinpath(tmp, "own", "metropolis"), "own")
        function sample(replic; nblck = 2, threaded = false, sampler = D.SliceOptions(initial_step_size = 0.4), kw...)
            D.Random.seed!(20261228)
            sl_quiet(() -> D.posterior_sampler!(context, observations, varobs, start, covariance; options = D.MHOptions(replic = replic, nblck = nblck),
                                                threaded = threaded, storage = storage, display = false, sampler = sampler, kw...))
            return copy(r.mh_chains.draws), copy(r.mh_chains.logpost), copy(D.slice_function_evaluations(context))
        end
        full = sample(12)
        @test D.deserialize(D.mh_history_file(storage)) isa D.SliceHistory
        @test sample(12; threaded = true) == full
        # interrupted, then completed
        for sampler in (D.SliceOptions(initial_step_size = 0.4), D.SliceOptions(initial_step_size = 0.4, save_tmp_file = false),
                        D.SliceOptions(initial_step_size = 0.4, use_prior_draws = true)), (b, i) in ((2, 5), (1, 7))
            complete = sample(12; sampler = sampler)
            @test_throws ErrorException sample(12; sampler = sampler, interrupt = (c, j) -> c == b && j == i)
            file = D.mh_chain_file(storage, b)
            @test sampler.save_tmp_file ? size(D.deserialize(file).chain.draws, 1) == i : !isfile(file)
            @test sample(12; sampler = sampler, recover = true) == complete
            @test_throws "mh_recover option not required" sample(12; sampler = sampler, recover = true)
        end
        # mh_recover needs the sampler of the interrupted run
        @test_throws ErrorException sample(12; interrupt = (c, j) -> c == 2 && j == 5)
        @test_throws "the interrupted run used posterior_sampling_method = 'slice'" sample(12; sampler = D.RWMHOptions(), recover = true)
        # a run continued draws what a longer run draws
        sample(5)
        continued = sample(7; load = true)
        @test continued[1] == full[1] && continued[2] == full[2]
        # ... also when the continuation is interrupted
        sample(5)
        @test_throws ErrorException sample(7; load = true, interrupt = (c, j) -> c == 2 && j == 3)
        @test sample(7; recover = true)[1] == full[1]
        # rotated with the covariance of the previous draws, interrupted and completed
        rotated = D.SliceOptions(rotated = true, use_mh_covariance_matrix = true)
        sample(12)
        complete = sample(6; load = true, sampler = rotated)
        sample(12)
        @test_throws ErrorException sample(6; load = true, sampler = rotated, interrupt = (c, j) -> c == 2 && j == 3)
        @test sample(6; recover = true, sampler = rotated) == complete
        # the random-walk Metropolis-Hastings after the slice sampler: it needs a proposal
        sample(12)
        rwmh = (; load = true, storage = storage, display = false, threaded = false, options = D.MHOptions(replic = 5, nblck = 2))
        @test_throws "no proposal density" D.posterior_sampler!(context, observations, varobs, start, covariance; rwmh...)
        D.posterior_sampler!(context, observations, varobs, start, covariance; rwmh..., sampler = D.RWMHOptions(use_mh_covariance_matrix = true))
        @test size(r.mh_chains.draws, 1) == 17
        # save_tmp_file of the random-walk Metropolis-Hastings: every 20 draws, then after 1% more draws
        @test [i for i in 1:100 if D.mh_save_due(i, 20 * ((i - 1) ÷ 20), 0, 20)] == 20:20:100
        @test !D.mh_save_due(50, 0, 10000, 20) && D.mh_save_due(100, 0, 10000, 20) && D.mh_save_due(1000, 0, 0, 0) && !D.mh_save_due(999, 0, 0, 0)
    end
end

@testset "options" begin
    o(list; method = "slice") = D.posterior_sampler_options(method, list)
    @test o("") == D.SliceOptions() && o(""; method = "random_walk_metropolis_hastings") == D.RWMHOptions()
    q(k, v) = "''$k'',$v"
    @test o(q("mode_files", "''m''")).rotated
    @test o(join([q("rotated", 1), q("initial_step_size", 0.5), q("save_tmp_file", 0)], ",")) ==
          D.SliceOptions(rotated = true, initial_step_size = 0.5, save_tmp_file = false)
    for method in D.UNSUPPORTED_POSTERIOR_SAMPLERS
        @test_throws "posterior_sampling_method = '$method' is not supported yet" o(""; method = method)
    end
    @test_throws "Unknown posterior_sampling_method option foo" o(""; method = "foo")
    for key in ("draw_init_state_from_smoother", "draw_init_state_with_rotated_slice", "maximize", "maximize_using_mh_bounds")
        @test_throws "the option $key of the slice sampler is not supported yet" o(q(key, 1))
        @test o(q(key, 0)) == D.SliceOptions()
    end
    @test_throws "the option mode_compute of the slice sampler" o(q("mode_compute", 5))
    @test_throws "give the modes in a file with mode_files" o(q("mode", "''x''"))
    @test_throws "initial_step_size must be between 0 and 1" o(q("initial_step_size", 1))
    @test_throws "the value of rotated must be a number" o(q("rotated", "''yes''"))
    @test_logs (:warn, "slice_sampler: Unknown option (foo)!") o(q("foo", 1))
    rwmh(list) = o(list; method = "random_walk_metropolis_hastings")
    @test rwmh(q("student_degrees_of_freedom", 5)) == D.RWMHOptions()     # read with the Student proposal only
    @test rwmh(q("proposal_distribution", "''rand_multivariate_student''")).student_degrees_of_freedom == 3
    @test_throws "takes either rand_multivariate_student or rand_multivariate_normal" rwmh(q("proposal_distribution", "''foo''"))
    @test_throws "positive integer" rwmh(q("student_degrees_of_freedom", 0))
    @test_logs (:warn, "rwmh_sampler: Unknown option (rotated)!") rwmh(q("rotated", 1))
    # options without effect
    some = D.EstimationOptions(mcmc_replic = 10)
    loaded = D.EstimationOptions(mcmc_replic = 10, load_mh_file = true)
    @test_logs (:warn, r"no effect without load_mh_file") D.check_posterior_sampler(D.RWMHOptions(use_mh_covariance_matrix = true), some)
    @test_logs D.check_posterior_sampler(D.RWMHOptions(use_mh_covariance_matrix = true), loaded)
    @test_logs (:warn, r"no effect without load_mh_file and rotated") D.check_posterior_sampler(D.SliceOptions(use_mh_covariance_matrix = true), loaded)
    @test_logs D.check_posterior_sampler(D.SliceOptions(use_mh_covariance_matrix = true, rotated = true), loaded)
    # the checks of the command
    mktempdir() do tmp
        run(edit) = sl_run("one", 1, tmp; edit = edit)
        with(list) = x -> x * ", posterior_sampler_options=($list)"
        @test_throws "Rotated slice cannot start" run(with("'rotated',1"))
        @test_throws "is inconsistent with mode_compute=0 or empty mode_file" run(x -> with("'slice_initialize_with_mode',1")(replace(x, "mode_compute=5" => "mode_compute=0")))
        @test_throws "of the option mode_files does not exist" run(with("'mode_files','nothing'"))
        @test_throws "posterior_sampling_method = 'independent_metropolis_hastings' is not supported yet" run(x -> replace(x, "'slice'" => "'independent_metropolis_hastings'"))
        @test_throws "of the option scale_file does not exist" run(x -> replace(x, "'slice'" => "'random_walk_metropolis_hastings', posterior_sampler_options=('scale_file','nothing')"))
        # without an MCMC the sampler plays no part: the smoother or the mode search as usual (here nothing: mode_compute = 0)
        context = run(x -> replace(x, "mode_compute=5" => "mode_compute=0", "mh_replic=50" => "mh_replic=0"))
        @test sl_results(context).mh_chains === nothing && D.current_prior_trunc(context) == 1e-10
        @test !haskey(context.workspaces, :posterior_sampler)
    end
end
end
