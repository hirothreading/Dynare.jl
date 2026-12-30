# Parity test of the samplers hssmc, dsmh and dime_mcmc (posterior_sampling_method) against MATLAB Dynare 7.2: README.md.
using Dynare
using LinearAlgebra
using Dynare.Printf: @printf, @sprintf
using Dynare.Random: Xoshiro
using Test

const SMC_DIR = @__DIR__
const SMC_TOL = 1e-9            # |Julia - MATLAB| <= SMC_TOL * max(1, |MATLAB|); parameters: relative to the largest value of each

smc_lines(file) = [l for l in eachline(joinpath(SMC_DIR, file)) if !isempty(l) && !startswith(l, "#")]
smc_cases(file) = Dict(first(c) => c for c in (String.(split(l, '|')) for l in smc_lines(file)))
const SMC_COMMON = Dict(k => c[2] for (k, c) in smc_cases("common_options.txt"))
const SMC_CASES = merge(smc_cases("cases.txt"), smc_cases("behaviour.txt"), smc_cases("statistics.txt"), smc_cases("statistics_dime.txt"))
const SMC_INFO = Dict((String(f[1]), String(f[2])) => String(f[3]) for f in (split(l, ','; limit = 3) for l in smc_lines("info.csv")))
smc_fixture(name) = Dynare.MAT.matread(joinpath(SMC_DIR, "$name.mat"))
smc_gap(j, m) = length(j) == length(m) ? maximum((a == b || isequal(a, b) ? 0.0 : isfinite(a) && isfinite(b) ? abs(a - b) / max(1.0, abs(b)) : Inf for (a, b) in zip(j, m)); init = 0.0) : Inf
# parameters in rows
smc_draw_gap(j, m) = size(j) == size(m) ? maximum(maximum(abs, j[k, :] .- m[k, :]) / maximum(abs, m[k, :]) for k in axes(m, 1)) : Inf
smc_quiet(f) = redirect_stdout(f, devnull)
smc_options(name) = replace(SMC_CASES[name][3], "<o>" => SMC_COMMON[first(split(SMC_CASES[name][2], '_'))])

# runs the case with Dynare.jl in the folder `tmp`
function smc_run(name, tmp; edit = identity)
    model = SMC_CASES[name][2]
    common = read(joinpath(SMC_DIR, "..", "sw2007", "sw2007_common.inc"), String)
    write(joinpath(tmp, "sw2007_model.inc"), first(split(common, r"^estimated_params;"m)))
    for f in (joinpath("sw2007", "sw2007_common.inc"), joinpath("sw2007", "usmodel_data.csv"), joinpath("occbin_nkm", "NKM_common.inc"),
              joinpath("occbin_nkm", "nkm_data.csv"), joinpath("gmm_smm", "nkm_unconstrained.inc"))
        cp(joinpath(SMC_DIR, "..", f), joinpath(tmp, basename(f)); force = true)
    end
    nkm = read(joinpath(SMC_DIR, "..", "occbin_nkm", "NKM_common.inc"), String)
    write(joinpath(tmp, "nkm_model.inc"), first(split(nkm, r"^ *estimated_params;"m)))
    write(joinpath(tmp, "$name.mod"), read(joinpath(SMC_DIR, "$model.mod"), String) * "\nestimation($(edit(smc_options(name))));\n")
    return smc_quiet(() -> cd(() -> dynare(joinpath(tmp, "$name.mod"), "stoponerror"), tmp))
end
# the command of the case without its sampler and what follows it: the model, its options and the data
smc_model_only(o) = replace(o, r", (mode_compute|mh_replic|mh_drop|mh_conf_sig|sub_draws|forecast|irf|ar)=[\d.]+" => "", r", (smoother|bayesian_irf|moments_varendo)" => "",
                            r", posterior_sampling_method=.*?(?=, posterior_sampler_options|$)" => "", r", posterior_sampler_options=\(.*?\)" => "") * ", mode_compute=0, mh_replic=0"
function smc_sampler(name)
    o = smc_options(name)
    list = match(r"posterior_sampler_options=\((.*?)\)", o)
    return Dynare.posterior_sampler_options(match(r"posterior_sampling_method='(\w+)'", o).captures[1], list === nothing ? "" : replace(list.captures[1], "'" => "''"))
end
function smc_observations(context, name, tmp)
    o = smc_options(name)
    varobs = context.work.observed_variables
    file, first_obs, nobs = match(r"datafile='([\w.]+)', first_obs=(\d+), nobs=(\d+)", o).captures
    D = Dynare
    return D.get_transposed_data!(context, joinpath(tmp, file), D.EstimationOptions().data, varobs, D.Undated(parse(Int, first_obs)), D.Undated(typemin(Int)), parse(Int, nobs)), varobs
end

# The random numbers that MATLAB drew (smc_record.m): one element per draw, the kind, the stage, the step, the particle and the numbers
function smc_events(log)
    n = vec(Int.(log["n"]))
    stop = cumsum(n)
    values = vec(log["values"])
    return [(kind = Char(log["kind"][k]), stage = Int(log["stage"][k]), l = Int(log["l"][k]), j = Int(log["j"][k]), values = values[(stop[k]-n[k]+1):stop[k]])
            for k in eachindex(n)]
end

# They are given to the sampler in the order in which it asks for them: the resampling numbers, the arrays of normals and those of uniforms
struct SMCReplay <: Dynare.SMCRandomSource
    noise::Vector{Float64}
    normals::Vector{Array{Float64}}
    uniforms::Vector{Array{Float64}}
end
Dynare.smc_uniform!(s::SMCReplay) = popfirst!(s.noise)
Dynare.smc_normals!(s::SMCReplay, Z) = Z .= popfirst!(s.normals)
Dynare.smc_uniforms!(s::SMCReplay, U) = U .= popfirst!(s.uniforms)
smc_all_used(s::SMCReplay) = isempty(s.noise) && isempty(s.normals) && isempty(s.uniforms)

function smc_replay_hssmc(events, npar, n, steps)
    Z = [fill(NaN, npar, n) for _ in 1:steps]
    U = [fill(NaN, n) for _ in 1:steps]     # NaN: MATLAB drew none (no posterior at the proposal)
    for e in events
        e.kind == 'Z' && (Z[e.stage][:, e.j] = e.values)
        e.kind == 'U' && (U[e.stage][e.j] = only(e.values))
    end
    return SMCReplay([only(e.values) for e in events if e.kind == 'K'], Z[2:end], U[2:end])
end

# dsmh: for each stage the rounds of the tuning (a resampling number, then K steps of G particles), then the mutation (a resampling number, two uniforms for each step of each group and
# the normals of the steps of the random walk)
function smc_replay_dsmh(events, npar, o)
    r = SMCReplay(Float64[], Array{Float64}[], Array{Float64}[])
    for i in 1:o.H
        stage = filter(e -> e.stage == i, events)
        starts = findall(e -> e.kind == 'K', stage)
        for (round, first) in enumerate(starts)
            block = stage[first+1:(round < length(starts) ? starts[round+1] - 1 : end)]
            mutation = round == length(starts)
            steps = mutation ? o.N * o.tau : o.K
            Z = fill(NaN, npar, steps, o.G)
            U = mutation ? fill(NaN, 2, steps, o.G) : fill(NaN, steps, o.G)
            for e in block
                e.kind == 'Z' && (Z[:, e.l, e.j] = e.values)
                e.kind == 'U' && (U[e.l, e.j] = only(e.values))
                e.kind == 'A' && (U[1, e.l, e.j] = only(e.values))
                e.kind == 'B' && (U[2, e.l, e.j] = only(e.values))
            end
            push!(r.noise, only(stage[first].values)); push!(r.normals, Z); push!(r.uniforms, U)
        end
    end
    return r
end

# dime: every number in MATLAB's order
mutable struct SMCQueue <: Dynare.SMCRandomSource
    values::Vector{Float64}
    next::Int
end
smc_take!(s::SMCQueue, x) = (x[:] = s.values[s.next:s.next+length(x)-1]; s.next += length(x); x)
Dynare.smc_normals!(s::SMCQueue, Z) = smc_take!(s, Z)
Dynare.smc_uniforms!(s::SMCQueue, U) = smc_take!(s, U)
Dynare.smc_integer!(s::SMCQueue, n::Integer) = (k = Int(only(smc_take!(s, zeros(1)))); @assert(1 <= k <= n); k)

# the statistics of the draws and the marginal density in Dynare.jl's results against MATLAB's oo_
function smc_check_statistics(context, m)
    r = context.results.model_results[1].estimation
    perm = Dynare.matlab_parameter_order(context.work.estimated_parameters)
    s, smc = r.mh_statistics, Dynare.smc_sampler_results(context)
    for (q, v) in (("posterior_mean", s.mean), ("posterior_median", s.median), ("posterior_variance", s.var), ("posterior_hpdinf", s.hpd_lb), ("posterior_hpdsup", s.hpd_ub))
        @test smc_gap(v[perm], m[q]) <= SMC_TOL
    end
    @test haskey(m, "mdd") == haskey(r.marginal_density, smc.method)
    haskey(m, "mdd") && @test smc_gap([r.marginal_density[smc.method]], [m["mdd"]]) <= SMC_TOL
    return smc, perm
end

@testset "SMC samplers (MATLAB Dynare 7.2)" begin
D = Dynare

@testset "hssmc with MATLAB's random numbers: $name" for name in ("hs_four", "hs_options", "hs_trunc", "hs_full", "hs_nkm", "hs_pkf", "hs_post")
    m = smc_fixture(name)
    @test isempty(SMC_INFO[(name, "failed")])
    mktempdir() do tmp
        context = smc_run(name, tmp; edit = smc_model_only)
        context.workspaces[:prior_trunc] = m["prior_trunc"]
        observations, varobs = smc_observations(context, name, tmp)
        o = name == "hs_options" ? (@test_logs (:warn, r"Unknown option \(foo\)") match_mode = :any smc_sampler(name)) : smc_sampler(name)
        for f in ("steps", "lambda", "particles", "scale", "target")
            @test getfield(o, Symbol(f)) == m["current_options"][f]
        end
        target, s = D.smc_target(context, observations, varobs)
        @test smc_gap(target.prior_lb, m["prior_lb"]) <= SMC_TOL && smc_gap(target.prior_ub, m["prior_ub"]) <= SMC_TOL
        npar, n = size(m["particles"])
        steps = o.steps
        kept = vec(Int.(m["stages"]))
        x0 = m["particles"][:, :, 1]
        start = [D.tempered_likelihood(target, target.kernels[1], x0[:, j], 0.0) for j in 1:n]
        gap0 = smc_gap(last.(start), m["loglik"][:, 1])
        @test smc_gap(first.(start), m["tlogpost"][:, 1]) <= SMC_TOL
        @test gap0 <= SMC_TOL
        stages = Any[]
        replay = smc_replay_hssmc(smc_events(m["log"]), npar, n, steps)
        out = D.hssmc_sampler(target, o, x0, first.(start), last.(start), replay; after_stage = (i, x) -> push!(stages, deepcopy(x)))
        @test smc_all_used(replay)
        stats = m["log"]["stats"]
        gaps = [smc_gap(out.tempering[2:end], stats[:, 1]), smc_gap(out.ess[2:end], stats[:, 2]), smc_gap(out.scale[2:end], stats[:, 4])]
        @test maximum(gaps) <= SMC_TOL
        @test out.acceptance[2:end] == stats[:, 3]
        @test out.resampled[2:end] == (stats[:, 5] .== 1)
        # MATLAB's files of each stage; at the last, only the particles are those after the last resampling
        xgap, lgap = 0.0, 0.0
        for i in 2:steps
            x = stages[i-1]
            final = i == steps && !isempty(out.final_resampling) ? out.final_resampling : (1:n)
            i in kept && (xgap = max(xgap, smc_draw_gap(x.particles[:, final], m["particles"][:, :, findfirst(==(i), kept)])))
            lgap = max(lgap, smc_gap(x.tlogpost, m["tlogpost"][:, i]), smc_gap(x.loglik, m["loglik"][:, i]))
            out.resampled[i] ? (@test all(isnan, m["weights"][:, i])) : (@test smc_gap(x.weights, m["weights"][:, i]) <= SMC_TOL)
        end
        @printf("  %-12s %3d particles, %2d stages: start %.1e, particles %.1e, log posterior %.1e, ESS %.1e, scale %.1e\n", name, n, steps, gap0, xgap, lgap, gaps[2], gaps[3])
        @test xgap <= SMC_TOL
        @test lgap <= SMC_TOL
        r = smc_quiet(() -> D.store_smc_results!(context, o, out, s.iperm, D.EstimationOptions(mcmc_conf_sig = name == "hs_options" ? 0.8 : 0.9)))
        smc, perm = smc_check_statistics(context, m)
        @test smc_gap(smc.mean[perm], m["metropolis_mean"]) <= SMC_TOL
        @test smc_gap(smc.covariance[perm, perm], m["metropolis_variance"]) <= SMC_TOL
        # the log posterior of the draws is theirs (not in MATLAB when the particles are resampled at the end)
        @test all(j -> smc_gap([s.logpost(out.particles[:, j])], [out.logpost[j]]) <= SMC_TOL, 1:5)
    end
end

@testset "dsmh with MATLAB's random numbers: $name" for name in ("ds_four", "ds_options", "ds_nkm", "ds_ivf")
    m = smc_fixture(name)
    @test isempty(SMC_INFO[(name, "failed")])
    mktempdir() do tmp
        context = smc_run(name, tmp; edit = smc_model_only)
        context.workspaces[:prior_trunc] = m["prior_trunc"]
        observations, varobs = smc_observations(context, name, tmp)
        o = name == "ds_options" ? (@test_logs (:warn, r"Unknown option \(foo\)") match_mode = :any smc_sampler(name)) : smc_sampler(name)
        for f in fieldnames(D.DSMHOptions)
            @test getfield(o, f) == m["current_options"][String(f)]
        end
        target, s = D.smc_target(context, observations, varobs)
        x0 = m["initial_particles"]
        npar, n = size(x0)
        start = [D.tempered_likelihood(target, target.kernels[1], x0[:, j], 0.0) for j in 1:n]
        gap0 = max(smc_gap(first.(start), m["initial_logprior"]), smc_gap(last.(start), m["initial_loglik"]))
        @test gap0 <= SMC_TOL
        stages = Any[]
        events = smc_events(m["log"])
        replay = smc_replay_dsmh(events, npar, o)
        out = D.dsmh_sampler(target, o, x0, first.(start), last.(start), replay, size(observations, 2); after_stage = (i, x) -> push!(stages, deepcopy(x)))
        @test smc_all_used(replay)
        stats = m["log"]["stats"]
        gaps = [smc_gap(out.tempering, stats[:, 1]), smc_gap(out.ess, stats[:, 2]), smc_gap(out.scale, stats[:, 4])]
        @test maximum(gaps) <= SMC_TOL
        @test out.acceptance == stats[:, 3]
        @test out.tuning_rounds == [count(e -> e.stage == i && e.kind == 'K', events) - 1 for i in 1:o.H]
        ms = m["log"]["stages"]
        xgap = maximum(smc_draw_gap(stages[i].particles, ms["particles"][:, :, i]) for i in 1:o.H)
        lgap = maximum(max(smc_gap(stages[i].tlogpost, ms["tlogpost"][:, i]), smc_gap(stages[i].loglik, ms["loglik"][:, i])) for i in 1:o.H)
        @printf("  %-12s %3d particles, %2d stages: start %.1e, particles %.1e, log posterior %.1e, ESS %.1e, scale %.1e\n", name, n, o.H, gap0, xgap, lgap, gaps[2], gaps[3])
        @test xgap <= SMC_TOL
        @test lgap <= SMC_TOL
        @test smc_draw_gap(out.particles, m["final_particles"]) <= SMC_TOL
        @test smc_gap(out.logpost, m["final_logpost"]) <= SMC_TOL && smc_gap(out.loglikelihood, m["final_loglik"]) <= SMC_TOL
        r = smc_quiet(() -> D.store_smc_results!(context, o, out, s.iperm, D.EstimationOptions(mcmc_conf_sig = name == "ds_options" ? 0.8 : 0.9)))
        smc, perm = smc_check_statistics(context, m)
        @test smc_gap(smc.mean[perm], m["metropolis_mean"]) <= SMC_TOL
        @test smc_gap(smc.covariance[perm, perm], m["metropolis_variance"]) <= SMC_TOL
    end
end

stock = Dict(Tuple(String.(f[1:3])) => parse.(Float64, f[4:end]) for f in (split(l, ',') for l in smc_lines("stock_dime.csv")))
@testset "dime_mcmc with MATLAB's random numbers and the corrected dime.m: $name" for name in ("dm_four", "dm_options", "dm_full", "dm_nkm", "dm_pkf")
    m = smc_fixture(name)
    @test isempty(SMC_INFO[(name, "failed")])
    mktempdir() do tmp
        context = smc_run(name, tmp; edit = smc_model_only)
        @test m["prior_trunc"] == 0
        context.workspaces[:prior_trunc] = 0.0
        observations, varobs = smc_observations(context, name, tmp)
        o = name == "dm_options" ? (@test_logs (:warn, r"Unknown option \(foo\)") match_mode = :any smc_sampler(name)) : smc_sampler(name)
        target, s = D.smc_target(context, observations, varobs)
        x0 = m["initial_particles"]
        npar, n = size(x0)
        o = D.dime_options(o, npar)
        for f in fieldnames(D.DIMEOptions)
            haskey(m["current_options"], String(f)) ? (@test getfield(o, f) == m["current_options"][String(f)]) : (@test f == :gamma && o.gamma == 2.38 / sqrt(2npar))
        end
        start = [D.tempered_likelihood(target, target.kernels[1], x0[:, j], 0.0) for j in 1:n]
        gap0 = max(smc_gap(first.(start), m["initial_logprior"]), smc_gap(last.(start), m["initial_loglik"]))
        @test gap0 <= SMC_TOL
        replay = SMCQueue(vec(m["log"]["values"]), 1)
        # the start from the log posterior kernel, as the corrected dime.m
        out = D.dime_sampler(target, o, x0, first.(start) .+ last.(start), replay)
        @test replay.next == length(replay.values) + 1
        @test out.acceptance .+ (eachindex(out.acceptance) .== 1) ./ n ≈ m["log"]["stats"][:, 2] ./ n
        rows(c) = Matrix(transpose(reshape(c, :, npar)))
        xgap, lgap = smc_draw_gap(rows(out.chains), rows(m["chains"])), smc_gap(out.lprobs, m["lprobs"])
        @printf("  %-12s %3d chains, %3d iterations: start %.1e, draws %.1e, log posterior %.1e\n", name, n, o.niter, gap0, xgap, lgap)
        @test xgap <= SMC_TOL
        @test lgap <= SMC_TOL
        out = merge(out, D.dime_kept_draws(target, out.chains, out.lprobs, o.tune))
        r = smc_quiet(() -> D.store_smc_results!(context, o, out, s.iperm, D.EstimationOptions(mcmc_conf_sig = name == "dm_options" ? 0.8 : 0.9)))
        smc, perm = smc_check_statistics(context, m)
        @test size(smc.particles, 1) == (o.tune + 1) * n
        # GetPosteriorMeanVariance.m divides the sums over the draws by the number of parameters
        @test smc_gap(smc.mean[perm] .* size(smc.particles, 1) ./ npar, m["metropolis_mean"]) <= SMC_TOL
        est = context.results.model_results[1].estimation
        @test smc_gap(est.posterior_mode[perm], m["posterior_mode"]) <= SMC_TOL
        @test all(isnan, est.posterior_mode_std) && all(isnan, m["posterior_std_at_mode"])
        # the stock dime.m gives other draws (stock_dime.csv)
        @test stock[(name, "posterior_mean", "corrected")] == vec(m["posterior_mean"])
        @test smc_gap(stock[(name, "posterior_mean", "stock")], m["posterior_mean"]) > 1e-4
        # nodiagnostic: no trace plot
        @test haskey(m, "lprob") == (name != "dm_nkm")
        if haskey(m, "lprob")
            lprob = smc_quiet(() -> D.trace_plot_dime(context, out.lprobs, o.tune; formats = ["none"]))
            @test smc_gap(lprob, m["lprob"]) <= SMC_TOL
        end
    end
end

# The command alone, with Dynare.jl's random numbers
@testset "the estimation command: $name" for name in ("hs_options", "ds_options", "dm_options")
    m = smc_fixture(name)
    mktempdir() do tmp
        context = @test_logs (:warn, r"Unknown option \(foo\)") match_mode = :any smc_run(name, tmp)
        r = context.results.model_results[1].estimation
        smc = D.smc_sampler_results(context)
        ep = context.work.estimated_parameters
        npar = length(ep)
        @test smc.method == match(r"posterior_sampling_method='(\w+)'", smc_options(name)).captures[1]
        dime = smc.method == "dime_mcmc"
        # mode_compute, mh_replic and mh_drop have no effect
        n = name == "hs_options" ? 50 : name == "ds_options" ? 72 : 130
        @test size(r.mh_chains.draws) == (n, npar, 1) && smc.particles == r.mh_chains.draws[:, :, 1] && smc.logpost == r.mh_chains.logpost[:, 1]
        @test ep.posterior_mean == r.mh_statistics.mean ≈ vec(sum(smc.particles; dims = 1)) ./ n
        @test dime ? length(r.posterior_mode) == npar : isempty(r.posterior_mode)
        @test haskey(r.marginal_density, smc.method) == !dime && !haskey(r.marginal_density, "ModifiedHarmonicMean")
        @test r.convergence === nothing
        # the classical smoother at the posterior mean, as MATLAB
        @test r.smoother isa D.SmootherResults
        @test isfile(joinpath(tmp, name, "graphs", "$(name)_trace_lprob.png")) == dime
        # the priors are uniform: MATLAB's draws of the prior, particle by particle
        observations, varobs = smc_observations(context, name, tmp)
        target, s = D.smc_target(context, observations, varobs)
        x0 = haskey(m, "initial_particles") ? m["initial_particles"] : m["particles"][:, :, 1]
        x, lprior, loglik = D.smc_initial_particles(target, size(x0, 2), D.smc_prior_draws(context, s.perm, size(x0, 2), Xoshiro(1)))
        @test smc_draw_gap(x, x0) <= 1e-15
        if dime
            @test_throws "trace_plot:: DIME does not support the trace_plot command" D.trace_plot("PosteriorDensity", 1; context = context)
        end
    end
end

@testset "the estimation command and what follows it: hs_post" begin
    mktempdir() do tmp
        context = smc_run("hs_post", tmp)
        r = context.results.model_results[1].estimation
        n = size(D.smc_sampler_results(context).particles, 1)
        @test n == 70 && size(r.posterior_smoother.draws, 1) == size(D.posterior_irf_results(context).draws, 1) == size(D.posterior_moments_results(context).draws, 1) == 40
        particles = Set(eachrow(D.smc_sampler_results(context).particles))
        @test all(in(particles), eachrow(r.posterior_smoother.draws)) && all(in(particles), eachrow(D.posterior_irf_results(context).draws))
        @test size(r.posterior_smoother.mean_forecast.mean, 1) == 4 && r.smoother isa D.SmootherResults && context.workspaces[:forecast].horizon == 4
    end
end

# The posterior analyses at all the particles or at MATLAB's choice among them
@testset "posterior analyses at MATLAB's particles" begin
    name = "hs_post"
    m = smc_fixture(name)
    mktempdir() do tmp
        context = smc_run(name, tmp; edit = smc_model_only)
        observations, varobs = smc_observations(context, name, tmp)
        perm = D.matlab_parameter_order(context.work.estimated_parameters)
        iperm = invperm(perm)
        x = m["particles"][:, :, end]
        n = size(x, 2)
        out = (particles = x, logpost = zeros(n), loglikelihood = zeros(n), log_marginal_density = m["mdd"])
        o = D.EstimationOptions(sub_draws = n, mcmc_drop = 0.0, smoother = true, forecast = 4, nograph = true, posterior_nograph = true, display = false)
        smc_quiet(() -> D.store_smc_results!(context, smc_sampler(name), out, iperm, o))
        smc_quiet(() -> D.posterior_analyses!(context, observations, varobs, o, String[]))
        ps = context.results.model_results[1].estimation.posterior_smoother
        endo = String.(D.get_endogenous(context.symboltable))
        exo = String.(D.get_exogenous(context.symboltable))
        @test all(ps.successful) && size(ps.draws, 1) == n
        # MATLAB stops when the smoother is to run at every particle, which is the default below posterior_max_subsample_draws particles (GetAllPosteriorDraws.m)
        @test occursin("Operands to the logical AND (&&) and OR (||) operators", SMC_INFO[("all_particles", "failed")])
        @test ps.draws == transpose(x[iperm, :])
        # the smoother and the forecasts, the IRFs and the moments at MATLAB's choices of particles: with replacement among all of them
        chosen = Int.(m["subsamples"])
        @test size(chosen) == (40, 3) && all(in(1:n), chosen) && !allunique(chosen[:, 1])
        draws(c) = Matrix(transpose(x[iperm, chosen[:, c]]))
        ps = smc_quiet(() -> D.posterior_smoother(context, draws(3), observations, varobs; forecast = 4, display = false))
        k(v) = findfirst(==(v), endo)
        @test maximum(smc_gap(ps.smoothed_variables.mean[:, k(v)], y) for (v, y) in m["smoothed_mean"]) <= SMC_TOL
        @test maximum(smc_gap(ps.mean_forecast.mean[:, k(v)], y) for (v, y) in m["mean_forecast_mean"]) <= SMC_TOL
        irf = smc_quiet(() -> D.posterior_irf(context, draws(1), observations, varobs; variables = ["dy", "robs", "pinf"], irf = 5))
        @test maximum(smc_gap(irf.irf.mean[:, i, e], m["irf_mean"]["$(v)_$(exo[e])"]) for (i, v) in enumerate(irf.variables), e in eachindex(exo)) <= SMC_TOL
        moments = smc_quiet(() -> D.posterior_theoretical_moments(context, draws(2), observations, varobs; variables = ["dy", "robs"], ar = 1, nodecomposition = true))
        @test smc_gap(moments.covariance.mean[1, :], [m["moments_covariance_mean"][v]["dy"] for v in ("dy", "robs")]) <= SMC_TOL
        # then the classical smoother and its forecast at the posterior mean (MATLAB erases the results of the posterior smoother)
        @test !haskey(m["classical_smoothed"], "Mean")
        mu = collect(Float64, context.work.estimated_parameters.posterior_mean)
        smc_quiet(() -> D.estimation_smoother!(context, mu, observations, varobs, o))
        classical = context.results.model_results[1].estimation.smoother
        @test maximum(smc_gap(classical.smoothed_variables[:, findfirst(==(v), classical.endogenous_names)], y) for (v, y) in m["classical_smoothed"]) <= SMC_TOL
        forecast = smc_quiet(() -> D.estimation_forecast!(context, 4, 0.9, ["dy", "robs"]))
        @test maximum(smc_gap(forecast.Mean[v], m["classical_forecast"][v]) for v in ("dy", "robs")) <= SMC_TOL
        # Dynare.jl's own choice
        own, _, index = D.posterior_subsample(context.results.model_results[1].estimation.mh_chains, 0.0, 200)
        @test all(in(1:n), index) && length(unique(index)) > n / 2
    end
end

# the runs of a sampler in rows
smc_mean(x) = sum(x; dims = 1) ./ size(x, 1)
smc_variance(x) = sum(abs2, x .- smc_mean(x); dims = 1) ./ (size(x, 1) - 1)
smc_welch(a, b) = (smc_mean(a) .- smc_mean(b)) ./ sqrt.(smc_variance(a) ./ size(a, 1) .+ smc_variance(b) ./ size(b, 1))
smc_t(a, truth) = (smc_mean(a) .- transpose(truth)) ./ sqrt.(smc_variance(a) ./ size(a, 1))
smc_show(t) = join([@sprintf("%.2f", v) for v in t], " ")
smc_runs(file, key) = reduce(vcat, [transpose(parse.(Float64, split(l, ',')[(count(==(','), key)+2):end])) for l in smc_lines(file) if startswith(l, key)])

@testset "dime_mcmc on a posterior known exactly" begin
    # A Gamma distribution of shape 3 (mean 3, variance 3), a Beta(2,4) (1/3, 8/252) and a standard normal (dime_prior_run.m): the means and variances of the draws of 10 independent
    # runs (30 chains, the last 400 of 600 iterations) against the exact ones, a t test with 9 degrees of freedom, |t| <= 5. Without the Jacobian the densities are those of a Gamma of
    # shape 2 (mean 2) and about a Beta(1,3) (mean 0.27 and not 1/4: dime.m moves the bounds out by 0.01).
    truth = [3, 1/3, 0, 3, 8/252, 1]
    logp(x) = 2 * log(x[1]) - x[1] + log(x[2]) + 3 * log1p(-x[2]) - x[3]^2 / 2
    target = D.SMCTarget([logp], logp, [0.0, 0.0, -Inf], [Inf, 1.0, Inf]; prior_mean = truth[1:3])
    o = D.dime_options(D.DIMEOptions(nchain = 30, niter = 600, tune = 399), 3)
    j = zeros(10, 6)
    for k in 1:10
        rng = Xoshiro(k)
        x0 = [i == 1 ? -sum(log, rand(rng, 3)) : i == 2 ? sort(rand(rng, 5))[2] : randn(rng) for i in 1:3, _ in 1:30]
        out = D.dime_sampler(target, o, x0, [logp(x0[:, c]) for c in 1:30], D.SMCDefaultRandom(rng))
        kept = reshape(out.chains[201:end, :, :], :, 3)
        j[k, :] = hcat(smc_mean(kept), smc_variance(kept))
    end
    t = Dict("Dynare.jl" => smc_t(j, truth), (kind => smc_t(smc_runs("dime_prior.csv", kind * ","), truth) for kind in ("corrected", "start", "stock"))...)
    for (kind, v) in t
        println("  exact posterior, $kind: t = ", smc_show(v))
    end
    @test maximum(abs, t["Dynare.jl"]) <= 5
    @test maximum(abs, t["corrected"]) <= 5
    # the stock dime.m, and with the correction of its start only
    for kind in ("stock", "start")
        @test t[kind][1] < -5 && t[kind][2] < -5
        @test abs(smc_mean(smc_runs("dime_prior.csv", kind * ","))[1] - 2) < 0.1
    end
end

@testset "statistics of independent runs: $name" for name in ("st_hssmc", "st_dsmh", "st_dime")
    # Welch's test of equal means, for each parameter and the log marginal density, of 10 runs of MATLAB and 5 of Dynare.jl with their own random numbers: |t| <= 5
    m = name == "st_dime" ? smc_runs("dime_statistics.csv", "st_dime,corrected,") : smc_runs("statistics.csv", name * ",")
    mktempdir() do tmp
        context = smc_run(name, tmp; edit = smc_model_only)
        observations, varobs = smc_observations(context, name, tmp)
        perm = D.matlab_parameter_order(context.work.estimated_parameters)
        o = D.EstimationOptions(display = false, nograph = true, nodiagnostic = true, sub_draws = 0)
        j = zeros(5, size(m, 2))
        for k in axes(j, 1)
            smc_quiet(() -> D.estimation_smc!(context, observations, varobs, smc_sampler(name), o, String[]; rng = Xoshiro(k)))
            r = D.smc_sampler_results(context)
            j[k, :] = isnan(r.log_marginal_density) ? r.mean[perm] : vcat(r.mean[perm], r.log_marginal_density)
        end
        # GetPosteriorMeanVariance.m divides DIME's sums by the number of parameters
        scale = name == "st_dime" ? length(perm) / size(D.smc_sampler_results(context).particles, 1) : 1.0
        m = m .* scale
        t = smc_welch(j, m)
        println("  $name: t = ", smc_show(t))
        @test size(m, 1) == 10 && maximum(abs, t) <= 5
        if name == "st_dime"
            # dsmh samples the same posterior: DIME agrees with 10 runs of it in MATLAB (200 particles), the stock dime.m doesn't
            d = smc_runs("dime_statistics.csv", "large_dsmh,corrected,")[:, 1:4]
            s0 = smc_runs("dime_statistics.csv", "st_dime,stock,") .* scale
            println("  against dsmh: Dynare.jl t = ", smc_show(smc_welch(j, d)), "; corrected dime.m t = ", smc_show(smc_welch(m, d)), "; stock dime.m t = ", smc_show(smc_welch(s0, d)))
            println("  means: dsmh ", smc_show(smc_mean(d)), "; Dynare.jl ", smc_show(smc_mean(j)), "; corrected ", smc_show(smc_mean(m)), "; stock ", smc_show(smc_mean(s0)))
            @test size(d, 1) == size(s0, 1) == 10
            @test maximum(abs, smc_welch(j, d)) <= 5 && maximum(abs, smc_welch(m, d)) <= 5
            @test maximum(abs, smc_welch(s0, d)) > 5
        end
        # the threads don't change the draws
        a = D.smc_sampler_results(context).particles
        smc_quiet(() -> D.estimation_smc!(context, observations, varobs, smc_sampler(name), o, String[]; rng = Xoshiro(size(j, 1)), threaded = false))
        @test D.smc_sampler_results(context).particles == a
    end
end

@testset "options and errors" begin
    options(method, list = "") = D.posterior_sampler_options(method, replace(list, "'" => "''"))
    @test options("hssmc") == D.HSSMCOptions(25, 2.0, 20000, 0.5, 0.25)
    @test options("dsmh") == D.DSMHOptions(25, 20, 200, 10, 10, 0.2, 0.3, 10)
    @test isequal(options("dime_mcmc"), D.DIMEOptions(1500, -1, -1, 0.1, 1e-5, NaN, 10, 0.999))
    d = D.dime_options(options("dime_mcmc"), 36)
    @test (d.nchain, d.tune, d.gamma) == (180, 278, 2.38 / sqrt(72))
    @test_throws "posterior_sampling_method = 'independent_metropolis_hastings' is not supported yet" options("independent_metropolis_hastings")
    @test options("online") isa D.OnlineOptions      # ../online_filter
    @test_throws "Unknown posterior_sampling_method option smc" options("smc")
    @test_throws "hssmc: steps must be an integer" options("hssmc", "'steps',2.5")
    @test_throws "the value of particles must be a number" options("hssmc", "'particles','many'")
    @test_throws "alpha0 < alpha1" options("dsmh", "'alpha0',0.5")
    # what MATLAB stops with
    @test SMC_INFO[("few", "failed")] == "Matrix must be positive definite." == SMC_INFO[("overflow", "failed")]
    @test occursin("DSMH requires M to divide N*G = 25 evenly", SMC_INFO[("indivisible", "failed")])
    @test_throws "DSMH requires M to divide N*G = 25 evenly" smc_sampler("indivisible")
    @test occursin("DIME requires nchain to be at least 6 (got 5)", SMC_INFO[("nchain5", "failed")])
    @test_throws "DIME requires nchain to be at least 7 (got 5)" D.dime_options(smc_sampler("nchain5"), 4)
    @test !isempty(SMC_INFO[("nchain6", "failed")])                      # MATLAB: randi on an empty interval
    @test_throws "DIME requires nchain to be at least 7 (got 6)" D.dime_options(smc_sampler("nchain6"), 4)
    for (case, text) in (("tune_large", "(tune=5) exceeds number of iterations (niter=4)"), ("default_tune", "(tune=2500) exceeds number of iterations (niter=4)"))
        @test occursin(text, SMC_INFO[(case, "failed")])
        @test_throws text D.dime_options(smc_sampler(case), 4)
    end
    @test !isempty(SMC_INFO[("tune_niter", "failed")])                   # MATLAB: index 0 when the draws are read
    @test_throws "tune must be nonnegative and below niter = 4 (got 4)" D.dime_options(smc_sampler("tune_niter"), 4)
    # dime.m gives the inversion filter one argument too many
    @test SMC_INFO[("dime_ivf", "failed")] == "Too many input arguments."
    # MATLAB runs one step and gives the draws of the prior
    @test isempty(SMC_INFO[("one_step", "failed")])
    @test_throws "hssmc: steps must be at least 2 (got 1)" smc_sampler("one_step")
    # with dsmh, MATLAB's get_posterior_subsample.m gives no draws; with sub_draws the number of particles GetAllPosteriorDraws.m stops, as with hssmc
    @test occursin("pdraws", SMC_INFO[("dsmh_irf", "failed")]) && occursin("Operands to the logical AND (&&)", SMC_INFO[("dsmh_smoother", "failed")])
    mktempdir() do tmp
        @test_throws "the covariance matrix of the particles is not positive definite" smc_run("few", tmp)
        @test size(D.smc_sampler_results(smc_run("dime_ivf", tmp)).particles) == (44, 9)
        context = smc_run("dsmh_irf", tmp)
        @test size(D.posterior_irf_results(context).draws) == (5, 4)
        @test_throws "mh_posterior_mode_estimation with posterior_sampling_method = 'dime_mcmc' is not supported yet" smc_run("nchain6", tmp; edit = o -> o * ", mh_posterior_mode_estimation")
    end
end

@testset "the samplers' parts" begin
    # weights whose exponentials overflow or underflow, where MATLAB's are NaN
    w, l, e = D.smc_reweight(fill(0.25, 4), [-5000.0, -5000 + log(3), -9000, -Inf])
    @test w ≈ [0.25, 0.75, 0, 0] && l ≈ -5000 && e ≈ 1 / (0.0625 + 0.5625)
    @test D.smc_reweight([0.5, 0.5], [800.0, 800.0])[2] ≈ 800
    @test D.kitagawa([0.1, 0.2, 0.3, 0.4], 0.5) == [2, 3, 4, 4]
    @test D.kitagawa([0.1, 0.2, 0.3, 0.4], 0.5, 2) == [2, 4]
    @test D.logsumexp([1000.0, 1000.0]) ≈ 1000 + log(2) && D.logsumexp([-Inf, 3.0]) == 3
    # chol_SE.m's own unit tests
    A = [4.0 2 1; 2 5 3; 1 3 6]
    @test D.chol_SE(A) ≈ cholesky(A).U
    for B in ([1.0 1 0; 1 1 1; 0 1 1], [1.0 2; 2 1], -A, [2.0 -1 0 0 0; -1 2 -1 0 0; 0 -1 0 -1 0; 0 0 -1 2 -1; 0 0 0 -1 2])
        R = D.chol_SE(B)
        @test istriu(R) && isdiag(round.(R'R - B; digits = 10)) && all(>=(-1e-10), diag(R'R - B)) && all(>(0), eigvals(Symmetric(R'R)))
    end
    @test only(D.chol_SE(fill(4.0, 1, 1))) == 2 && only(D.chol_SE(zeros(1, 1))) ≈ sqrt(cbrt(eps()))
end
end
