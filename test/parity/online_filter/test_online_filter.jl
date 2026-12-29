# Parity test of the online filter, estimation(posterior_sampling_method = 'online'), against MATLAB Dynare 7.2. Fixtures, method and tolerances: README.md here.
using Dynare
using LinearAlgebra
using Dynare.Printf: @printf
using Test

include("../preprocessor_binary.jl")

const OF_DIR = @__DIR__
const OF_TOL = 1e-9          # |Julia - MATLAB| <= OF_TOL * max(1, |MATLAB|)

of_num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)
of_gap(j::Real, m::Real) = (isnan(j) && isnan(m)) || j == m ? 0.0 : isfinite(j) && isfinite(m) ? abs(j - m) / max(1.0, abs(m)) : Inf
of_gap(j::AbstractArray, m::AbstractArray) = size(j) == size(m) ? maximum(of_gap.(j, m); init = 0.0) : Inf
of_cases(file) = [(c = String.(strip.(split(l, '|'))); c[1] => c[2:end]) for l in eachline(joinpath(OF_DIR, file)) if !startswith(l, "#") && !isempty(strip(l))]
of_table(file, value) = Dict((String(r[1]), String(r[2])) => value(r[3])
                             for r in (split(l, ','; limit = 3) for l in eachline(joinpath(OF_DIR, file)) if !startswith(l, "#")))
of_error(f) = try
    f()
    ""
catch e
    sprint(showerror, e)
end

const OF_TMP = mktempdir()
for f in ("nkm.inc", "nkm_states.inc", "sw.inc", "sw_growth.inc", "dsge.inc", "small.inc", "dsge_data.csv", "small_data.csv", "nkm_missing.csv")
    cp(joinpath(OF_DIR, "../particle_filters", f), joinpath(OF_TMP, f))
end
for f in (filter(endswith(".inc"), readdir(OF_DIR))..., "../sw2007/usmodel_data.csv", "../sw2007/sw2007_common.inc", "../occbin_nkm/nkm_data.csv")
    cp(joinpath(OF_DIR, f), joinpath(OF_TMP, basename(f)))
end

# the data of the models, as online_lib.m
const OF_DATA = Dict("nkm_online" => "datafile='nkm_data.csv', nobs=8", "nkm" => "datafile='nkm_data.csv', nobs=8", "nkm_missing" => "datafile='nkm_missing.csv'",
                     "small" => "datafile='small_data.csv'", "sw_online" => "datafile='usmodel_data.csv', first_obs=71, nobs=8", "dsge_online" => "datafile='dsge_data.csv', nobs=50",
                     "liu_west" => "datafile='dsge_data.csv', nobs=50")
of_command(model, sampler, options) = "estimation(posterior_sampling_method='online', $(sampler == "-" ? "" : "posterior_sampler_options=($sampler), ")$options, $(OF_DATA[model]), " *
                                      "plot_priors=0, nograph, nodisplay, graph_format=none);\n"
of_define(define) = define == "-" ? "" : "@#define $define\n"
function of_run(name, model, define, commands)
    write(joinpath(OF_TMP, "$name.mod"), of_define(define) * "@#include \"$(replace(model, "_missing" => "")).inc\"\n$commands")
    return cd(() -> dynare("$name.mod", "stoponerror"), OF_TMP)
end

const OF_HERE = pwd()
try
cd(OF_TMP)
@testset "online filter (MATLAB Dynare 7.2)" begin
D = Dynare
cases = of_cases("cases.txt")
values = of_table("values.csv", s -> of_num.(split(s, ',')))
names = of_table("names.txt", String)
clouds = D.MAT.matread(joinpath(OF_DIR, "clouds.mat"))

# One context for each model (and macro variable) and the options of its cases as the preprocessor gives them: the model solved at their highest order, and a file with the commands
# that is only preprocessed
contexts, options, fields = Dict{Any, Any}(), Dict{String, Any}(), Dict{String, Any}()
for key in unique((c[1], c[2]) for (_, c) in cases)
    model, define = key
    mine = [(n, c) for (n, c) in cases if (c[1], c[2]) == key]
    tag = "of_$(model)_$(replace(define, r"\W" => ""))"
    # (the derivatives of the model up to the order of the cases)
    order = maximum(parse(Int, match(r"order=(\d)", c[4]).captures[1]) for (_, c) in mine)
    contexts[key] = of_run(tag, model, define, order == 1 ? "" : "stoch_simul(order=$order, irf=0, noprint);\n")
    write(joinpath(OF_TMP, "$(tag)_options.mod"), of_define(define) * "@#include \"$model.inc\"\n" * join(of_command(model, c[3], c[4]) for (_, c) in mine))
    D.dynare_preprocess("$(tag)_options.mod", Any[])
    j = D.read_preprocessor_json(joinpath(OF_TMP, "$(tag)_options", "model", "json", "modfile.json"))
    list = [s for s in j["statements"] if s["statementName"] == "estimation"]
    @assert length(list) == length(mine)
    for ((n, _), s) in zip(mine, list)
        fields[n] = s
    end
end

# the estimation command after its checks, with the random numbers `r`
function of_replay(context, field, r, after)
    o = D.translate_estimation_options(field["options"])
    context.workspaces[:prior_trunc] = Float64(get(o, "prior_trunc", 0.0))
    sampler = D.posterior_sampler_options(o["posterior_sampling_method"], get(o, "posterior_sampler_options", ""))
    e = D.EstimationOptions(; NamedTuple(Symbol(k) => v for (k, v) in o)..., display = false)
    e = D.nonlinear_estimation_options(context, D.online_estimation_options(context, e, sampler))
    varobs = context.work.observed_variables
    observations = D.get_transposed_data!(context, e.datafile, e.data, varobs, e.first_obs, e.last_obs, e.nobs)
    context.work.likelihood = D.with_fields(context.work.likelihood; lik_init = e.lik_init)
    x0 = D.get_initial_value_or_mean(context = context)
    D.set_estimated_parameters!(context, x0)
    D.online_estimation!(context, x0, observations, varobs, sampler, e, String[]; rng = r, after_period = after)
    return D.online_filter_results(context)
end

@testset "replay of MATLAB's random numbers" begin
    for (name, c) in cases
        context = deepcopy(contexts[(c[1], c[2])])
        k = clouds[name]
        r = D.OnlineReplay(vec(k["draws"]) ./ 1e6, k["prior"])
        gaps = Dict{String, Float64}()
        worst!(what, j, m) = (gaps[what] = max(get(gaps, what, 0.0), of_gap(j, m)))
        periods = 0
        after = function (t, p)
            periods += 1
            worst!("parameters", p.xparam, k["xparam"][:, :, t])
            worst!("states", p.states, k["states"][:, :, t])
            worst!("weights", p.weights, k["weights"][:, t])
            worst!("first stage", p.tau, k["tau"][:, t])
            @test p.tries == vec(k["tries"][:, t]) && p.updated == (k["updates"][t] == 1)
        end
        results = of_replay(context, fields[name], r, after)
        ep = context.work.estimated_parameters
        perm = D.matlab_parameter_order(ep)
        T, np = size(k["weights"], 2), length(perm)
        @test periods == T
        # every random number of MATLAB, and no other
        @test r.numbers.position == length(r.numbers.values) && r.position == size(r.prior, 2)
        @test D.estimated_matlab_names(ep)[perm] == split(names[(name, "parameters")], ';')
        m = q -> values[(name, q)]
        for q in (:mean, :median, :std, :lb95, :ub95)
            worst!("trajectories", vec(getfield(results, q)[perm, :]), m(String(q)))
        end
        worst!("final particles", results.parameters[perm, :], k["param"])
        if haskey(names, (name, "message"))
            # MATLAB stops at its graph with this number of parameters (README.md)
            @test ceil(Int, sqrt(np))*floor(Int, sqrt(np)) < np
        else
            e = context.results.model_results[1].estimation
            s = e.mh_statistics
            for (j, q) in ((s.mean, "posterior_mean"), (s.median, "posterior_median"), (s.var, "posterior_variance"), (sqrt.(s.var), "posterior_std"), (s.hpd_lb, "posterior_hpdinf"),
                           (s.hpd_ub, "posterior_hpdsup"), (results.particle_mean, "metropolis_mean"))
                worst!("posterior", j[perm], m(q))
            end
            worst!("posterior", vec(permutedims(s.deciles[perm, :])), m("posterior_deciles"))
            worst!("posterior", vec(results.particle_variance[perm, perm]), m("metropolis_variance"))
            haskey(values, (name, "posterior_density")) && worst!("density", reduce(vcat, vec.(D.posterior_density_results(context).posterior_density[perm])), m("posterior_density"))
            @test ep.posterior_mean == s.mean && context.work.params[ep.index[end]] == s.mean[end]
            if haskey(values, (name, "smoothed_variables"))
                orig = context.models[1].original_endogenous_nbr
                worst!("classical smoother", vec(e.smoother.smoothed_variables[:, 1:orig]), m("smoothed_variables"))
                worst!("classical smoother", vec(e.smoother.smoothed_shocks), m("smoothed_shocks"))
            else
                @test e.smoother === nothing
            end
            if haskey(values, (name, "forecast_mean"))
                f = D.forecast_results(context)
                worst!("forecast", reduce(vcat, f.Mean[v] for v in split(names[(name, "endogenous")], ';')), m("forecast_mean"))
            end
        end
        for (what, g) in gaps
            @test g <= OF_TOL
        end
        @printf("  %-26s %s\n", name, join(("$w $(round(g; sigdigits = 2))" for (w, g) in sort(collect(gaps))), ", "))
    end
end

@testset "options without effect" begin
    # the resampling of the filter is always Kitagawa's, and at order 3 it has no pruning: MATLAB's own particles are the same
    for (name, other) in (("nkm_order2", "nkm_order2_stratified"), ("nkm_order2", "nkm_order2_smooth"))
        @test all(q -> clouds[name][q] == clouds[other][q], ("draws", "prior", "xparam", "states", "weights"))
    end
    # (at order 3 MATLAB's decision rules are not the same to the last bit from one run to the next)
    @test all(q -> of_gap(clouds["nkm_order3"][q], clouds["nkm_order3_pruning"][q]) <= OF_TOL, ("draws", "prior", "xparam", "states", "weights"))
    # at order 2 pruning has one
    @test of_gap(clouds["nkm_order2"]["states"], clouds["nkm_order2_pruning"]["states"]) > 1e-6
end

@testset "draws from the prior that rounding decides" begin
    # MATLAB keeps a draw of the parameters, or not, as it computes the residuals of the steady state: with the priors of Dynare's own test file the outcome of many draws changes when the
    # parameters move by 1e-13 (README.md), with those of dsge_online.inc that of none
    codes(model) = [parse.(Int, r[3:end]) for r in (split(l, ',') for l in eachline(joinpath(OF_DIR, "edges.csv")) if !startswith(l, "#")) if r[1] == model]
    undecided(list) = count(c -> any(==(0), c) && any(!=(0), c), list)
    a, b = codes("liu_west"), codes("dsge_online")
    @printf("  draws whose outcome changes in MATLAB: %d of %d (liu_west.inc), %d of %d (dsge_online.inc)\n", undecided(a), length(a), undecided(b), length(b))
    @test length(a) == length(b) == 150 && undecided(b) == 0 && undecided(a) > 0
end

# the filter alone with Dynare.jl's random numbers
function of_filter(context, name; kwargs...)
    o = D.translate_estimation_options(fields[name]["options"])
    sampler = D.posterior_sampler_options("online", o["posterior_sampler_options"])
    e = D.EstimationOptions(; NamedTuple(Symbol(k) => v for (k, v) in o)..., display = false)
    varobs = context.work.observed_variables
    observations = D.get_transposed_data!(context, e.datafile, e.data, varobs, e.first_obs, e.last_obs, e.nobs)
    return D.run_online_filter!(context, D.get_initial_value_or_mean(context = context), observations, varobs, sampler, e; kwargs...)
end

@testset "Dynare.jl's random numbers" begin
    context = deepcopy(contexts[("nkm_online", "-")])
    # the same numbers for any number of tasks, and the same ones a second time
    r = of_filter(context, "nkm_order2_pruning"; threaded = false)
    for threaded in (true, false)
        other = of_filter(context, "nkm_order2_pruning"; threaded = threaded)
        @test other.parameters == r.parameters && other.mean == r.mean && other.effective_particles == r.effective_particles
    end
    # the global generator is not moved
    D.Random.seed!(1)
    a = rand()
    D.Random.seed!(1)
    of_filter(context, "nkm_order1")
    @test rand() == a
    # 40 seeds on each side: the mean and the standard deviation of each parameter after the last observation. The averages are within four standard errors, and the largest distance
    # between the distribution functions is below the Kolmogorov-Smirnov bound at 0.1%
    matlab = [of_num.(split(l, ',')[2:end]) for l in eachline(joinpath(OF_DIR, "seeds.csv")) if !startswith(l, "#")]
    perm = D.matlab_parameter_order(context.work.estimated_parameters)
    julia = map(1:length(matlab)) do seed
        r = of_filter(context, "nkm_order1"; rng = D.Random.Xoshiro(seed))
        vcat(r.mean[perm, end], r.std[perm, end])
    end
    average(x) = sum(x)/length(x)
    variance(x) = sum(abs2, x .- average(x))/(length(x) - 1)
    n = length(matlab)
    @test n == 40
    for k in eachindex(matlab[1])
        j, m = getindex.(julia, k), getindex.(matlab, k)
        t = (average(j) - average(m))/sqrt((variance(j) + variance(m))/n)
        distance = maximum(abs(count(<=(x), j) - count(<=(x), m))/n for x in vcat(j, m))
        @printf("  %-4s of parameter %d: %.5g (MATLAB %.5g), t = %.2f, distance of the distribution functions %.3f\n", k <= length(perm) ? "mean" : "std", mod1(k, length(perm)), average(j), average(m), t,
                distance)
        @test abs(t) < 4 && distance < 1.949*sqrt(2/n)
    end
end

@testset "the command" begin
    # with its graphs and MATLAB's files
    write(joinpath(OF_TMP, "of_graph.mod"), "@#include \"nkm_online.inc\"\nestimation(posterior_sampling_method='online', posterior_sampler_options=('particles',40), order=1, " *
                                            "$(OF_DATA["nkm_online"]), nodisplay, plot_priors=0);\n")
    context = dynare("of_graph.mod", "stoponerror")
    r = D.online_filter_results(context)
    ep = context.work.estimated_parameters
    perm = D.matlab_parameter_order(ep)
    folder = joinpath(OF_TMP, "of_graph", "online")
    @test sort(filter(endswith(".mat"), readdir(folder))) == sort(vcat("parameters_particles_final.mat", ["parameters_particles-$t.mat" for t in 1:8]))
    @test D.MAT.matread(joinpath(folder, "parameters_particles_final.mat"))["param"] == r.parameters[perm, :]
    @test size(D.MAT.matread(joinpath(folder, "parameters_particles-3.mat"))["xparam"]) == (5, 40)
    @test r.figure.files == [joinpath(D.online_folder(context), "param_traj_1.png")] && all(isfile, r.figure.files)
    @test (r.figure.nr, r.figure.nc, length(r.figure.panels)) == (3, 2, 5)
    panel = r.figure.panels[1]
    @test panel.series[1].y == r.ub95[perm[1], :] && panel.series[2].y == r.lb95[perm[1], :] && panel.series[3].y == r.mean[perm[1], :]
    densities = D.posterior_density_results(context)
    @test densities.prior_density !== nothing && all(isnan, densities.posterior_mode) && all(isfile, densities.files) && !isempty(densities.files)
    e = context.results.model_results[1].estimation
    @test isempty(e.posterior_mode) && e.mh_chains === nothing && isnan(e.mh_statistics.log_marginal_density_mhm) && isempty(e.marginal_density)
    @test ep.posterior_mean == e.mh_statistics.mean && e.smoother !== nothing
    # with 3 and 7 parameters the graph of MATLAB has too few panels
    for n in (3, 7, 8)
        f = D.online_figure(string.(1:n), rand(n, 2), rand(n, 2), rand(n, 2))
        @test f.nr*f.nc >= n && f.nr == ceil(Int, sqrt(n))
    end
end

@testset "what MATLAB does with other commands" begin
    behaviour = Dict{String, String}()
    current = ""
    for l in eachline(joinpath(OF_DIR, "matlab_behaviour.txt"))
        startswith(l, "#") && continue
        startswith(l, "  ") ? (behaviour[current] *= l * "\n") : (current = String(l); behaviour[current] = "")
    end
    list = Dict(of_cases("behaviour_cases.txt"))
    run(name) = (c = list[name]; of_run("b_" * name, c[1], c[2], of_command(c[1], c[3], c[4])))
    stops = [
        "missing_errors" => "the online filter requires as many measurement errors as observed variables", "two_errors" => "the online filter requires as many measurement errors as observed variables",
        "missing_errors_order2" => "particle filtering requires measurement error on the observables", "missing_data" => "the online filter does not support missing observations",
        "no_shock" => "every shock needs a variance", "order4" => "the online filter works at order 1 to 3", "loglinear" => "loglinear with posterior_sampling_method = 'online' is not supported",
        "initialization4" => "Unknown initialization option!", "unit_root" => "no stable equilibrium", "unit_root_init3" => "no stable equilibrium",
        "delta_one" => "liu_west_delta must be at least 1/3 and below 1", "delta_small" => "liu_west_delta must be at least 1/3 and below 1",
        "delta_quarter" => "liu_west_delta must be at least 1/3 and below 1", "one_try" => "liu_west_max_resampling_tries must be at least 2",
        "second_fifty" => "particles must be a multiple of 40", "four_particles" => "4 particles for 5 estimated parameters",
        "filter_delta_negative" => "the liu_west_delta option takes a positive argument", "filter_sampler_unknown" => "the posterior_sampler option takes either",
        "smoother_order2" => "Estimation::mcmc: Particle Smoothers are not yet implemented.", "smoother_all" => "smoother, filter_step_ahead and forecast with",
        "forecast_all" => "smoother, filter_step_ahead and forecast with", "smoother_subdraws" => "smoother, filter_step_ahead and forecast with",
        "smoother_many_subdraws" => "smoother, filter_step_ahead and forecast with", "bayesian_irf" => "bayesian_irf with", "moments" => "moments_varendo with",
        "load" => "SMC does not yet support the load_mh_file option."]
    runs = ["unknown_option" => r"Unknown option \(no_such_option\)", "filter_sampler" => r"posterior_sampler has no effect", "order1_filter_options" => r"no effect with order = 1",
            "no_subdraws" => nothing, "liu_west_original" => nothing, "search_and_mcmc" => r"mode_compute.*mh_replic.*no effect on the online filter", "posterior_mode" => r"mh_posterior_mode_estimation.*no effect"]
    @test sort(first.(vcat(stops, runs))) == sort(collect(keys(list))) == sort(collect(keys(behaviour)))
    # both stop: the words of Dynare.jl's message
    for (name, message) in stops
        @test occursin("  error:", behaviour[name])
        text = of_error(() -> run(name))
        @test occursin(message, text)
    end
    # both run
    for (name, log) in runs
        @test occursin("  runs", behaviour[name])
        logs, context = Test.collect_test_logs(() -> run(name); min_level = D.Logging.Info)
        @test log === nothing || any(l -> occursin(log, string(l.message)), logs)
        @test D.online_filter_results(context) !== nothing
    end
end
end
finally
    cd(OF_HERE)
end
