# Parity test of the nonlinear filters, estimation(order = 2) and estimation(order = 3), against MATLAB Dynare 7.2. Fixtures, method and tolerances: README.md here.
using Dynare
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf
using Test

include("../measured_noise.jl")
include("../preprocessor_binary.jl")

const PF_DIR = @__DIR__
const PF_TOL = 1e-9          # |Julia - MATLAB| <= PF_TOL * max(1, |MATLAB|)
# listed as ill conditioned: the filters whose weights are ratios of normal densities of the states with nearly singular covariance matrices (README.md)
pf_ill_conditioned(name) = occursin(r"(^|_)(gf|gmf|cpf_mjp)(_|$)", name)

pf_num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)
pf_rows(file) = [split(l, ',') for l in eachline(joinpath(PF_DIR, file)) if !startswith(l, "#")]
pf_gap(j::Real, m::Real) = (isnan(j) && isnan(m)) || j == m ? 0.0 : isfinite(j) && isfinite(m) ? abs(j - m) / max(1.0, abs(m)) : Inf
pf_gap(j::AbstractArray, m::AbstractArray) = size(j) == size(m) ? maximum(pf_gap.(j, m); init = 0.0) : Inf
function pf_cases(file)
    lines = [String.(strip.(split(l, '|'))) for l in eachline(joinpath(PF_DIR, file)) if !startswith(l, "#") && !isempty(strip(l))]
    return [c[1] => c[2:end] for c in lines]
end
pf_error(f) = try
    f()
    ""
catch e
    sprint(showerror, e)
end

const PF_TMP = mktempdir()
for f in (filter(f -> endswith(f, ".inc") || f in ("dsge_data.csv", "small_data.csv", "nkm_missing.csv"), readdir(PF_DIR))..., "../sw2007/usmodel_data.csv", "../sw2007/sw2007_common.inc", "../occbin_nkm/nkm_data.csv")
    cp(joinpath(PF_DIR, f), joinpath(PF_TMP, basename(f)))
end

# the data of the models, as pf_lib.m
const PF_DATA = Dict("nkm" => "datafile='nkm_data.csv', nobs=40", "sw" => "datafile='usmodel_data.csv', first_obs=71, nobs=20",
                     "dsge" => "datafile='dsge_data.csv', nobs=30")
const PF_NO_SEARCH = "mode_compute=0, mh_replic=0, cova_compute=0, plot_priors=0, nograph"

function pf_run(name, model, define, commands)
    write(joinpath(PF_TMP, "$name.mod"), (define == "-" ? "" : "@#define $define\n") * "@#include \"$model.inc\"\n$commands\n")
    return cd(() -> dynare("$name.mod", "stoponerror"), PF_TMP)
end

# one context for each model (and macro variable), solved up to order 3 for the NKM, and the options of the estimation commands `list` as the preprocessor gives them
const PF_CONTEXTS = Dict{Tuple{String, String}, Any}()
function pf_context(model, define)
    get!(PF_CONTEXTS, (model, define)) do
        tag = "pf_$(model)_$(replace(define, r"\W" => ""))"
        orders = model == "nkm" && define == "-" ? "2 3" : "2"
        pf_run(tag, model, define, join(["estimation(order=$k, $(PF_DATA[model]), $PF_NO_SEARCH, filter_algorithm=nlkf, proposal_approximation=cubature$(model == "sw" ?
                                          ", nonlinear_filter_initialization=3" : ""));" for k in split(orders)], "\n"))
    end
end
function pf_options(cases; search = false)
    options = Dict{String, Any}()
    for key in unique((c[1], c[2]) for (_, c) in cases)
        mine = [(n, c) for (n, c) in cases if (c[1], c[2]) == key]
        model, define = key
        # the pinned preprocessor doesn't know the option pruning of estimation, which only cpf reads
        PP_72 || (mine = [(n, [c[1], c[2], replace(c[3], " pruning," => "")]) for (n, c) in mine])
        tag = "pf_options_$(search)_$(model)_$(replace(define, r"\W" => ""))"
        write(joinpath(PF_TMP, "$tag.mod"), (define == "-" ? "" : "@#define $define\n") * "@#include \"$model.inc\"\n" *
              join(["estimation($(c[3]), $(PF_DATA[model])$(search ? "" : ", " * PF_NO_SEARCH));\n" for (_, c) in mine]))
        cd(() -> Dynare.dynare_preprocess("$tag.mod", Any[]), PF_TMP)
        j = Dynare.read_preprocessor_json(joinpath(PF_TMP, tag, "model", "json", "modfile.json"))
        list = [s["options"] for s in j["statements"] if s["statementName"] == "estimation"]
        @assert length(list) == length(mine)
        for ((n, _), o) in zip(mine, list)
            options[n] = Dynare.EstimationOptions(; NamedTuple(Symbol(k) => v for (k, v) in Dynare.translate_estimation_options(o))...)
        end
    end
    return options
end

function pf_observations(context, o)
    varobs = context.work.observed_variables
    data = cd(() -> Dynare.get_transposed_data!(context, o.datafile, o.data, varobs, o.first_obs, o.last_obs, o.nobs), PF_TMP)
    return data, varobs
end

# the files of a model are read in relation to the current folder
const PF_HERE = pwd()
try
cd(PF_TMP)
@testset "nonlinear filters (MATLAB Dynare 7.2)" begin
D = Dynare
cases = pf_cases("cases.txt")
values = Dict((String(r[1]), parse(Int, r[2]), String(r[3])) => pf_num.(filter(!isempty, r[4:end])) for r in pf_rows("values.csv"))
points = Dict((String(r[1]), parse(Int, r[2])) => pf_num.(r[3:end]) for r in pf_rows("points.csv"))
draws = D.MAT.matread(joinpath(PF_DIR, "draws.mat"))
pf_draws(k) = k == 0 ? Float64[] : vec(draws["d$(Int(k))"]) ./ 1e6
options = pf_options(cases)

# a check of `julia` against `matlab`: the plain tolerance, or the measured-noise criterion for a listed quantity (../measured_noise.jl)
moves = Dict((String(r[1]), parse(Int, r[2]), String(r[3])) => pf_num.(r[4:end]) for r in pf_rows("noise.csv"))
function pf_check(name, p, quantity, julia, matlab)
    if pf_ill_conditioned(name)
        @test measured_noise_check("$name, $p, $quantity", vec(julia), vec(matlab), moves[(name, p, quantity)]).ok
    else
        @test pf_gap(julia, matlab) <= PF_TOL
    end
end

@testset "the likelihood at given parameters" begin
    worst = Dict{Symbol, Float64}()
    for (name, c) in cases
        o = options[name]
        context = pf_context(c[1], c[2])
        observations, varobs = pf_observations(context, o)
        filter_options = D.nonlinear_filter_options(o.particle, o.order; pruning = o.pruning)
        e = D.nonlinear_estimation_options(context, o)
        saved = context.work.likelihood
        context.work.likelihood = D.with_fields(saved; lik_init = e.lik_init, presample = o.presample)
        ep = context.work.estimated_parameters
        iperm = invperm(D.matlab_parameter_order(ep))
        for p in 1:2
            m = q -> values[(name, p, q)]
            simulation, filter_draws = D.ReplayedDraws(pf_draws(m("simulation")[1])), D.ReplayedDraws(pf_draws(m("filter")[1]))
            sample = D.NonlinearSample(observations, filter_options; filter_rng = () -> filter_draws, simulation_rng = () -> simulation)
            ssws = D.SSWs(context, sample.data, varobs)
            θ = points[(name, p)][iperm]
            fval, info1, info4, dlik = D.newrat_objective(context, sample, varobs; workspace = ssws)(θ)
            lik = copy(ssws.lik)
            @test isempty(dlik)
            if m("fval")[2] == -1
                # MATLAB stops with an error (messages.txt): a rejection of the point here, and an error at the initial values
                @test (fval, info1, info4) == (Inf, 50, 0.1)
                filter_draws.position = 0
                @test_throws D.NonlinearFilterError D.loglikelihood(θ, context, sample, ssws)
                continue
            end
            @test [info1, info4] == m("fval")[2:3]
            if info1 != 0
                @test fval == Inf
                continue
            end
            pf_check(name, p, "fval", [fval], m("fval")[1:1])
            pf_check(name, p, "lik", lik, m("lik"))
            # every random number of MATLAB, and no other
            @test filter_draws.position == length(filter_draws.values) && simulation.position == length(simulation.values)
            # the distribution of the initial states
            simulation.position = 0
            D.set_estimated_parameters!(context, θ)
            rf = D.nonlinear_reduced_form(context, sample, ssws)
            @test pf_gap(rf.initial_mean, m("mean")) <= PF_TOL && pf_gap(vec(rf.initial_variance), m("variance")) <= PF_TOL
            worst[filter_options.algorithm] = max(get(worst, filter_options.algorithm, 0.0), pf_gap(fval, m("fval")[1]))
            get(ENV, "PF_VERBOSE", "") == "" || @printf("  %-32s %d %.12g gaps %.1e %.1e (moves %.1e %.1e)\n", name, p, fval, pf_gap(fval, m("fval")[1]), pf_gap(lik, m("lik")),
                                                       moves[(name, p, "fval")][1], maximum(moves[(name, p, "lik")]))
        end
        context.work.likelihood = saved
    end
    for (a, g) in sort(collect(worst); by = first)
        @printf("  %-5s minus the log posterior within %.1e (relative)\n", a, g)
    end
end

@testset "the decision rules (the MEX files local_state_space_iteration_2 and _3)" begin
    kernels = D.MAT.matread(joinpath(PF_DIR, "kernels.mat"))
    for (name, model, order) in (("nlkf", "nkm", 2), ("nlkf_order3", "nkm", 3), ("sw_sis", "sw", 2))
        k = kernels[name]
        context = pf_context(model, "-")
        observations, varobs = pf_observations(context, options[name])
        init = model == "sw" ? 3 : 1
        θ = points[(name, 1)][invperm(D.matlab_parameter_order(context.work.estimated_parameters))]
        saved = context.work.likelihood
        context.work.likelihood = D.with_fields(saved; lik_init = init == 3 ? 2 : 1)
        sample = D.NonlinearSample(observations, D.NonlinearFilterOptions(order = order, algorithm = :sis, pruning = true, initialization = init))
        D.set_estimated_parameters!(context, θ)
        rf = D.nonlinear_reduced_form(context, sample, D.SSWs(context, sample.data, varobs))
        context.work.likelihood = saved
        @test rf.mf0 == vec(k["mf0"]) && rf.mf1 == vec(k["mf1"])
        S, E, S_ = k["S"], k["E"], k["S_"]
        buffer = D.PolynomialBuffer(rf.transition.n, order)
        # more columns than a block of evaluate!
        n = 2*D.POLYNOMIAL_BLOCK ÷ 5 + 1
        Y = zeros(length(rf.steady_state), 5n)
        D.evaluate!(Y, rf.transition, buffer, repeat(S, 1, n), rf.state_steady_state, repeat(E, 1, n))
        @test pf_gap(Y, repeat(k["Y"], 1, n)) <= PF_TOL
        y = zeros(length(rf.mf1), 5)
        D.evaluate!(y, rf.measurement, buffer, S, rf.state_steady_state, nothing)
        @test pf_gap(y, k["measure"]) <= PF_TOL
        Y_ = zeros(size(k["Yp_"], 1), 5n)
        D.evaluate_pruned!(Y, Y_, rf, buffer, D.PrunedBuffer(rf), repeat(S, 1, n), repeat(S_, 1, n), repeat(E, 1, n))
        @test pf_gap(Y, repeat(k["Yp"], 1, n)) <= PF_TOL && pf_gap(Y_, repeat(k["Yp_"], 1, n)) <= PF_TOL
        # not the same thing
        @test pf_gap(k["Y"], k["Yp"]) > 1e-6
    end
end

@testset "the resampling" begin
    r = D.MAT.matread(joinpath(PF_DIR, "kernels.mat"))["resampling"]
    P, w = permutedims(r["particles"]), vec(r["weights"])
    n = length(w)
    for method in (:kitagawa, :stratified)
        u = D.ReplayedDraws(vec([r["$(method)_draws"];]))
        indx = D.resample_indices!(zeros(Int, n), w, method, u, zeros(n), zeros(n))
        @test P[:, indx] == permutedims(r["$method"]) && u.position == length(u.values)
    end
    u = D.ReplayedDraws(vec(r["smooth_draws"]))
    @test pf_gap(D.smooth_resampling!(copy(P), w, u), permutedims(r["smooth"])) <= PF_TOL && u.position == 4
    # in the filters the results depend on the signs of eigenvectors, decided by rounding (README.md): samples of 200 seeds of MATLAB and of Dynare.jl. The means are within
    # four standard errors, and the largest distance between the distribution functions is below the Kolmogorov-Smirnov bound at 0.1%
    smooth = pf_cases("smooth_cases.txt")
    smooth_options = pf_options(smooth)
    matlab = pf_rows("smooth.csv")
    for (name, c) in smooth
        o = smooth_options[name]
        context = pf_context(c[1], c[2])
        observations, varobs = pf_observations(context, o)
        m = [pf_num(r[3]) for r in matlab if r[1] == name]
        x0 = D.get_initial_value_or_mean(context = context)
        seed = Ref(0)
        f = D.newrat_objective(context, D.NonlinearSample(observations, D.nonlinear_filter_options(o.particle, o.order); filter_rng = () -> D.Random.Xoshiro(seed[])), varobs)
        j = [(seed[] = k; f(x0)[1]) for k in 1:length(m)]
        average(x) = sum(x)/length(x)
        variance(x) = sum(abs2, x .- average(x))/(length(x) - 1)
        t = (average(j) - average(m))/sqrt((variance(j) + variance(m))/length(m))
        @printf("  %-20s mean %.4f (MATLAB %.4f), standard deviation %.3f (%.3f), t = %.2f\n", name, average(j), average(m), sqrt(variance(j)), sqrt(variance(m)), t)
        distance = maximum(abs(count(<=(x), j)/length(j) - count(<=(x), m)/length(m)) for x in vcat(j, m))
        bound = 1.949*sqrt(2/length(m))
        @printf("  %-20s distance of the distribution functions %.3f (bound %.3f)\n", "", distance, bound)
        @test length(m) == 200 && abs(t) < 4
        @test distance < bound
    end
end

#
# The command: commands.txt
#
commands = pf_cases("commands.txt")
command_options = pf_options([(n, [c[1], c[2], c[4]]) for (n, c) in commands]; search = true)
command_draws = D.MAT.matread(joinpath(PF_DIR, "command_draws.mat"))
function pf_by_case(file, first_value)
    d = Dict{String, Vector{Vector{Float64}}}()
    foreach(r -> push!(get!(Vector{Vector{Float64}}, d, String(r[1])), pf_num.(filter(!isempty, r[first_value:end]))), pf_rows(file))
    return d
end
traces = pf_by_case("traces.csv", 3)
pf_table(file) = Dict((String(r[1]), String(r[2])) => pf_num.(filter(!isempty, r[3:end])) for r in pf_rows(file))
searches, command_values = pf_table("searches.csv"), pf_table("command_values.csv")
command_names = Dict((String(r[1]), String(r[2])) => String.(split(r[3], ';')) for r in pf_rows("command_names.txt"))
function pf_command_sample(name, c)
    o = command_options[name]
    context = pf_context(c[1], c[2])
    observations, varobs = pf_observations(context, o)
    d = haskey(command_draws, name) && !isempty(command_draws[name]) ? vec(command_draws[name]) ./ 1e6 : Float64[]
    # MATLAB's filter starts from the same seed in every evaluation
    sample = D.NonlinearSample(observations, D.nonlinear_filter_options(o.particle, o.order; pruning = o.pruning); filter_rng = () -> D.ReplayedDraws(d))
    return context, sample, varobs, o
end

@testset "the mode searches: MATLAB's evaluations" begin
    for (name, c) in commands
        startswith(name, "search") || continue
        context, sample, varobs, o = pf_command_sample(name, c)
        ep = context.work.estimated_parameters
        perm = D.matlab_parameter_order(ep)
        iperm = invperm(perm)
        s = q -> searches[(name, q)]
        evaluations = traces[name]
        # Dynare.jl's objective at every point of MATLAB's search
        own = D.newrat_objective(context, sample, varobs)
        gap = 0.0
        for e in evaluations
            fval, info1, info4, _ = own(e[4:end][iperm])
            @test info1 == e[1]
            g = max(pf_gap(fval, e[3]), pf_gap(info4, e[2]))
            gap = max(gap, g)
            @test g <= PF_TOL
        end
        # Dynare.jl's optimizer with MATLAB's values asks for MATLAB's points
        requested = Vector{Float64}[]
        function replay(x)
            push!(requested, copy(x))
            length(requested) <= length(evaluations) || error("more evaluations than MATLAB's $(length(evaluations))")
            e = evaluations[length(requested)]
            return e[3], Int(e[1]), e[2], Float64[]
        end
        _, optimizer = D.estimation_optimizer_options(o.mode_compute, o, length(perm))
        @test o.mode_compute == s("algorithm")[1]
        r = o.mode_compute == 5 ? D.newrat(replay, s("x0"), hcat(D.mode_search_bounds(context)...)[perm, :], optimizer) :
            o.mode_compute == 8 ? D.simplex_optimization_routine(D.simplex_objective(replay), s("x0"), optimizer) :
            D.csminwel1(replay, s("x0"), optimizer)
        @test length(requested) == length(evaluations)
        points_gap = maximum(pf_gap(requested[i], evaluations[i][4:end]) for i in eachindex(requested))
        @test points_gap <= PF_TOL && pf_gap(r.x, s("x")) <= PF_TOL && pf_gap(r.fval, s("fval")[1]) <= PF_TOL
        @test [r.iterations, r.fcount, r isa D.NewratResult ? r.exitflag : r.retcode] == s("counts")
        @printf("  %-16s %3d evaluations: objective within %.1e, points within %.1e\n", name, length(evaluations), gap, points_gap)
        name == "search_simplex" || continue
        # the Hessian and the Laplace approximation at MATLAB's mode: second differences of the likelihood, by the measured noise
        x = command_values[(name, "mode")][iperm]
        f = D.bounded_minus_log_posterior(context, sample, varobs, D.mode_search_steady_state_start(context))
        H = D.dynare_hessian(f, x)[perm, perm]
        @test measured_noise_check("$name, Hessian", vec(H), command_values[(name, "hessian")], moves[(name, 1, "hessian")]).ok
        L = D.laplace_approximation(D.dynare_inverse_hessian(H), f(x))
        @test measured_noise_check("$name, Laplace approximation", L, command_values[(name, "laplace")][1], moves[(name, 1, "laplace")][1]).ok
        @test pf_gap(-f(x), command_values[(name, "log_density")][1]) <= PF_TOL
    end
end

@testset "the MCMC: replay of MATLAB's random numbers" begin
    normals, iterations = pf_by_case("normals.csv", 3), pf_by_case("iterations.csv", 3)
    chains = pf_by_case("chains.csv", 3)
    for (name, c) in commands
        startswith(name, "mcmc") || continue
        context, sample, varobs, o = pf_command_sample(name, c)
        ep = context.work.estimated_parameters
        perm = D.matlab_parameter_order(ep)
        iperm = invperm(perm)
        npar = length(perm)
        m = q -> command_values[(name, q)]
        @test D.estimated_matlab_names(ep)[perm] == command_names[(name, "parameters")]
        mode, invhess = if o.mh_posterior_mode_estimation
            D.slice_start(context)
        else
            m("mode")[iperm], D.mcmc_jumping_covariance(zeros(0, 0), ep, o.mcmc_jumping_covariance)
        end
        @test pf_gap(vec(invhess[perm, perm]), m("invhess")) <= PF_TOL
        mh = D.MHOptions(replic = o.mcmc_replic, nblck = o.mcmc_chains, jscale = o.mcmc_jscale, init_scale_factor = o.mcmc_init_scale, drop = o.mcmc_drop,
                         conf_sig = o.mcmc_conf_sig)
        @test [mh.nblck, mh.jscale, mh.init_scale_factor, mh.drop] == [m("nblck")[1], m("mh_jscale")[1], m("mh_init_scale_factor")[1], m("mh_drop")[1]]
        rng = D.MHReplayRandom(reduce(hcat, normals[name]), filter(!isnan, [r[2] for r in iterations[name]]))
        D.posterior_sampler!(context, sample, varobs, mode, invhess; options = mh, rng = rng, display = false, statistics = !o.mh_posterior_mode_estimation)
        @test rng.inormal == size(rng.normals, 2) && rng.iuniform == length(rng.uniforms)
        e = context.results.model_results[1].estimation
        k = e.mh_chains
        @test size(k.draws) == (mh.replic, npar, mh.nblck)
        @test pf_gap(vec(k.initial[:, perm]), m("initial_parameters")) <= PF_TOL && pf_gap(k.initial_logpost, m("initial_logpost")) <= PF_TOL
        j = reduce(vcat, [hcat(1:mh.replic, k.draws[:, perm, b], k.logpost[:, b]) for b in 1:mh.nblck])
        gap = pf_gap(j, permutedims(reduce(hcat, chains[name])))
        @test gap <= PF_TOL
        @test pf_gap(k.accepted ./ mh.replic, m("acceptance_ratio")) <= PF_TOL
        if o.mh_posterior_mode_estimation
            D.store_mcmc_mode!(context, mh; display = false)
            @test pf_gap(e.posterior_mode[perm], m("posterior_mode")) <= PF_TOL && pf_gap(e.posterior_mode_std[perm], m("posterior_std_at_mode")) <= PF_TOL
        else
            @test pf_gap(e.mh_statistics.mean[perm], m("posterior_mean")) <= PF_TOL
        end
        @printf("  %-10s %d x %d draws, accepted %s: draws and log posteriors within %.1e\n", name, mh.nblck, mh.replic, k.accepted, gap)
    end
end

@testset "the commands, with Dynare.jl's random numbers" begin
    run(name, options; data = PF_DATA["nkm"]) = pf_run(name, "nkm", "-", "estimation($options, $data, plot_priors=0, nograph);")
    # no search: the initial values are the mode, without a Hessian (as MATLAB, no_search in matlab_behaviour.txt)
    c = run("own_no_search", "order=2, filter_algorithm=nlkf, mode_compute=0, mh_replic=0, cova_compute=0")
    e = c.results.model_results[1].estimation
    x0 = D.get_initial_value_or_mean(context = c)
    @test e.posterior_mode == x0 && all(isnan, e.posterior_mode_std) && isempty(e.posterior_mode_covariance) && !haskey(e.marginal_density, "LaplaceApproximation")
    @test e.smoother === nothing
    # a search with the default filter, its Hessian aside, then an MCMC: the results, and the same ones a second time (the filter's seed)
    text = "order=2, number_of_particles=100, mode_compute=8, optim=('MaxIter',5), cova_compute=0, mcmc_jumping_covariance=prior_variance, mh_replic=20, mh_nblocks=2, mh_jscale=0.05, nodiagnostic"
    c = run("own_mcmc", text)
    e = c.results.model_results[1].estimation
    @test size(e.mh_chains.draws) == (20, 5, 2) && e.mh_statistics !== nothing && e.smoother === nothing
    observations, varobs = pf_observations(c, options["sis"])
    sample = D.NonlinearSample(observations, D.NonlinearFilterOptions(number_of_particles = 100))
    f = D.newrat_objective(c, sample, varobs)
    @test f(e.posterior_mode)[1] == only(D.estimation_optimization_info(c)).fval
    # the global generator is not moved by the filter
    D.Random.seed!(1)
    a = rand()
    D.Random.seed!(1)
    f(e.posterior_mode)
    @test rand() == a
    problem = D.DSGELogPosteriorDensity(c, sample, varobs)
    @test problem(e.posterior_mode) == -f(e.posterior_mode)[1]
    # parallel finite differences: the serial numbers
    start = D.mode_search_steady_state_start(c)
    minus = D.bounded_minus_log_posterior(c, sample, varobs, start)
    workers = D.FDWorkers([minus, D.bounded_minus_log_posterior(deepcopy(c), sample, varobs, start)])
    @test D.dynare_hessian(minus, e.posterior_mode; workers = workers) == D.dynare_hessian(minus, e.posterior_mode)
    # the simulation of nonlinear_filter_initialization = 2 moves the global generator: the likelihood changes from one evaluation to the next
    f2 = D.newrat_objective(c, D.NonlinearSample(observations, D.NonlinearFilterOptions(algorithm = :nlkf, initialization = 2)), varobs)
    @test f2(x0)[1] != f2(x0)[1]
    # a mode file: the Hessian of the search, mode_check, and the MCMC from there
    c = run("own_search", "order=2, filter_algorithm=nlkf, mode_compute=8, optim=('MaxIter',300), mh_replic=0")
    e = c.results.model_results[1].estimation
    @test all(>(0), e.posterior_mode_std) && isfinite(e.marginal_density["LaplaceApproximation"])
    @test c.work.likelihood.lik_init == 1
    c = run("own_file", "order=2, filter_algorithm=nlkf, mode_compute=0, mode_file=own_search, mode_check, mode_check_number_of_points=3, mh_replic=20, mh_nblocks=1, nodiagnostic")
    e2 = c.results.model_results[1].estimation
    @test e2.posterior_mode == e.posterior_mode && size(e2.mh_chains.draws) == (20, 5, 1) && e2.mode_check !== nothing
    # recursive estimation: a sample for each number of observations
    c = run("own_recursive", "order=2, filter_algorithm=nlkf, mode_compute=0, mh_replic=0, cova_compute=0"; data = "datafile='nkm_data.csv', nobs=[30,31]")
    @test D.recursive_estimation_results(c).samples == [30, 31]
    # the diffuse criterion of the unit roots doesn't stay after the command
    c = run("own_init3", "order=2, filter_algorithm=nlkf, nonlinear_filter_initialization=3, mode_compute=0, mh_replic=0, cova_compute=0")
    @test c.work.likelihood.lik_init == 1
end

@testset "what MATLAB refuses" begin
    behaviour = Dict{String, String}()
    current = ""
    for l in eachline(joinpath(PF_DIR, "matlab_behaviour.txt"))
        startswith(l, "#") && continue
        startswith(l, "  ") ? (behaviour[current] *= l * "\n") : (current = String(l); behaviour[current] = "")
    end
    list = Dict(pf_cases("behaviour_cases.txt"))
    data = merge(PF_DATA, Dict("nkm_missing" => "datafile='nkm_missing.csv'", "small" => "datafile='small_data.csv'"))
    run(name) = (c = list[name]; pf_run("b_" * name, replace(c[1], "_missing" => ""), c[2], "estimation($(c[3]), $(data[c[1]]), plot_priors=0, nograph);"))
    # the words of MATLAB's message, or of Dynare.jl's where MATLAB's says nothing to the user
    messages = [
        "missing_errors" => "particle filtering requires measurement error on the observables",
        "two_errors" => "particle filtering requires as many measurement errors as observed variables",
        "prefilter" => "The option \"prefilter\" is inconsistent with the non-zero mean measurement equations in the model.",
        "loglinear" => "It is not possible to use a non linear filter with the option loglinear!",
        "missing_data" => "particle filtering does not support missing observations",
        "nlkf_pruning" => "nonlinear_kalman_filter: pruning is not yet implemented.",
        "gf_pruning" => "gaussian_filter: pruning is not yet implemented.",
        "gmf_pruning" => "gaussian_mixture_filter: pruning is not yet implemented.",
        "cpf_pruning" => "conditional_particle_filter: pruning is not yet implemented.",
        "apf_smooth" => "auxiliary_particle_filter: resampling_method=smooth is not supported.",
        "gmf_smooth" => "Particle = 0 is incompatible with the resampling_method=smooth method!",
        "pruning_number" => "the pruning options takes only true or false",
        "negative_alpha" => "the unscented_alpha option takes a positive argument",
        "initialization4" => "Unknown initialization option!",
        "smoother" => "Particle Smoothers are not yet implemented.",
        "smoother_mcmc" => "Particle Smoothers are not yet implemented.",
        "mcmc_hessian" => "MCMC cannot start",
        "unit_root" => "Your model has at least one unit root and you are using a nonlinear filter. Please set nonlinear_filter_initialization=3.",
        "explosive_simulation" => "Particle Filter: Initial covariance of the states based on simulation resulted in NaN/Inf."]
    own_messages = [
        "linear_model" => "the model is linear", "order4" => "the nonlinear filters work at order 2 and 3", "order4_pruning" => "the nonlinear filters work at order 2 and 3",
        "apf_pruning_order3" => "pruning is not supported at order 3", "method_residual" => "resampling_method = residual: Unknown sampling method!",
        "cpf_nodes" => "number_of_particles must be a multiple of 10", "no_covariance" => "cova_compute = 0 is needed",
        "no_shock" => "the covariance matrix of the shocks", "negative_correlation" => "Likelihood is a complex number"]
    for (name, message) in messages
        @test occursin("  error:", behaviour[name]) && occursin(message, behaviour[name])
        @test occursin(message, pf_error(() -> run(name)))
    end
    for (name, message) in own_messages
        @test occursin("  error:", behaviour[name])
        @test occursin(message, pf_error(() -> run(name)))
    end
    # the option pruning of the command: only the conditional particle filter reads it; the pinned preprocessor doesn't know it
    @test occursin("with pruning, the components of the augmented pruned state space", behaviour["cpf_simulation_pruning"])
    message = pf_error(() -> run("cpf_simulation_pruning"))
    PP_72 || (message = pp_last_error_message())
    PP_72 ? (@test occursin("filter_algorithm = cpf is not available with the option pruning", message)) : (@test occursin("syntax error, unexpected PRUNING", message))
    # these run
    for (name, warning) in (("unknown_filter_option", :warn => r"Unknown option \(no_such_option\)"), ("smoother_search", :info => r"no smoother and no forecast"),
                            ("kalman_options", :info => r"lik_init, kalman_algo: no effect with order > 1"), ("order1", :info => r"filter_algorithm, number_of_particles: no effect with order = 1"),
                            ("unit_root_init3", :warn => r"with one observed variable"))
        @test occursin("  runs", behaviour[name])
        logs, context = Test.collect_test_logs(() -> run(name); min_level = D.Logging.Info)
        @test any(l -> string(l.level) == titlecase(string(warning.first)) && occursin(warning.second, string(l.message)), logs)
        name == "order1" || @test context.results.model_results[1].estimation.smoother === nothing
    end
    # options that Dynare.jl refuses
    refused(options) = pf_error(() -> pf_run("b_refused", "nkm", "-", "estimation($options, $(PF_DATA["nkm"]), plot_priors=0, nograph);"))
    # an option that MATLAB checks and never reads (../online_filter)
    list(value) = Dict{String, Any}("particle.particle_filter_options" => "''liu_west_delta'',$value")
    @test_logs (:warn, r"liu_west_delta has no effect") D.nonlinear_filter_options(list(0.9), 2)
    @test_throws "the liu_west_delta option takes a positive argument" D.nonlinear_filter_options(list(-1), 2)
    for (option, message) in (("bayesian_irf", "bayesian_irf with order > 1 is not supported yet"), ("moments_varendo", "moments_varendo with order > 1 is not supported yet"))
        @test occursin(message, refused("order=2, mode_compute=0, mh_replic=10, cova_compute=0, mcmc_jumping_covariance=prior_variance, $option"))
    end
    for (algorithm, w) in ((:sis, r"doesn't move the particles"), (:apf, r"times the number of observations"))
        @test_logs (:warn, w) D.check_nonlinear_filter_options(D.NonlinearFilterOptions(algorithm = algorithm, resampling = :generic))
    end
    @test_logs (:warn, r"cumulated products") D.check_nonlinear_filter_options(D.NonlinearFilterOptions(resampling_method = :stratified))
end
end
finally
    cd(PF_HERE)
end
