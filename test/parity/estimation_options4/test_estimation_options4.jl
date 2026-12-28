# Parity test of options of the estimation command against MATLAB Dynare 7.2: the numerical gradients of csminwel, additional_optimizer_steps,
# silent_optimizer, cova_compute, huge_number, dirname, selected_variables_only, consider_only_observed, recursive estimation and rolling windows,
# mh_initialize_from_previous_mcmc, load_results_after_load_mh, mh_posterior_mode_estimation. Fixtures, method and tolerances: README.md here.
using Dynare
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf
using Test

const EO_DIR = @__DIR__
const EO_TOL = 1e-9          # |Julia - MATLAB| <= EO_TOL * max(1, |MATLAB|)

eo_num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)
eo_rows(file) = [split(l, ',') for l in eachline(joinpath(EO_DIR, file)) if !startswith(l, "#")]
eo_gap(j::Real, m::Real) = (isnan(j) && isnan(m)) || j == m ? 0.0 : isfinite(j) && isfinite(m) ? abs(j - m) / max(1.0, abs(m)) : Inf
eo_gap(j::AbstractArray, m::AbstractArray) = size(j) == size(m) ? maximum(eo_gap.(j, m); init = 0.0) : Inf

# the lines of a cases file: name => the other columns
function eo_cases(file)
    lines = [strip.(split(l, '|')) for l in eachline(joinpath(EO_DIR, file)) if !startswith(l, "#") && !isempty(strip(l))]
    return [String(c[1]) => String.(c[2:end]) for c in lines]
end

function eo_folder()
    tmp = mktempdir()
    P = joinpath(EO_DIR, "..")
    for f in (joinpath(EO_DIR, "sw_few.inc"), joinpath(EO_DIR, "nkm_few.inc"), joinpath(EO_DIR, "sw_few_mode.mat"),
              joinpath(EO_DIR, "sw_sample.m"),
              joinpath(P, "sw2007", "sw2007_common.inc"), joinpath(P, "sw2007", "usmodel_data.csv"),
              joinpath(P, "occbin_nkm", "NKM_common.inc"), joinpath(P, "occbin_nkm", "nkm_data.csv"))
        cp(f, joinpath(tmp, basename(f)))
    end
    return tmp
end
# runs `name`.mod: the model and the commands
function eo_run(tmp, name, model, commands; macro_variable = "-")
    write(joinpath(tmp, "$name.mod"), (macro_variable == "-" ? "" : "@#define $macro_variable = 1\n") * "@#include \"$model.inc\"\n$commands\n")
    return cd(() -> dynare("$name.mod", "stoponerror"), tmp)
end
eo_error(f) = try
    f()
    ""
catch e
    sprint(showerror, e)
end
# the context's options of the estimation command (the last one), as the command reads them
function eo_options(tmp, name)
    j = Dynare.read_preprocessor_json(joinpath(tmp, name, "model", "json", "modfile.json"))
    o = last([s["options"] for s in j["statements"] if s["statementName"] == "estimation"])
    several = Dict{String, Any}(k => (k in ("nobs", "first_obs") && v isa AbstractVector ? minimum(v) : v) for (k, v) in o)
    return Dynare.EstimationOptions(; NamedTuple(Symbol(k) => v for (k, v) in Dynare.translate_estimation_options(several))...)
end
function eo_observations(context, tmp, options)
    varobs = context.work.observed_variables
    obs = cd(() -> Dynare.get_transposed_data!(context, options.datafile, Dynare.EstimationOptions().data, varobs, options.first_obs, options.last_obs,
                                               options.nobs), tmp)
    return Dynare.endogenous_prior_sample(context, options, obs), varobs
end

# the objective of ../newrat/toy_objective.m (same operations in the same order)
function eo_toy(x)
    lik = zeros(20)
    total = 0.0
    for t in 1:20
        y = mod(t, 7) / 8 - 0.375
        c = mod(t, 5) / 4
        d = y - (x[1] + x[2] * x[2] * c + x[3] * x[1] * t / 16)
        lik[t] = 0.5 * (d * d)
        total = total + lik[t]
    end
    lnprior = -0.5 * (x[1] * x[1] + x[2] * x[2] + x[3] * x[3]) / 100
    return total - lnprior, 0, 0.0, vcat(-lnprior, lik)
end

# an objective that answers with MATLAB's recorded evaluations (info1, info4, value, x) and keeps the points asked for
function eo_replay(evaluations, dliks = nothing)
    requested = Vector{Float64}[]
    function f(x)
        push!(requested, copy(x))
        k = length(requested)
        k <= length(evaluations) || error("more evaluations than MATLAB's $(length(evaluations))")
        e = evaluations[k]
        return e[3], Int(e[1]), e[2], dliks === nothing ? Float64[] : dliks[k]
    end
    return f, requested
end

const EO_CASES = eo_cases("cases.txt")
const EO_RUNS = Dict{String, Any}()     # case => (context, folder): each .mod file runs once
const EO_TMP = eo_folder()
function eo_context(name)
    get!(EO_RUNS, name) do
        c = Dict(EO_CASES)[name]
        eo_run(EO_TMP, name, c[1], c[3])
    end
end

@testset "estimation options (MATLAB Dynare 7.2)" begin
D = Dynare

@testset "the numerical gradients of csminwel" begin
    rows = eo_rows("gradients.csv")
    fx = Dict((parse(Int, r[1]), String(r[2])) => eo_num.(r[3:end]) for r in rows)
    traces = eo_rows("toy_traces.csv")
    x0 = [1.0, 0.5, 1.0]
    for method in (2, 3, 5, 13, 15)
        for (h, label) in ((1e-6, "1e-06"), (0.3, "0.3")), (p, x) in enumerate((x0, zeros(3)))
            g, badg = D.numgrad(method, eo_toy, eo_toy(x)[1], x, 1e8, h)
            @test eo_gap(vcat(g, badg), fx[(method, "gradient_$(p)_$label")]) <= EO_TOL
            # in parallel: the same numbers
            @test D.numgrad(method, eo_toy, eo_toy(x)[1], x, 1e8, h; workers = D.FDWorkers([eo_toy, eo_toy])) == (g, badg)
        end
        evaluations = [eo_num.(r[3:end]) for r in traces if parse(Int, r[1]) == method]
        f, requested = eo_replay(evaluations)
        r = D.csminwel1(f, x0, D.csminwel_options_from_optim("''NumgradAlgorithm'',$method,''MaxIter'',8", 3))
        @test length(requested) == length(evaluations)
        @test maximum(eo_gap(requested[k], evaluations[k][4:end]) for k in eachindex(requested)) <= EO_TOL
        @test eo_gap(r.x, fx[(method, "x")]) <= EO_TOL && eo_gap(r.g, fx[(method, "g")]) <= EO_TOL && eo_gap(vec(r.H), fx[(method, "H")]) <= EO_TOL
        @test eo_gap([r.fval, r.iterations, r.fcount, r.retcode], fx[(method, "counts")]) <= EO_TOL
    end
    # the formulas are different (a step of 0.3), and numgrad3_ sets to zero a derivative that numgrad3 doesn't
    @test allunique([fx[(m, "gradient_1_0.3")] for m in (2, 3, 5)])
    @test fx[(13, "gradient_2_0.3")] != fx[(3, "gradient_2_0.3")]
    @test_throws ErrorException D.csminwel_options_from_optim("''NumgradAlgorithm'',4", 3)
end

searches = Dict{Tuple{String, Int}, Dict{String, Vector{Float64}}}()
for r in eo_rows("searches.csv")
    get!(Dict{String, Vector{Float64}}, searches, (String(r[1]), parse(Int, r[2])))[String(r[3])] = eo_num.(r[4:end])
end
eo_by_search(file) = (d = Dict{Tuple{String, Int}, Vector{Vector{Float64}}}();
                      for r in eo_rows(file); push!(get!(Vector{Vector{Float64}}, d, (String(r[1]), parse(Int, r[2]))), eo_num.(r[4:end])); end; d)
traces, dliks = eo_by_search("traces.csv"), eo_by_search("dliks.csv")
values = Dict{Tuple{String, Int, String}, Matrix{Float64}}()
for r in eo_rows("values.csv")
    values[(String(r[1]), parse(Int, r[2]), String(r[3]))] = reshape(eo_num.(r[6:end]), parse(Int, r[4]), parse(Int, r[5]))
end
fields = Dict((String(r[1]), parse(Int, r[2]), String(r[3])) => (r[4:end] == [""] ? String[] : String.(r[4:end])) for r in eo_rows("fields.csv"))

@testset "the mode searches: replay of MATLAB's evaluations" begin
    for (name, c) in EO_CASES
        'S' in uppercase(c[2]) || continue
        context = eo_context(name)
        options = eo_options(EO_TMP, name)
        ep = context.work.estimated_parameters
        perm = D.matlab_parameter_order(ep)
        iperm = invperm(perm)
        npar = length(perm)
        n = maximum(k for (case, k) in keys(searches) if case == name)
        recursive = startswith(name, "sw_recursive")
        # the optimizers of the command
        algorithms = [Int(searches[(name, k)]["algorithm"][1]) for k in 1:n]
        expected = vcat(options.mode_compute, options.additional_optimizer_steps)
        @test algorithms == (recursive ? fill(expected[1], n) : expected)
        observations, varobs = eo_observations(context, EO_TMP, options)
        bounds = hcat(D.mode_search_bounds(context)...)[perm, :]
        worst = objective_gap = 0.0
        for k in 1:n
            s, evaluations = searches[(name, k)], traces[(name, k)]
            f, requested = eo_replay(evaluations, get(dliks, (name, k), nothing))
            _, o = D.estimation_optimizer_options(algorithms[k], options, npar)
            r = if algorithms[k] == 5
                D.newrat(f, s["x0"], bounds, o)
            elseif algorithms[k] == 8
                D.simplex_optimization_routine(D.simplex_objective(f), s["x0"], o)
            elseif algorithms[k] == 2
                lb, ub = D.annealing_bounds(bounds, npar, options.huge_number)
                D.simulated_annealing(f, s["x0"], lb, ub, o; rng = D.MatlabTwister(0), names = string.(1:npar))
            else
                D.csminwel1(f, s["x0"], o)
            end
            # MATLAB evaluates the objective once more after newrat's last iteration, for the outer product of the gradients that it returns
            @test length(requested) == length(evaluations)
            gap = maximum(eo_gap(requested[i], evaluations[i][4:end]) for i in 1:min(length(requested), length(evaluations)))
            @test gap <= EO_TOL
            @test eo_gap(r.x, s["x"]) <= EO_TOL && eo_gap(r.fval, s["fval"][1]) <= EO_TOL
            iterations = algorithms[k] == 2 ? r.fcount : r.iterations
            @test [iterations, r.fcount, r isa D.NewratResult ? r.exitflag : r.retcode] == s["counts"]
            worst = max(worst, gap)
            # each search starts where the one before stopped; those of a recursive estimation from the end of the first
            k > 1 && @test s["x0"] == searches[(name, recursive ? 1 : k - 1)]["x"]
            # Dynare.jl's objective at MATLAB's points
            recursive && k > 1 && continue
            own = D.newrat_objective(context, observations, varobs)
            objective_gap = max(objective_gap, eo_gap(own(s["x0"][iperm])[1], evaluations[1][3]), eo_gap(own(s["x"][iperm])[1], s["fval"][1]))
        end
        @test objective_gap <= EO_TOL
        @printf("  %-20s %s: points within %.1e, objective within %.1e\n", name, join(algorithms, ", "), worst, objective_gap)
        # the command's own searches: the same sequence, each from the end of the one before (reported: they part from MATLAB's by the rounding of
        # the finite differences)
        recursive && continue
        info = D.estimation_optimization_info(context)
        @test [i.algorithm for i in info] == algorithms
        e = context.results.model_results[1].estimation
        @test e.posterior_mode == info[end].mode
        @printf("  %-20s the command: minus log posterior %s (MATLAB %s)\n", "", join([@sprintf("%.6f", i.fval) for i in info], ", "),
                join([@sprintf("%.6f", searches[(name, k)]["fval"][1]) for k in 1:n], ", "))
        # the Hessian after the last search, or none
        if options.cova_compute
            @test size(e.posterior_mode_covariance) == (npar, npar) && haskey(e.marginal_density, "LaplaceApproximation")
            @test size(values[(name, 0, "optimization.Variance")]) == (npar, npar)
        else
            @test all(isnan, e.posterior_mode_std) && isempty(e.posterior_mode_covariance) && !haskey(e.marginal_density, "LaplaceApproximation")
            @test isempty(values[(name, 0, "optimization.Variance")]) && !haskey(fields, (name, 0, "MarginalDensity"))
            @test all(isnan, [v[1] for (q, v) in values if q[1] == name && startswith(q[3], "posterior_std_at_mode")])
        end
    end
end

# MATLAB's fields of oo_ for the case `name` (sample `n`) against the smoother's results of Dynare.jl `e` (EstimationResults)
function eo_check_smoother(name, n, e, context)
    s = e.smoother
    gap = 0.0
    compare(path, j) = (g = eo_gap(j, values[(name, n, path)]); gap = max(gap, g); @test g <= EO_TOL)
    names(path) = get(fields, (name, n, path), String[])
    order = String.(D.get_endogenous(context.symboltable))
    # the variables: MATLAB's fields, in declaration order here
    @test s.endogenous_names == filter(in(names("SmoothedVariables")), order)
    @test issetequal(names("SmoothedVariables"), s.endogenous_names) && issetequal(names("UpdatedVariables"), s.endogenous_names)
    for (k, v) in enumerate(s.endogenous_names)
        compare("SmoothedVariables.$v", s.smoothed_variables[:, k:k])
        compare("UpdatedVariables.$v", s.updated_variables[:, k:k])
        compare("Smoother.Init_State.$v", s.initial_state[k:k, :])
        haskey(values, (name, n, "FilteredVariables.$v")) && compare("FilteredVariables.$v", s.filtered_variables[:, k:k])
    end
    if !isempty(s.filter_step_ahead) && !isempty(s.endogenous_names)
        a = s.filtered_variables_k_step_ahead
        @test size(values[(name, n, "FilteredVariablesKStepAhead")]) == (size(a, 1), size(a, 2) * size(a, 3))
        compare("FilteredVariablesKStepAhead", reshape(a, size(a, 1), :))
        @test names("FilteredVariables") != [] && issetequal(names("FilteredVariables"), s.endogenous_names)
    end
    for (k, v) in enumerate(s.exogenous_names)
        compare("SmoothedShocks.$v", s.smoothed_shocks[:, k:k])
    end
    return gap
end

# the mode, its standard deviations, its covariance and the Laplace approximation
function eo_check_mode(name, n, e, ep, context)
    gap = 0.0
    compare(path, j) = (g = eo_gap(j, values[(name, n, path)]); gap = max(gap, g); @test g <= EO_TOL)
    perm = D.matlab_parameter_order(ep)
    for k in eachindex(perm)
        group, p = D.matlab_results_field(ep, k)
        compare("posterior_mode.$group.$p", fill(e.posterior_mode[k], 1, 1))
        compare("posterior_std_at_mode.$group.$p", fill(e.posterior_mode_std[k], 1, 1))
    end
    compare("optimization.mode", reshape(e.posterior_mode[perm], :, 1))
    V = values[(name, n, "optimization.Variance")]
    isempty(V) ? (@test isempty(e.posterior_mode_covariance)) : compare("optimization.Variance", e.posterior_mode_covariance[perm, perm])
    if haskey(values, (name, n, "MarginalDensity.LaplaceApproximation"))
        compare("MarginalDensity.LaplaceApproximation", fill(e.marginal_density["LaplaceApproximation"], 1, 1))
    else
        @test !haskey(e.marginal_density, "LaplaceApproximation")
    end
    return gap
end

function eo_check_forecast(name, n, f)
    gap = 0.0
    @test issetequal(fields[(name, n, "forecast.Mean")], f.variables)
    for what in (:Mean, :HPDinf, :HPDsup), v in f.variables
        g = eo_gap(getfield(f, what)[v], vec(values[(name, n, "forecast.$what.$v")]))
        gap = max(gap, g)
        @test g <= EO_TOL
    end
    return gap
end

@testset "the results at given parameters: cova_compute, selected_variables_only, consider_only_observed" begin
    for name in ("sw_file_nohess", "sw_file_hess", "sw_observed", "sw_observed_forecast", "sw_select_forecast", "nkm_select", "sw_mfile")
        context = eo_context(name)
        e = context.results.model_results[1].estimation
        mode = name == "nkm_select" ? 0.0 : eo_check_mode(name, 0, e, context.work.estimated_parameters, context)
        # sw_observed_forecast: the forecasts only (the smoother's results are in the others)
        smoother = name == "sw_observed_forecast" ? 0.0 : eo_check_smoother(name, 0, e, context)
        forecast = haskey(fields, (name, 0, "forecast.Mean")) ? eo_check_forecast(name, 0, D.forecast_results(context)) : 0.0
        @printf("  %-20s %2d variables; mode within %.1e, smoother %.1e, forecasts %.1e\n", name, length(e.smoother.endogenous_names), mode, smoother, forecast)
        name == "sw_file_nohess" || continue
        # the arrays of the filter: MATLAB restricts the variances k steps ahead and the decomposition, not the variance of the filter
        info = e.smoother_info
        for (path, a) in (("Smoother.Variance", info.variance), ("FilteredVariablesKStepAheadVariances", info.k_step_ahead_variances),
                          ("FilteredVariablesShockDecomposition", info.filter_decomposition))
            @test vec(values[(name, 0, path * ".size")]) == collect(size(a))
            @test eo_gap(vec(selectdim(a, ndims(a), size(a, ndims(a)))), vec(values[(name, 0, path * ".last")])) <= EO_TOL
        end
    end
    # without a list, and without an option that asks for one, no variable is kept
    @test isempty(eo_context("sw_file_hess").results.model_results[1].estimation.smoother.endogenous_names)
    @test eo_context("sw_observed").results.model_results[1].estimation.smoother.endogenous_names |> length == 7
end

@testset "recursive estimation and rolling windows" begin
    for name in ("sw_recursive", "sw_rolling", "nkm_recursive")
        context = eo_context(name)
        r = D.recursive_estimation_results(context)
        @test r.samples == vec(values[(name, 0, "recursive_samples")])
        gap = 0.0
        for n in r.samples
            q = r.oo_recursive[n]
            name == "nkm_recursive" || (gap = max(gap, eo_check_mode(name, n, q.results.estimation, q.estimated_parameters, context)))
            gap = max(gap, eo_check_smoother(name, n, q.results.estimation, context))
            haskey(fields, (name, n, "forecast.Mean")) && (gap = max(gap, eo_check_forecast(name, n, q.forecast)))
            # each sample has its folder, as MATLAB's
            @test q.sample == n
        end
        if haskey(fields, (name, 0, "RecursiveForecast"))
            @test issetequal(fields[(name, 0, "RecursiveForecast.Mean")], r.forecast.variables)
            for what in (:Mean, :HPDinf, :HPDsup), v in r.forecast.variables
                g = eo_gap(getfield(r.forecast, what)[v], values[(name, 0, "RecursiveForecast.$what.$v")])
                gap = max(gap, g)
                @test g <= EO_TOL
            end
            @test isempty(r.forecast.HPDTotalinf) && isempty(r.figures)      # nograph
        else
            @test r.forecast === nothing
        end
        @printf("  %-20s samples %s: within %.1e\n", name, join(r.samples, ", "), gap)
    end
    # with mode searches, those after the first start from the mode of the first sample, as MATLAB's (checked on its searches above)
    r = D.recursive_estimation_results(eo_context("sw_recursive_search"))
    @test r.samples == [60, 61, 62] && all(n -> length(r.oo_recursive[n].optimization_info) == 1, r.samples)
    @test size(r.forecast.Mean["robs"]) == (3, 2)
    # the figures (without nograph), and an MCMC: the forecasts of the parameter draws
    c = Dict(EO_CASES)["sw_recursive"]
    commands = replace(c[3], ", nograph" => "", "mh_replic=0" => "mh_replic=100, mh_nblocks=1, sub_draws=40, nodiagnostic, dirname=windows", "[60,64,70]" => "[64,60]")
    context = eo_run(EO_TMP, "sw_recursive_mcmc", c[1], commands)
    r = D.recursive_estimation_results(context)
    @test r.samples == [60, 64]
    @test all(isdir(joinpath(EO_TMP, "windows_$n", "metropolis")) for n in r.samples) && !isdir(joinpath(EO_TMP, "sw_recursive_mcmc", "metropolis"))
    p = r.oo_recursive[64].results.estimation.posterior_smoother
    k = findfirst(==("pinf"), p.endogenous_names)
    @test r.forecast.Mean["pinf"][2, :] == p.mean_forecast.mean[:, k] && r.forecast.HPDTotalsup["pinf"][2, :] == p.point_forecast.hpd_sup[:, k]
    @test length(r.figures) == 1 && length(r.figures[1].panels) == 3 && all(f -> isfile(joinpath(EO_TMP, f)), r.figures[1].files) && !isempty(r.figures[1].files)
    # robs is observed: the data from the third period before the end of the first sample, then two forecasts with four bands each
    @test length(r.figures[1].panels[1].series) == 11 && length(r.figures[1].panels[2].series) == 10
    @test r.figures[1].panels[1].series[1].x[1] == 58
end

mc_rows(file) = (d = Dict{String, Vector{Vector{Float64}}}(); for r in eo_rows(file); push!(get!(Vector{Vector{Float64}}, d, String(r[1])), eo_num.(r[3:end])); end; d)
mc_normals, mc_iterations, mc_chains = mc_rows("normals.csv"), mc_rows("iterations.csv"), mc_rows("chains.csv")
mc = Dict{Tuple{String, String}, Vector{Float64}}()
mc_text = Dict{Tuple{String, String}, Vector{String}}()
for r in eo_rows("mcmc_values.csv")
    r[2] in ("names", "fields") ? (mc_text[(String(r[1]), String(r[2]))] = String.(split(r[3], ';'))) : (mc[(String(r[1]), String(r[2]))] = eo_num.(r[3:end]))
end
MC_CASES = Dict(eo_cases("mcmc_cases.txt"))
# MATLAB's files of the previous runs
for name in ("prev_sw", "prev_nkm")
    cp(joinpath(EO_DIR, "mcmc_$name"), joinpath(EO_TMP, name))
end
mc_options(case) = D.MHOptions(replic = Int(mc[(case, "mhdraws")][end]), nblck = Int(mc[(case, "nblck")][1]), jscale = mc[(case, "mh_jscale")][1],
                               init_scale_factor = mc[(case, "mh_init_scale_factor")][1], drop = mc[(case, "mh_drop")][1],
                               conf_sig = mc[(case, "mh_conf_sig")][1])
# the context of a case without its MCMC: the model at the mode
function mc_setup(case)
    c = MC_CASES[case]
    options = replace(c[3], r"mh_replic=\d+" => "mh_replic=0", "mh_posterior_mode_estimation, " => "", r"mh_initialize_from[a-z_]*(='[^']*')?, " => "",
                      ", smoother" => "", "dirname=other_folder, " => "", "mode_compute=4, mh" => "mode_compute=0, mode_file=sw_few_mode, mh")
    context = eo_run(EO_TMP, "setup_$case", c[1], options; macro_variable = c[2])
    observations, varobs = eo_observations(context, EO_TMP, eo_options(EO_TMP, "setup_$case"))
    return context, observations, varobs
end

@testset "a new MCMC from the end of a previous one, the mode from an MCMC: replay of MATLAB's random numbers" begin
    for case in ("next_sw", "record_sw", "next_nkm", "mode_sw")
        context, observations, varobs = mc_setup(case)
        ep = context.work.estimated_parameters
        perm = D.matlab_parameter_order(ep)
        iperm = invperm(perm)
        npar = length(perm)
        @test D.estimated_matlab_names(ep)[perm] == mc_text[(case, "names")]
        options, o = mc_options(case), D.EstimationOptions()
        case == "record_sw" && (context.workspaces[:prior_trunc] = 0.05)
        nblck = options.nblck
        previous = if case == "mode_sw"
            nothing
        else
            name = case == "next_nkm" ? "prev_nkm" : "prev_sw"
            D.read_previous_mcmc(case == "record_sw" ?
                D.EstimationOptions(mh_initialize_from_previous_mcmc = true,
                                    mh_initialize_from_previous_mcmc_record = "$name/metropolis/$(name)_mh_history_0.mat",
                                    mh_initialize_from_previous_mcmc_prior = "$name/prior/definition.mat") :
                D.EstimationOptions(mh_initialize_from_previous_mcmc = true, mh_initialize_from_previous_mcmc_directory = name), EO_TMP)
        end
        normals = reduce(hcat, mc_normals[case])
        uniforms = filter(!isnan, [r[2] for r in mc_iterations[case]])
        rng = D.MHReplayRandom(normals, uniforms)
        if case == "mode_sw"
            mode, invhess = D.slice_start(context)
            @test eo_gap(vec(invhess[perm, perm]), mc[(case, "invhess")]) <= EO_TOL
        else
            mode, invhess = mc[(case, "start")][iperm], reshape(mc[(case, "invhess")], npar, npar)[iperm, iperm]
            @test previous.last == reshape(mc[(replace(case, r"^(next|record)" => "prev"), "last_parameters")], 1, :)
        end
        case == "next_nkm" && @test eo_gap(D.mcmc_jumping_covariance(zeros(0, 0), ep, "prior_variance"), invhess) <= EO_TOL
        D.posterior_sampler!(context, observations, varobs, mode, invhess; options = options, rng = rng, previous = previous, display = false,
                             statistics = case != "mode_sw")
        @test rng.inormal == size(normals, 2) && rng.iuniform == length(uniforms)
        e = context.results.model_results[1].estimation
        chains = e.mh_chains
        @test size(chains.draws) == (options.replic, npar, nblck)
        initial = eo_gap(vec(chains.initial[:, perm]), mc[(case, "initial_parameters")])
        @test initial <= EO_TOL && eo_gap(chains.initial_logpost, mc[(case, "initial_logpost")]) <= EO_TOL
        m = reduce(hcat, mc_chains[case])      # draw, x, log posterior
        j = reduce(vcat, [hcat(1:options.replic, chains.draws[:, perm, b], chains.logpost[:, b]) for b in 1:nblck])
        gap = eo_gap(j, permutedims(m))
        @test gap <= EO_TOL
        @test eo_gap(chains.accepted ./ options.replic, mc[(case, "acceptance_ratio")]) <= EO_TOL
        if case == "mode_sw"
            # the mode, standard deviations and covariance from the draws; no posterior statistics
            D.store_mcmc_mode!(context, options; display = false)
            @test eo_gap(e.posterior_mode[perm], mc[(case, "posterior_mode")]) <= EO_TOL && e.mh_statistics === nothing
            @test eo_gap(e.posterior_mode_std[perm], mc[(case, "posterior_std_at_mode")]) <= EO_TOL
            @test eo_gap(e.posterior_mode[perm], mc[(case, "mh_mode_x")]) <= EO_TOL
            @test norm(e.posterior_mode_covariance[perm, perm] * reshape(mc[(case, "mh_mode_hh")], npar, npar) - I) <= 1e-8
            @test !haskey(mc, (case, "posterior_mean")) && !("SmoothedVariables" in mc_text[(case, "fields")])
        else
            @test eo_gap(e.mh_statistics.mean[perm], mc[(case, "posterior_mean")]) <= EO_TOL
            # the parameter that the previous run did not estimate is drawn, the others are its last point
            new = findall(!in(previous.names), D.estimated_matlab_names(ep)[perm])
            @test length(new) == (case == "record_sw" ? 0 : 1)
            old = setdiff(1:npar, new)
            position = [findfirst(==(n), previous.names) for n in D.estimated_matlab_names(ep)[perm][old]]
            kept = chains.initial[:, perm][1, old] .== previous.last[1, position]
            # record_sw: with prior_trunc the last point of crpi is outside the bounds, it is drawn too
            @test kept == (case == "record_sw" ? [false, true] : fill(true, length(old)))
        end
        @printf("  %-12s %d x %d draws, %d normal vectors: initial points within %.1e, draws and log posteriors within %.1e\n", case, nblck, options.replic,
                size(normals, 2), initial, gap)
    end
end

@testset "load_results_after_load_mh on MATLAB's files" begin
    c = MC_CASES["prev_sw"]
    # make_mcmc.m: the second run changes mh_drop and mh_conf_sig, the results are those of the first
    commands = replace(c[3], "mh_replic=40," => "mh_replic=0, load_mh_file, load_results_after_load_mh, mh_drop=0.2, mh_conf_sig=0.5,")
    context = eo_run(EO_TMP, "prev_sw", c[1], commands; macro_variable = "FOUR")
    ep = context.work.estimated_parameters
    perm = D.matlab_parameter_order(ep)
    e = context.results.model_results[1].estimation
    s = e.mh_statistics
    for (j, q) in ((s.mean, "posterior_mean"), (s.median, "posterior_median"), (s.var, "posterior_variance"), (s.hpd_lb, "posterior_hpdinf"),
                   (s.hpd_ub, "posterior_hpdsup"), (e.posterior_mode, "posterior_mode"), (e.posterior_mode_std, "posterior_std_at_mode"))
        @test eo_gap(j[perm], mc[("load_sw", q)]) <= EO_TOL
        @test isequal(mc[("load_sw", q)], mc[("prev_sw", q)])
    end
    @test s.log_marginal_density_mhm == mc[("load_sw", "mhm")][1] == mc[("prev_sw", "mhm")][1]
    @test length(D.posterior_density_results(context).posterior_density) == 4
    # without the option, the statistics of the draws with the new options
    context = eo_run(EO_TMP, "prev_sw", c[1], replace(commands, "load_results_after_load_mh, " => ""); macro_variable = "FOUR")
    @test eo_gap(context.results.model_results[1].estimation.mh_statistics.mean[perm], mc[("load_sw", "posterior_mean")]) > 1e-4
end

@testset "the commands, with Dynare.jl's own files" begin
    data = "datafile='usmodel_data.csv', first_obs=71, nobs=60, plot_priors=0, nograph"
    chain = "mh_jscale=0.4, sub_draws=0"
    # two chains, then a model with one more parameter from their end, in another folder
    c1 = eo_run(EO_TMP, "own_prev", "sw_few", "estimation($data, mode_compute=0, mode_file=sw_few_mode, mh_replic=50, mh_nblocks=2, $chain);"; macro_variable = "FOUR")
    first_run = c1.results.model_results[1].estimation.mh_chains
    c2 = eo_run(EO_TMP, "own_next", "sw_few", "estimation($data, mode_compute=0, mode_file=sw_few_mode, mh_replic=30, mh_nblocks=1, $chain, dirname=elsewhere, " *
                "mh_initialize_from_previous_mcmc, mh_initialize_from_previous_mcmc_directory='own_prev');")
    second = c2.results.model_results[1].estimation.mh_chains
    names1, names2 = D.estimated_matlab_names(c1.work.estimated_parameters), D.estimated_matlab_names(c2.work.estimated_parameters)
    old = findall(in(names1), names2)
    @test length(old) == 4 && size(second.draws) == (30, 5, 2)      # as many chains as before
    @test second.initial[:, old] == permutedims(first_run.draws[end, [findfirst(==(n), names1) for n in names2[old]], :])
    @test isfile(joinpath(EO_TMP, "elsewhere", "metropolis", "own_next_mh_history.jls")) && !isdir(joinpath(EO_TMP, "own_next", "metropolis"))
    @test isdir(joinpath(EO_TMP, "elsewhere", "output"))
    # a folder whose name isn't the model's (pydynare #604: MATLAB finds no file there)
    @test D.read_previous_mcmc(D.EstimationOptions(mh_initialize_from_previous_mcmc = true, mh_initialize_from_previous_mcmc_directory = "elsewhere"),
                               EO_TMP).names == names2[D.matlab_parameter_order(c2.work.estimated_parameters)]
    # load_results_after_load_mh
    options = "$data, mode_compute=0, mode_file=sw_few_mode, mh_replic=0, load_mh_file, mh_drop=0.1, mh_nblocks=2, $chain"
    c3 = eo_run(EO_TMP, "own_prev", "sw_few", "estimation($options, load_results_after_load_mh);"; macro_variable = "FOUR")
    s1, s3 = (c.results.model_results[1].estimation.mh_statistics for c in (c1, c3))
    @test s3.mean == s1.mean && s3.log_marginal_density_mhm == s1.log_marginal_density_mhm
    @test c3.results.model_results[1].estimation.convergence !== nothing
    # the mode from an MCMC: mode_compute and the smoother don't run, no statistics; the parameters are those before the estimation
    c4 = eo_run(EO_TMP, "own_mode", "sw_few", "estimation($data, mode_compute=4, mh_posterior_mode_estimation, mh_replic=60, mh_nblocks=2, $chain, smoother);")
    e = c4.results.model_results[1].estimation
    k = argmax(e.mh_chains.logpost)
    @test e.posterior_mode == e.mh_chains.draws[k[1], :, k[2]] && size(e.posterior_mode_covariance) == (5, 5)
    @test e.mh_statistics === nothing && e.smoother === nothing && isempty(D.estimation_optimization_info(c4))
    # its saved results are a mode file
    c5 = eo_run(EO_TMP, "own_from_mode", "sw_few", "estimation($data, mode_compute=0, mode_file=own_mode, mh_replic=0);")
    @test c5.results.model_results[1].estimation.posterior_mode == e.posterior_mode
    # OccBin: a search without Hessian, then an MCMC with the prior's variances
    c6 = eo_run(EO_TMP, "own_nkm", "nkm_few", replace(MC_CASES["next_nkm"][3], "'prev_nkm'" => "'prev_nkm'", "mh_replic=25" => "mh_replic=15"))
    @test size(c6.results.model_results[1].estimation.mh_chains.draws) == (15, 5, 1)
end

@testset "what is refused, and what is ignored" begin
    behaviour = Dict{String, String}()
    name = ""
    for l in eachline(joinpath(EO_DIR, "matlab_behaviour.txt"))
        startswith(l, "#") && continue
        startswith(l, "  ") ? (behaviour[name] *= l * "\n") : (name = l; behaviour[name] = "")
    end
    cases = Dict(eo_cases("behaviour_cases.txt"))
    run_case(name) = (c = cases[name]; eo_run(EO_TMP, name, c[1], c[3]; macro_variable = c[2]))
    for (name, message) in (("mcmc_without_hessian", "MCMC cannot start"), ("observed_and_list", "when listing variables after the estimation command"),
                            ("rolling_without_nobs", "needs the option nobs"), ("rolling_and_recursive", "cannot simultaneously do rolling window and recursive"),
                            ("optimizer_zero", "Optimization algorithm 0 is unknown"), ("gradient_method_4", "Unknown method for gradient evaluation"),
                            ("previous_without_directory", "needs mh_initialize_from_previous_mcmc_directory"))
        @test occursin("  error:", behaviour[name])
        @test occursin(message, eo_error(() -> run_case(name)))
    end
    # MATLAB can't start two chains from two previous ones (pydynare #363); Dynare.jl does
    @test occursin("  error:", behaviour["previous_two_chains"])
    # ignored without mh_initialize_from_previous_mcmc
    @test occursin("  runs", behaviour["previous_not_asked"])
    context = @test_logs (:warn, r"have no effect without mh_initialize_from_previous_mcmc") match_mode = :any run_case("previous_not_asked")
    @test size(context.results.model_results[1].estimation.mh_chains.draws, 3) == 2
    # the mode of the prior, and no MCMC: the smoother there, no mode
    @test occursin("  runs", behaviour["mode_without_mcmc"]) && !occursin("posterior_mode", behaviour["mode_without_mcmc"])
    e = run_case("mode_without_mcmc").results.model_results[1].estimation
    @test isempty(e.posterior_mode) && e.smoother !== nothing
    # the statements of a .m data file that need MATLAB
    mktempdir() do dir
        file = joinpath(dir, "data.m")
        for (text, name, value) in (("x = [1, 2 -3];", "x", [1.0 2.0 -3.0]), ("x = [1 2\n 3 4]'; % [5", "x", [1.0 3.0; 2.0 4.0]), ("x=1e-3", "x", fill(1e-3, 1, 1)))
            write(file, text)
            @test D.read_m_datafile(file)[name] == value
        end
        for text in ("x = randn(10, 1);", "x = [1; 2]; x(2) = 3;", "x = [1; 2]; x = x/100;", "x = [1 - 2; 3];", "load data;", "x = [1 2; 3];", "x = [1; 2")
            write(file, text)
            @test occursin("datafile: $file", eo_error(() -> D.read_m_datafile(file)))
        end
    end
    for (options, message) in (("lik_init=2, endogenous_prior", "not supported with non-stationary models"), ("analytic_derivation, endogenous_prior", "are not compatible"))
        @test occursin(message, eo_error(() -> eo_run(EO_TMP, "endogenous_refused", "sw_few",
            "estimation(datafile='usmodel_data.csv', first_obs=71, nobs=60, mode_compute=4, $options, mh_replic=0, plot_priors=0, nograph);")))
    end
    # options that Dynare.jl doesn't have
    for (options, message) in ((Dict{String, Any}("additional_optimizer_steps" => [4, 6]), "additional_optimizer_steps = 6 is not supported yet"),
                               (Dict{String, Any}("cova_compute" => 2), "cova_compute must be 0 or 1"),
                               (Dict{String, Any}("huge_number" => 0), "huge_number must be positive"))
        @test occursin(message, eo_error(() -> D.translate_estimation_options(options)))
    end
    @test occursin("huge_number with mode_check", eo_error(() -> eo_run(EO_TMP, "huge_check", "nkm_few",
        "estimation(datafile='nkm_data.csv', nobs=60, mode_compute=0, huge_number=100, mode_check, mh_replic=0, plot_priors=0, nograph);")))
end
end
