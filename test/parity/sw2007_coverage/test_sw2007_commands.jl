# Parity test: Smets and Wouters (2007) against MATLAB Dynare 7.2 for command variants otherwise tested on fs2000:
# forecast (histval, conf_sig, measurement errors and the graphs' arrays), calib_smoother (kalman_algo, decomposition
# and covariance, sample window, filter_initial_state, parameter_set, errors), the mode_check options,
# shock_decomposition (parameter_set = prior_mean, epilogue, plot selection), conditional_forecast (conf_sig, histval,
# calibration after estimation) and plot_conditional_forecast.
# Fixtures, cases and how to regenerate them: README.md here (make_fixtures_commands.m, run_matlab_commands.sh).
# Tolerance: |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|), the same NaN pattern.
using Dynare
using Dynare.Printf: @printf
using Test
import Dynare.JSON
include(joinpath(@__DIR__, "..", "measured_noise.jl"))

const SWM_DIR = @__DIR__
const SWM_TOL = 1e-9

swm_num(s) = parse(Float64, s)      # NaN, Inf and -Inf as MATLAB writes them
swm_rows(file) = (split(l, ',') for l in eachline(joinpath(SWM_DIR, file)) if !startswith(l, "#"))

# (run, object, name) => values
const SWM_FX = Dict{Tuple{String, String, String}, Vector{Float64}}(
    (String(f[1]), String(f[2]), String(f[3])) => swm_num.(filter(!isempty, f[4:end]))
    for f in swm_rows("commands_fixtures_values.csv"))
# (run, kind, name) => value
const SWM_INFO = let d = Dict{Tuple{String, String, String}, String}()
    for line in eachline(joinpath(SWM_DIR, "commands_fixtures_info.csv"))
        (startswith(line, "#") || startswith(line, "run,kind")) && continue
        f = split(line, ','; limit = 4)
        d[(String(f[1]), String(f[2]), String(f[3]))] = String(f[4])
    end
    d
end
# (run, "<object>.move", name) => MATLAB's own movement at those points (the calib_smoother runs at the calibration)
const SWM_NOISE = Dict{Tuple{String, String, String}, Vector{Float64}}(
    (String(f[1]), String(f[2]), String(f[3])) => swm_num.(filter(!isempty, f[4:end]))
    for f in swm_rows("commands_fixtures_noise.csv"))
# key => (draws of the conditional loop, of the unconditional loop), column-major
const SWM_DRAWS = let d = Dict{String, NTuple{2, Vector{Vector{Float64}}}}()
    for f in swm_rows("commands_cf_draws.csv")
        v = get!(d, String(f[1]), (Vector{Float64}[], Vector{Float64}[]))
        loop = parse(Int, f[2])
        @assert parse(Int, f[3]) == length(v[loop]) + 1
        push!(v[loop], swm_num.(f[4:end]))
    end
    d
end

swm_fx(run, object, name) = SWM_FX[(run, object, name)]
swm_info(run, kind, name) = SWM_INFO[(run, kind, name)]
swm_names(run, object) = sort([k[3] for k in keys(SWM_FX) if k[1] == run && k[2] == object])

function swm_gap(j, m)
    length(j) == length(m) || return Inf
    g = 0.0
    for (x, y) in zip(j, m)
        xn, yn = ismissing(x) || isnan(x), isnan(y)
        xn && yn && continue
        (xn || yn) && return Inf
        g = max(g, x == y ? 0.0 : abs(x - y) / max(1.0, abs(y)))
    end
    return g
end

function swm_report(run, what, g, n = 0)
    @printf("  %-26s %-50s gap %.1e%s\n", run, what, g, n > 0 ? " ($n series)" : "")
    return g
end

# the series `names` of an object: the largest gap between value(name) and the fixture
function swm_check(run, object, names, value; label = object)
    g, worst = 0.0, ""
    for n in names
        gn = swm_gap(value(n), swm_fx(run, object, n))
        gn >= g && (worst = n)
        g = max(g, gn)
    end
    swm_report(run, label, g, length(names))
    g <= SWM_TOL || println("    largest gap: $worst, Julia ", first(value(worst), 3), " MATLAB ",
                            first(swm_fx(run, object, worst), 3), ", lengths ", length(value(worst)), " ",
                            length(swm_fx(run, object, worst)))
    @test g <= SWM_TOL
end

const SWM_TMP = mktempdir()
let
    for f in readdir(SWM_DIR)
        startswith(f, "sw_cmd_") && endswith(f, ".mod") && cp(joinpath(SWM_DIR, f), joinpath(SWM_TMP, f))
    end
    for f in ("sw2007_common.inc", "usmodel_data.csv", "usmodel_mode.mat")
        cp(joinpath(SWM_DIR, "..", "sw2007", f), joinpath(SWM_TMP, f))
    end
    cp(joinpath(SWM_DIR, "..", "shock_decomposition", "sw_rt.mod"), joinpath(SWM_TMP, "sw_rt.mod"))
end

# (context, nothing), or (nothing, the error message)
function swm_run(name)
    try
        ctx = redirect_stdout(devnull) do
            cd(() -> dynare(joinpath(SWM_TMP, name * ".mod"), "stoponerror"), SWM_TMP)
        end
        return ctx, nothing
    catch e
        return nothing, sprint(showerror, e)
    end
end

# runs <name>.mod; a failure to run is a failed test
function swm_context(name)
    ctx, err = swm_run(name)
    err === nothing || println("    $name: ", first(err, 600))
    @test err === nothing
    return ctx
end

# The graphs' arrays (MATLAB's figures as dyn_saveas saved them) against Dynare.jl's forecast figures
function swm_forecast_graphs(ctx, run)
    D = Dynare
    figs = D.forecast_graph_results(ctx)
    n = parse(Int, swm_info(run, "figures", "number"))
    @test figs !== nothing && length(figs) == n
    (figs === nothing || length(figs) != n) && return
    gap = 0.0
    for (k, fig) in enumerate(figs)
        folder, file, name = split(swm_info(run, "figure", string(k)), '|')
        @test fig.name == name
        @test fig.matlab_file == "$folder/$file"
        @test length(fig.panels) == parse(Int, swm_info(run, "axes_nbr", string(k)))
        for (a, p) in enumerate(fig.panels)
            key = "$k.$a"
            grid, title = split(swm_info(run, "panel", key), '|')
            @test [fig.nr, fig.nc, p.position] == parse.(Int, split(grid))
            @test p.title == title
            lim = swm_num.(split(swm_info(run, "limits", key)))
            @test (p.xlim === nothing) == (lim[3] == 1)
            p.xlim === nothing || (gap = max(gap, swm_gap(collect(p.xlim), lim[1:2])))
            p.ylim === nothing && @test lim[6] == 1
            p.ylim === nothing || (gap = max(gap, swm_gap(collect(p.ylim), lim[4:5])))
            nobj = parse(Int, swm_info(run, "objects", key))
            @test length(p.series) == nobj
            for (o, s) in enumerate(p.series[1:min(end, nobj)])
                type, style, width = split(swm_info(run, "object", "$key.$o"))
                @test String(s.kind) == type && s.linestyle == style && s.width == swm_num(width)
                gap = max(gap, swm_gap(s.x, swm_fx(run, "graph.x", "$key.$o")),
                          swm_gap(s.y, swm_fx(run, "graph.y", "$key.$o")))
            end
        end
        file_png = replace(file, r"(\d+)$" => s"_\1") * ".png"
        @test isfile(joinpath(SWM_TMP, run, "graphs", file_png))
    end
    swm_report(run, "forecast graphs ($n figures)", gap)
    @test gap <= SWM_TOL
end

function swm_forecast(run; horizon, task = nothing, graphs = false)
    D = Dynare
    ctx = swm_context(run)
    ctx === nothing && return
    fr = D.forecast_results(ctx)
    @test fr isa D.ForecastResults
    fr isa D.ForecastResults || return
    @test fr.horizon == horizon
    task === nothing || @test fr.task == task
    @test fr.conf_sig == swm_num(swm_info(run, "option", "conf_sig"))
    for object in ("Mean", "HPDinf", "HPDsup", "HPDinf_ME", "HPDsup_ME")
        stored = getfield(fr, Symbol(object))
        if !haskey(SWM_INFO, (run, "field", object))
            @test isempty(stored)
            continue
        end
        vars = String.(split(swm_info(run, "field", object)))
        @test sort(collect(keys(stored))) == sort(vars)
        swm_check(run, object, vars, v -> get(stored, v, Float64[]))
    end
    graphs && swm_forecast_graphs(ctx, run)
end

# the Julia value of a fixture series of calib_smoother
function swm_cs_value(ctx, object, name)
    r = ctx.results.model_results[1].estimation
    s, ci = r.smoother, r.calib_smoother
    i(v) = findfirst(==(v), s.endogenous_names)
    object == "SmoothedVariables" && return s.smoothed_variables[:, i(name)]
    object == "UpdatedVariables" && return s.updated_variables[:, i(name)]
    object == "FilteredVariables" && return s.filtered_variables[:, i(name)]
    object == "SmoothedShocks" && return s.smoothed_shocks[:, findfirst(==(name), s.exogenous_names)]
    object == "Smoother.Constant" && return [ci.constant[i(name)]]
    object == "Smoother.SteadyState" && return ci.steady_state
    object == "Smoother.Variance.diag" && return ci.variance[i(name), i(name), :]
    object == "Smoother.Variance.cov" && return ci.variance[i("y"), i("c"), :]
    m = match(r"^FilteredVariablesKStepAhead\.step(\d+)$", object)
    m === nothing || return s.filtered_variables_k_step_ahead[findfirst(==(parse(Int, m[1])), s.filter_step_ahead), i(name), :]
    m = match(r"^FilteredVariablesKStepAheadVariances\.step(\d+)\.diag$", object)
    m === nothing || return ci.k_step_ahead_variances[findfirst(==(parse(Int, m[1])), ci.filter_step_ahead), i(name), i(name), :]
    m = match(r"^FilteredVariablesShockDecomposition\.step(\d+)\.component(\d+)$", object)
    m === nothing || return ci.filter_decomposition[findfirst(==(parse(Int, m[1])), ci.filter_step_ahead), i(name), parse(Int, m[2]), :]
    error("unknown fixture object $object")
end

function swm_calib_smoother(run)
    ctx = swm_context(run)
    ctx === nothing && return
    r = ctx.results.model_results[1].estimation
    @test r.smoother !== nothing && r.calib_smoother !== nothing
    (r.smoother === nothing || r.calib_smoother === nothing) && return
    ci = r.calib_smoother
    option(k) = swm_info(run, "option", k)
    @test ci.nobs == parse(Int, option("nobs"))
    @test ci.first_obs == parse(Int, option("first_obs"))
    @test ci.kalman_algo == parse(Int, option("kalman_algo"))
    @test ci.filtered_vars == (option("filtered_vars") == "1")
    @test ci.parameter_set == option("parameter_set")
    sizes(k) = Tuple(parse.(Int, split(swm_info(run, "size", k))))
    haskey(SWM_INFO, (run, "size", "FilteredVariablesKStepAhead")) &&
        @test size(r.smoother.filtered_variables_k_step_ahead) == sizes("FilteredVariablesKStepAhead")
    if swm_info(run, "present", "Smoother.Variance") == "1"
        @test ci.variance !== nothing && size(ci.variance) == sizes("Smoother.Variance")
    else
        @test ci.variance === nothing
    end
    for (field, jl) in (("FilteredVariablesKStepAheadVariances", ci.k_step_ahead_variances),
                        ("FilteredVariablesShockDecomposition", ci.filter_decomposition))
        if swm_info(run, "present", field) == "1"
            @test jl !== nothing && size(jl) == sizes(field)
        else
            @test jl === nothing
        end
    end
    objects = sort(unique([k[2] for k in keys(SWM_FX) if k[1] == run]))
    groups = Dict{String, Vector{String}}()
    for o in objects
        push!(get!(groups, replace(o, r"\.(step|component)\d+" => s".\1"), String[]), o)
    end
    # the runs at the calibration (crhoa = .9977, crhog = .9957) are ill conditioned: every point of them is compared
    # with the measured-noise criterion, which keeps the plain rule wherever 10 times MATLAB's movement doesn't
    # exceed it (../measured_noise.jl; movements: commands_fixtures_noise.csv)
    noisy = any(k -> k[1] == run, keys(SWM_NOISE))
    noisy && @test measured_noise_machine(joinpath(SWM_DIR, "commands_fixtures_noise.csv")) ==
                   measured_noise_machine(joinpath(SWM_DIR, "commands_fixtures_values.csv")) !== nothing
    for (group, members) in sort(collect(groups); by = first)
        g, n = 0.0, 0
        beyond = Tuple{String, String}[]
        for o in members, name in swm_names(run, o)
            jl = swm_cs_value(ctx, o, name)
            gn = swm_gap(jl, swm_fx(run, o, name))
            g = max(g, gn)
            n += 1
            gn <= SWM_TOL && continue
            push!(beyond, (o, name))
            if noisy && length(jl) == length(swm_fx(run, o, name))
                c = measured_noise_check("$run $o $name", jl, swm_fx(run, o, name), SWM_NOISE[(run, "$o.move", name)])
                @test c.ok
            else
                println("    $o $name: gap $gn")
                @test gn <= SWM_TOL
            end
        end
        swm_report(run, group, g, n)
        @test n > 0
    end
end

function swm_mode_check()
    run = "sw_cmd_mc"
    D = Dynare
    ctx = swm_context(run)
    ctx === nothing && return
    mc = ctx.results.model_results[1].estimation.mode_check
    @test mc isa D.ModeCheckResults
    mc isa D.ModeCheckResults || return
    names = D.matlab_parameter_name.(mc.names)
    npar = count(k -> k[1] == run && k[2] == "parameter", keys(SWM_INFO))
    @test length(names) == npar
    gaps = Dict("mode_check.grid" => 0.0, "mode_check.logpost" => 0.0, "mode_check.loglik_kernel" => 0.0,
                "mode_check.mode" => 0.0)
    for i in 1:npar
        pn = swm_info(run, "parameter", string(i))
        k = findfirst(==(pn), names)
        @test length(mc.grid[k]) == parse(Int, swm_info(run, "points", string(i)))
        for (object, jl) in (("mode_check.grid", mc.grid[k]), ("mode_check.logpost", mc.log_posterior[k]),
                             ("mode_check.loglik_kernel", mc.log_likelihood_kernel[k]),
                             ("mode_check.mode", [mc.mode[k]]))
            g = swm_gap(jl, swm_fx(run, object, string(i)))
            g <= SWM_TOL || println("    $pn $object: gap $g, Julia $jl, MATLAB ", swm_fx(run, object, string(i)))
            gaps[object] = max(gaps[object], g)
        end
    end
    for (object, g) in sort(collect(gaps))
        @test swm_report(run, object, g, npar) <= SWM_TOL
    end
    files = D.plot_mode_check(mc; context = ctx)
    @test length(files) == 4 && all(isfile, files)    # nine parameters a figure, 36 parameters
end

# the shock decomposition of the run `run` against its fixture rows; `skip`: rows Dynare.jl doesn't have
function swm_shock_decomposition(ctx, run; skip = String[])
    sd = ctx.results.model_results[1].estimation.shock_decomposition
    @test sd !== nothing
    sd === nothing && return
    rows = String.(split(swm_info(run, "names", "rows")))
    comps = String.(split(swm_info(run, "names", "components")))
    jrows = isempty(sd.i_var) ? sd.endogenous_names : sd.endogenous_names[sd.i_var]
    z = sd.shock_decomposition
    @test vcat(sd.exogenous_names, ["initial_values", "smoothed"]) == comps
    keep = filter(!in(skip), rows)
    @test jrows == keep
    size3 = parse(Int, split(swm_info(run, "size", "shock_decomposition"))[3])
    @test size(z) == (length(keep), length(comps), size3)
    for (object, value) in (("sd", (i, k) -> z[i, k, :]), ("sdsum", (i, k) -> [sum(z[i, k, :])]))
        g, n = 0.0, 0
        for name in comps, v in keep
            haskey(SWM_FX, (run, "$object.$v", name)) || continue
            i = findfirst(==(v), jrows)
            k = findfirst(==(name), comps)
            gn = i === nothing ? Inf : swm_gap(value(i, k), swm_fx(run, "$object.$v", name))
            gn <= SWM_TOL || println("    $object $v $name: gap $gn")
            g = max(g, gn)
            n += 1
        end
        @test n > 0
        @test swm_report(run, object == "sd" ? "shock_decomposition" : "shock_decomposition, sums over time", g, n) <= SWM_TOL
    end
end

function swm_conditional_forecast(run)
    D = Dynare
    ctx = swm_context(run)
    ctx === nothing && return nothing
    cfp = ctx.workspaces[:conditional_forecast_paths]
    st = only(s for s in JSON.parsefile(joinpath(SWM_TMP, run, "model", "json", "modfile.json"); dicttype = Dict{String, Any})["statements"]
              if s["statementName"] == "conditional_forecast")
    fr = D.conditional_forecast_results(ctx)
    @test fr.instruments == split(swm_info(run, "instruments", "names"))
    @test fr.graph_title == swm_info(run, "graph", "title")
    # the constrained variables follow their paths (with Dynare.jl's own draws)
    g = 0.0
    for (i, v) in enumerate(cfp.variables), t in axes(cfp.paths, 2)
        isfinite(cfp.paths[i, t]) && (g = max(g, abs(fr.cond_mean[v][1 + t] - cfp.paths[i, t])))
    end
    @test swm_report(run, "constrained paths (Julia's draws)", g) <= 1e-12
    # replay with MATLAB's draws
    nx = ctx.models[1].exogenous_nbr
    periods = parse(Int, swm_info(run, "option", "periods"))
    replic = parse(Int, swm_info(run, "option", "replic"))
    key = swm_info(run, "draws", "key")
    @test key == "$(nx)x$(periods)x$(replic)"
    cond, uncond = SWM_DRAWS[key]
    draws = (cond = [reshape(z, nx, periods) for z in cond], uncond = [reshape(z, nx, periods) for z in uncond])
    fr = redirect_stdout(() -> D.conditional_forecast!(ctx, st; draws = draws), devnull)
    for (object, field, row) in (("cond.Mean", :cond_mean, 0), ("cond.ci_lo", :cond_ci, 1), ("cond.ci_hi", :cond_ci, 2),
                                 ("uncond.Mean", :uncond_mean, 0), ("uncond.ci_lo", :uncond_ci, 1),
                                 ("uncond.ci_hi", :uncond_ci, 2), ("controlled_exo.Mean", :controlled_exo_mean, 0),
                                 ("controlled_exo.ci_lo", :controlled_exo_ci, 1),
                                 ("controlled_exo.ci_hi", :controlled_exo_ci, 2))
        x = getfield(fr, field)
        swm_check(run, object, swm_names(run, object), v -> row == 0 ? x[v] : x[v][row, :])
    end
    return ctx
end

# plot_conditional_forecast: the arrays Dynare.jl draws (series of the Plots figure) against MATLAB's (the two areas
# of the conditional band, upper then lower, and the four lines), on the results of MATLAB's draws
function swm_conditional_plot(ctx, run, periods)
    D = Dynare
    n = parse(Int, swm_info(run, "figures", "number"))
    gap = 0.0
    for k in 1:n
        folder, file, name = split(swm_info(run, "figure", string(k)), '|')
        v = String(last(split(file, "Conditional_forecast_Calibration_")))
        field = Dict{String, Any}("symbol_list" => [v])
        periods === nothing || (field["periods"] = periods)
        png = joinpath(SWM_TMP, run, "graphs", "$file.png")
        rm(png; force = true)
        redirect_stdout(() -> D.plot_conditional_forecast!(ctx, field; nodisplay = true), devnull)
        @test isfile(png)
        pl = D.Plots.current()
        series = pl.series_list
        @test pl.subplots[1][:title] * "." == name
        @test length(series) == 5
        @test parse(Int, swm_info(run, "objects", "$k.1")) == 6
        length(series) == 5 || continue
        julia = [series[1][:y], series[1][:fillrange], series[2][:y], series[3][:y], series[4][:y], series[5][:y]]
        for o in 1:6
            gap = max(gap, swm_gap(julia[o], swm_fx(run, "graph.y", "$k.1.$o")),
                      swm_gap(series[min(o, 5)][:x], swm_fx(run, "graph.x", "$k.1.$o")))
        end
    end
    @test swm_report(run, "plot_conditional_forecast", gap, n) <= SWM_TOL
end

@testset verbose = true "Smets and Wouters (2007) command variants (MATLAB Dynare 7.2)" begin
    D = Dynare

    @testset "forecast" begin
        @testset "histval, conf_sig" begin
            swm_forecast("sw_cmd_fc_histval"; horizon = 12)
        end
        @testset "estimation(forecast, conf_sig): $run" for run in ("sw_cmd_est_fc_conf", "sw_cmd_est_fc_nosmoother")
            swm_forecast(run; horizon = 8, task = "smoother")
        end
        @testset "measurement errors and graphs: $run" for run in ("sw_cmd_fc_me", "sw_cmd_est_fc_me")
            swm_forecast(run; horizon = 8, graphs = true)
        end
    end

    @testset "calib_smoother: $run" for run in ("sw_cmd_cs_ka2", "sw_cmd_cs_ka3", "sw_cmd_cs_ka4", "sw_cmd_cs_covdec",
                                                 "sw_cmd_cs_window", "sw_cmd_cs_initstate", "sw_cmd_cs_prior_mean",
                                                 "sw_cmd_cs_prior_mode")
        swm_calib_smoother(run)
    end

    @testset "calib_smoother errors: $run" for run in ("sw_cmd_cs_prefilter", "sw_cmd_cs_nobs_range")
        expected = swm_info(run, "error", "dynare")
        ctx, err = swm_run(run)
        ok = err !== nothing && occursin(expected, replace(err, ',' => ';'))
        ok || println("    $run: MATLAB \"$expected\", Dynare.jl ", err === nothing ? "no error" : first(err, 400))
        @test ok
    end

    @testset "mode_check options" begin
        swm_mode_check()
    end

    @testset "shock_decomposition, parameter_set = prior_mean" begin
        ctx = swm_context("sw_cmd_sd_prior_mean")
        ctx === nothing || swm_shock_decomposition(ctx, "sw_cmd_sd_prior_mean")
    end

    @testset "shock_decomposition with_epilogue" begin
        # Dynare.jl can't evaluate the epilogue block (the preprocessor's JSON output has none) and raises an error
        ctx, err = swm_run("sw_cmd_sd_epilogue")
        @test err === nothing || occursin("with_epilogue is not supported yet", err)
        @test_broken err === nothing
        # without with_epilogue: the model's variables are MATLAB's (the epilogue variables are two further rows)
        src = read(joinpath(SWM_TMP, "sw_cmd_sd_epilogue.mod"), String)
        write(joinpath(SWM_TMP, "jl_cmd_sd_noepilogue.mod"), replace(src, "with_epilogue, " => ""))
        ctx = swm_context("jl_cmd_sd_noepilogue")
        ctx === nothing || swm_shock_decomposition(ctx, "sw_cmd_sd_epilogue"; skip = ["pinf4", "ygap"])
    end

    @testset "plot_shock_decomposition: selection" begin
        # no MATLAB fixture (MATLAB stores nothing but the plotted variables): the selection and the arithmetic, on
        # ../shock_decomposition/sw_rt.mod (its values are MATLAB's in that folder's test)
        context = swm_context("sw_rt")
        if context !== nothing
            sd = context.results.model_results[1].estimation.shock_decomposition
            plot_core(; kw...) = D.plot_shock_decomposition_core(context, ["y"]; record = false, kw...)[1]
            cd(SWM_TMP) do
                @test plot_core(realtime = 1, vintage = 40, display = false) == sd.realtime_shock_decomposition["time_40"]
                @test isfile(joinpath(context.modfileinfo.modfilepath, "graphs", "sw_rt_shock_decomposition_y.png"))
                # vintage 34: vintage 40 is the last period, with no conditional decomposition (MATLAB's neither)
                @test plot_core(realtime = 2, vintage = 34, graph = false) ==
                      sd.realtime_conditional_shock_decomposition["time_34"]
                @test plot_core(realtime = 3, graph = false) == sd.realtime_forecast_shock_decomposition["pool"]
                p = sd.realtime_shock_decomposition["pool"]
                z = plot_core(realtime = 1, type = "yoy", flip = true, graph = false)
                @test z == -(p[:, :, 1:(end - 3)] .+ p[:, :, 2:(end - 2)] .+ p[:, :, 3:(end - 1)] .+ p[:, :, 4:end])
                z = plot_core(realtime = 1, diff = true, graph = false)
                @test all(isnan, z[:, :, 1]) && z[:, :, 2:end] == p[:, :, 2:end] .- p[:, :, 1:(end - 1)]
                @test_throws ErrorException plot_core(realtime = 1, type = "aoa", graph = false)
            end
        end
    end

    @testset "conditional_forecast" begin
        for (run, plot_periods) in (("sw_cmd_cf_conf", 8), ("sw_cmd_cf_default", nothing), ("sw_cmd_cf_histval", 0),
                                    ("sw_cmd_cf_calib", 0))
            @testset "$run" begin
                ctx = swm_conditional_forecast(run)
                # the runs with a plot_conditional_forecast command in the .mod file
                ctx === nothing || plot_periods === 0 || swm_conditional_plot(ctx, run, plot_periods)
            end
        end
    end
end
