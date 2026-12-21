# Parity test: shock_decomposition, realtime_shock_decomposition, initial_condition_decomposition,
# squeeze_shock_decomposition and the grouping of plot_shock_decomposition against MATLAB Dynare
# 7.2. Fixtures, option tables and surprises: README.md here (made by make_fixtures.m,
# run_matlab.sh). Each fixture .mod runs unchanged through dynare() in a temporary folder.
using Dynare
using Dynare.Printf: @printf
using Test

const SD_DIR = @__DIR__
const SD_PARITY = joinpath(SD_DIR, "..")
const SD_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

# the runs of make_fixtures.m
const SD_RUNS = ["sw_sd_original", "sw_sd_default", "sw_sd_nobs60", "sw_sd_window", "sw_sd_init_state",
                 "sw_sd_calibration", "sw_sd_groups", "sw_sd_groups_default", "sw_sd_squeeze", "sw_sd_squeeze_list",
                 "sw_icd", "sw_rt", "sw_rt_presample", "sw_rt_fast", "sw_rt_noforecast", "fs_sd", "fs_sd_list",
                 "fs_sd_calibration", "fs_sd_prior_mean", "fs_sd_window", "fs_sd_init_state", "fs_sd_groups",
                 "fs_sd_prefilter", "fs_sd_epilogue", "fs_icd", "fs_rt", "fs_rt_fast", "fs_squeeze"]

sd_dynare(modfile) = dynare(modfile, "stoponerror")

# fixtures_sd_values.csv: ragged rows run,object,variable,component,v1,...
function sd_read_values(path)
    fx = Dict{String, Vector{Tuple{String, String, String, Vector{Float64}}}}()
    for line in eachline(path)
        startswith(line, "#") && continue
        f = split(line, ',')
        push!(get!(fx, String(f[1]), Tuple{String, String, String, Vector{Float64}}[]),
              (String(f[2]), String(f[3]), String(f[4]), parse.(Float64, f[5:end])))
    end
    return fx
end

# fixtures_sd_labels.csv: run,kind,index,name,value (the value may hold commas only in errors)
function sd_read_labels(path)
    rows = NamedTuple{(:run, :kind, :index, :name, :value), Tuple{String, String, Int, String, String}}[]
    for line in eachline(path)
        (startswith(line, "#") || startswith(line, "run,kind")) && continue
        f = split(line, ','; limit = 5)
        push!(rows, (run = String(f[1]), kind = String(f[2]), index = parse(Int, f[3]), name = String(f[4]),
                     value = length(f) > 4 ? String(f[5]) : ""))
    end
    return rows
end

# the inputs that run_matlab.sh copies next to the .mod files
function sd_inputs(tmp)
    for f in readdir(SD_DIR)
        (endswith(f, ".mod") || endswith(f, ".inc")) && cp(joinpath(SD_DIR, f), joinpath(tmp, f))
    end
    for f in (joinpath("sw2007", "sw2007_common.inc"), joinpath("sw2007", "usmodel_data.csv"),
              joinpath("sw2007", "usmodel_mode.mat"), joinpath("fs2000_likelihood", "fs2000_data.csv"),
              joinpath("mode_file", "fs2000_rho005_mode.mat"))
        cp(joinpath(SD_PARITY, f), joinpath(tmp, basename(f)))
    end
end

# the Julia array of a fixture object, and the names of its rows and columns
function sd_julia_array(context, object)
    sd = context.results.model_results[1].estimation.shock_decomposition
    rows = isempty(sd.i_var) ? sd.endogenous_names : sd.endogenous_names[sd.i_var]
    comps = vcat(sd.exogenous_names, ["initial_values", "smoothed"])
    parts = split(object, '.')
    name = String(parts[1])
    key = length(parts) > 1 ? String(parts[2]) : ""
    z = if name == "shock_decomposition"
        sd.shock_decomposition
    elseif name == "realtime_shock_decomposition"
        get(sd.realtime_shock_decomposition, key, nothing)
    elseif name == "conditional_shock_decomposition"
        get(sd.conditional_shock_decomposition, key, nothing)
    elseif name == "realtime_forecast_shock_decomposition"
        get(sd.realtime_forecast_shock_decomposition, key, nothing)
    elseif name == "realtime_conditional_shock_decomposition"
        get(sd.realtime_conditional_shock_decomposition, key, nothing)
    elseif name == "initval_decomposition"
        comps = vcat(sd.endogenous_names, ["shocks", "smoothed"])
        sd.initval_decomposition
    elseif name == "derived_groups"
        # the grouping of plot_shock_decomposition.m (make_the_groups) on oo_.shock_decomposition
        zz, labels = Dynare.shock_groups_decomposition(sd.shock_decomposition, context.work.shock_groups[key],
                                                       sd.exogenous_names)
        comps = labels
        zz
    else
        error("unknown fixture object $object")
    end
    return z, rows, comps
end

@testset "shock decompositions parity (MATLAB Dynare 7.2)" begin
    fx = sd_read_values(joinpath(SD_DIR, "fixtures_sd_values.csv"))
    labels = sd_read_labels(joinpath(SD_DIR, "fixtures_sd_labels.csv"))
    worst = Dict{String, Float64}()
    mktempdir() do tmp
        sd_inputs(tmp)
        for run in SD_RUNS
            @testset "$run" begin
                lab = [r for r in labels if r.run == run]
                err = [r for r in lab if r.kind == "error"]
                if run == "fs_sd_epilogue"
                    # with_epilogue: the preprocessor's JSON output (DynarePreprocessor_jll 7.0) has no
                    # epilogue block, so Dynare.jl can't evaluate the epilogue variables and raises an error
                    ok = try
                        cd(() -> sd_dynare(joinpath(tmp, run * ".mod")), tmp)
                        true
                    catch e
                        @test occursin("with_epilogue is not supported yet", sprint(showerror, e))
                        false
                    end
                    @test_broken ok
                    continue
                end
                if !isempty(err)
                    msg = replace(only(err).value, ";" => ",")
                    caught = try
                        cd(() -> sd_dynare(joinpath(tmp, run * ".mod")), tmp)
                        nothing
                    catch e
                        sprint(showerror, e)
                    end
                    @test caught !== nothing && occursin(msg, replace(caught, ";" => ","))
                    @printf("  %-22s error as MATLAB: %s\n", run, caught === nothing ? "none" : msg)
                    continue
                end
                context = cd(() -> sd_dynare(joinpath(tmp, run * ".mod")), tmp)
                sd = context.results.model_results[1].estimation.shock_decomposition
                @test sd !== nothing
                # orders of the dimensions
                @test sd.endogenous_names == [r.name for r in lab if r.kind == "endo"]
                @test sd.exogenous_names == [r.name for r in lab if r.kind == "exo"]
                for r in lab
                    if r.kind == "size"
                        z, _, _ = sd_julia_array(context, r.name)
                        @test z !== nothing && collect(size(z)) == parse.(Int, split(r.value))
                    elseif r.kind == "info"
                        if r.name == "shock_decomposition_info.parameter_set"
                            @test sd.parameter_set["shock_decomposition"] == r.value
                        elseif (m = match(r"^shock_decomposition_info\.(\w+)\.parameter_set$", r.name)) !== nothing
                            @test get(sd.parameter_set, m[1], "") == r.value
                        elseif r.name == "shock_decomposition_info.i_var"
                            @test sd.i_var == parse.(Int, split(r.value))
                        elseif r.name == "plot_shock_decomposition_info.i_var"
                            @test sd.plot_i_var == parse.(Int, split(r.value))
                        end
                    elseif r.kind == "group" || r.kind == "member"
                        gname, g = split(r.name, '.')
                        groups = context.work.shock_groups[String(gname)]
                        k = parse(Int, replace(g, "group" => ""))
                        @test (r.kind == "group" ? groups[k].first : join(groups[k].second, " ")) == r.value
                    end
                end
                gaps = Dict{String, Float64}()
                for (object, var, comp, values) in get(fx, run, [])
                    fingerprint = endswith(object, ".sum_over_time")
                    base = fingerprint ? object[1:(end - length(".sum_over_time"))] : object
                    z, rows, comps = sd_julia_array(context, base)
                    i = findfirst(==(var), rows)
                    k = findfirst(==(comp), comps)
                    @test z !== nothing && i !== nothing && k !== nothing
                    (z === nothing || i === nothing || k === nothing) && continue
                    v = fingerprint ? [sum(z[i, k, :])] : z[i, k, :]
                    @test length(v) == length(values)
                    length(v) == length(values) || continue
                    g = maximum(abs(x - y) / max(1.0, abs(y)) for (x, y) in zip(v, values); init = 0.0)
                    @test g <= SD_TOL
                    key = replace(object, r"time_\d+" => "time_j")
                    gaps[key] = max(get(gaps, key, 0.0), g)
                end
                for (k, g) in sort(collect(gaps))
                    @printf("  %-22s %-60s gap %.1e\n", run, k, g)
                    worst[k] = max(get(worst, k, 0.0), g)
                end
                if run == "fs_rt"
                    # plot_shock_decomposition: selection of the decomposition (realtime, vintage),
                    # type = yoy, diff, flip and the graphs. No MATLAB fixture (MATLAB stores nothing
                    # but the plotted variables): checks of the selection and of the arithmetic only
                    cd(tmp) do
                        D = Dynare
                        z, _ = D.plot_shock_decomposition_core(context, ["y"]; realtime = 1, vintage = 40,
                                                               display = false, record = false)
                        @test z == sd.realtime_shock_decomposition["time_40"]
                        @test isfile(joinpath(context.modfileinfo.modfilepath, "graphs", "fs_rt_shock_decomposition_y.png"))
                        z, _ = D.plot_shock_decomposition_core(context, ["y"]; realtime = 2, vintage = 40, graph = false,
                                                               record = false)
                        @test z == sd.realtime_conditional_shock_decomposition["time_40"]
                        z, _ = D.plot_shock_decomposition_core(context, ["y"]; realtime = 3, graph = false, record = false)
                        @test z == sd.realtime_forecast_shock_decomposition["pool"]
                        p = sd.realtime_shock_decomposition["pool"]
                        z, _ = D.plot_shock_decomposition_core(context, ["y"]; realtime = 1, type = "yoy", flip = true,
                                                               graph = false, record = false)
                        @test z == -(p[:, :, 1:(end - 3)] .+ p[:, :, 2:(end - 2)] .+ p[:, :, 3:(end - 1)] .+ p[:, :, 4:end])
                        z, _ = D.plot_shock_decomposition_core(context, ["y"]; realtime = 1, diff = true, graph = false,
                                                               record = false)
                        @test all(isnan, z[:, :, 1]) && z[:, :, 2:end] == p[:, :, 2:end] .- p[:, :, 1:(end - 1)]
                        @test_throws ErrorException D.plot_shock_decomposition_core(context, ["y"]; realtime = 1, type = "aoa",
                                                                                    graph = false, record = false)
                    end
                end
            end
        end
    end
    println("shock decompositions: largest gap per object over all runs")
    for (k, g) in sort(collect(worst))
        @printf("  %-60s %.1e\n", k, g)
    end
end
