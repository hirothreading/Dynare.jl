# Parity test: the init2shocks block and the option init2shocks of plot_shock_decomposition against MATLAB Dynare 7.2
# (README.md here). The .mod files run unchanged through dynare(); the values that each plot_shock_decomposition command
# plots are compared with those that MATLAB's plot_shock_decomposition.m passes to graph_decomp.m (make_fixtures.m).
using Dynare
using Dynare.Printf: @printf
using Test

const I2S_DIR = @__DIR__
const I2S_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|), the tolerance of ../shock_decomposition
i2s_gap(julia, matlab) = maximum(abs.(julia .- matlab) ./ max.(1.0, abs.(matlab)))

# rows run,plot,kind,... of fixtures.csv
i2s_rows() = [String.(split(l, ',')) for l in eachline(joinpath(I2S_DIR, "fixtures.csv")) if !startswith(l, "#")]
i2s_numbers(r, from) = parse.(Float64, r[from:end])

function i2s_inputs(tmp)
    for f in readdir(I2S_DIR)
        (endswith(f, ".mod") || f == "data_ca1.csv") && cp(joinpath(I2S_DIR, f), joinpath(tmp, f))
    end
    for f in ("sw2007_common.inc", "usmodel_data.csv", "usmodel_mode.mat")
        cp(joinpath(I2S_DIR, "..", "sw2007", f), joinpath(tmp, f))
    end
end
i2s_dynare(tmp, run) = cd(() -> dynare(joinpath(tmp, run * ".mod"), "stoponerror"), tmp)
i2s_error(tmp, run) = try
    i2s_dynare(tmp, run)
    ""
catch e
    sprint(showerror, e)
end

# the statements of a run in the preprocessor's JSON: each figure's command is run again on the final context, which
# returns the values and the labels it plots (`nograph`: nothing is drawn again)
const I2S_PLOT = "plot_shock_decomposition"
function i2s_figure(context, options, variables)
    o = Dict{String, Any}("plot_shock_decomp." * k => v for (k, v) in options)
    o["no_graph.plot_shock_decomposition"] = true
    return Dynare.plot_shock_decomposition!(context, Dict{String, Any}("statementName" => I2S_PLOT, "options" => o,
                                                                       "symbol_list" => variables))
end

# the figures of each run, in order (those of the .mod files that MATLAB draws)
const I2S_FIGURES = Dict(
    "i2s_ls2003" => [Dict(), Dict("use_shock_groups" => "trade"), Dict("init2shocks" => "default"),
                     Dict("init2shocks" => "default", "use_shock_groups" => "trade"),
                     Dict("init2shocks" => "default", "use_shock_groups" => "trade", "diff" => true),
                     Dict("init2shocks" => "default", "flip" => true, "type" => "yoy")],
    "i2s_sw" => [Dict("init2shocks" => "default"), Dict("init2shocks" => "capital"),
                 Dict("init2shocks" => "capital", "use_shock_groups" => "sw_groups", "diff" => true),
                 Dict("init2shocks" => "default", "flip" => true, "type" => "yoy"), Dict("init2shocks" => "default")],
    "i2s_sw_sample" => [Dict("init2shocks" => "default"), Dict("init2shocks" => "default", "realtime" => 1)],
    "i2s_sw_icd" => [nothing, Dict("init2shocks" => "default")],
)

@testset verbose = true "init2shocks parity (MATLAB Dynare 7.2)" begin
    rows = i2s_rows()
    tmp = mktempdir()
    i2s_inputs(tmp)
    @testset "$run" for run in ("i2s_ls2003", "i2s_sw", "i2s_sw_sample", "i2s_sw_icd")
        mine = [r for r in rows if r[1] == run]
        @test !any(r -> r[3] == "error", mine)
        context = i2s_dynare(tmp, run)
        sd = context.results.model_results[1].estimation.shock_decomposition
        figures = [r for r in mine if r[3] == "figure"]
        @test length(figures) == length(I2S_FIGURES[run])
        for (i, options) in enumerate(I2S_FIGURES[run])
            options === nothing && continue      # the figure of initial_condition_decomposition (../shock_decomposition)
            variables = String.(split(figures[i][7], ' '))
            z, labels = i2s_figure(context, options, variables)
            names = isempty(sd.i_var) ? sd.endogenous_names : sd.endogenous_names[sd.i_var]
            values = [r for r in mine if r[2] == string(i) && r[3] == "value"]
            @test length(values) == length(variables) * size(z, 2) == length(variables) * length(labels)
            worst = 0.0
            for (n, r) in enumerate(values)
                k = mod1(n, length(labels))
                # MATLAB's labels: those of the shocks (or groups); the last two columns are the initial values and the smoothed value
                k <= length(labels) - 2 && @test labels[k] == r[5]
                v = i2s_numbers(r, 6)
                x = z[findfirst(==(r[4]), names), k, :]
                @test length(x) == length(v)
                @test isnan.(x) == isnan.(v)      # diff: the first period
                ok = .!isnan.(v)
                length(x) == length(v) && (worst = max(worst, i2s_gap(x[ok], v[ok])))
            end
            @printf("  %-14s figure %d (%s): largest gap %.1e\n", run, i, figures[i][4], worst)
            @test worst <= I2S_TOL
            @test occursin("init2shocks", figures[i][4]) == (haskey(options, "init2shocks") && !haskey(options, "realtime"))
        end
        initval = [r for r in mine if r[3] == "initval"]
        @test !isempty(initval)
        names = isempty(sd.i_var) ? sd.endogenous_names : sd.endogenous_names[sd.i_var]
        worst = 0.0
        for r in initval
            x = sd.initval_decomposition[findfirst(==(r[4]), names), findfirst(==(r[5]), sd.endogenous_names), :]
            v = i2s_numbers(r, 6)
            @test length(x) == length(v)
            length(x) == length(v) && (worst = max(worst, i2s_gap(x, v)))
        end
        @printf("  %-14s oo_.initval_decomposition: largest gap %.1e\n", run, worst)
        @test worst <= I2S_TOL
        # the graphs with init2shocks have their own files
        graphs = readdir(joinpath(tmp, run, "graphs"))
        @test any(f -> occursin("_init2shocks_", f), graphs)
    end

    @testset "the decompositions still add up" begin
        context = i2s_dynare(tmp, "i2s_ls2003")
        z, labels = i2s_figure(context, Dict("init2shocks" => "default"), ["y_obs"])
        z0, _ = i2s_figure(context, Dict(), ["y_obs"])
        @test maximum(abs, sum(z[:, 1:(end - 1), :], dims = 2) .- z[:, end:end, :]) < 1e-10
        @test z[:, end, :] == z0[:, end, :]
        @test labels == ["e_R", "e_q + dq", "e_ys", "e_pies", "e_A + A", "Initial values", "Smoothed"]
        # the stored decomposition isn't changed
        @test context.results.model_results[1].estimation.shock_decomposition.shock_decomposition == z0
    end

    message(run) = only(r[4] for r in rows if r[1] == run && r[3] == "error")
    @testset "errors, as in MATLAB" begin
        @test occursin("exceeds array bounds", message("i2s_sw_short"))
        @test occursin("the decomposition of the initial conditions has 40 periods, the shock decomposition 60", i2s_error(tmp, "i2s_sw_short"))
        @test occursin("no_such_block", message("i2s_sw_unknown"))
        @test occursin("there is no init2shocks block named no_such_block", i2s_error(tmp, "i2s_sw_unknown"))
        @test occursin("squeezed shock decompositions are already stored in oo_", message("i2s_sw_squeezed_first"))
        @test occursin("squeezed shock decompositions are already stored in oo_", i2s_error(tmp, "i2s_sw_squeezed_first"))
    end

    @testset "squeeze after the first figure with init2shocks" begin
        # MATLAB loses the record of the variables of a figure whose command computes the decomposition of the initial
        # conditions (`out = oo_` in plot_shock_decomposition.m), so that the squeeze finds nothing; Dynare.jl keeps them
        @test only(r[4] for r in rows if r[1] == "i2s_sw_first_plot" && r[3] == "squeezed") == ""
        sd = i2s_dynare(tmp, "i2s_sw_first_plot").results.model_results[1].estimation.shock_decomposition
        @test sort(sd.endogenous_names[sd.i_var]) == ["c", "y"]
    end
end
