# Parity test: rplot, dynatype, dynasave, save_params_and_steady_state, load_params_and_steady_state,
# set_param_value, set_shock_stderr_value, dynare_version and the MATLAB commands Dynare.jl doesn't have,
# against MATLAB Dynare 7.2 (fixtures written by make_fixtures.m; README.md).
#
# Tolerance: |Julia - MATLAB| <= 1e-9 max(1, |MATLAB|); names and the text of dynatype exact.
using Dynare
using Test
using Dynare.Printf: @printf, @sprintf
import Dynare.MAT

const S2_DIR = @__DIR__
const S2_TOL = 1e-9

s2_close(j, m) = isequal(j, m) || abs(j - m) <= S2_TOL * max(1.0, abs(m))
s2_close(j::AbstractArray, m::AbstractArray) = size(j) == size(m) && all(s2_close.(j, m))
s2_num(s) = parse(Float64, s)

const S2_TMP = mktempdir()
for f in readdir(S2_DIR)
    (endswith(f, ".mod") || endswith(f, ".inc") || endswith(f, "_in.txt") || startswith(f, "julia_") ||
     f == "matlab_sw_saved.txt") && cp(joinpath(S2_DIR, f), joinpath(S2_TMP, f))
end
for f in ("sw2007_common.inc", "usmodel_data.csv")
    cp(joinpath(S2_DIR, "..", "sw2007", f), joinpath(S2_TMP, f))
end

# runs a .mod of this folder; (context, nothing) or (nothing, error message)
function s2_run(case)
    try
        ctx = redirect_stdout(devnull) do
            cd(() -> dynare(case * ".mod", "stoponerror"), S2_TMP)
        end
        return ctx, nothing
    catch e
        return nothing, sprint(showerror, e)
    end
end

s2_lines(file) = readlines(file)
# "name value" lines
s2_pairs(file) = [(String(a), s2_num(b)) for (a, b) in split.(s2_lines(file))]

# fixtures_small2_info.csv: run,call,name,value
const S2_INFO = let d = Dict{Tuple{String,Int,String}, String}()
    for l in eachline(joinpath(S2_DIR, "fixtures_small2_info.csv"))
        startswith(l, "#") && continue
        f = split(l, ','; limit = 4)
        d[(f[1], parse(Int, f[2]), f[3])] = String(f[4])
    end
    d
end
# fixtures_rplot.csv: run,call,panel,line,quantity,v1,...
const S2_PLOT = let d = Dict{Tuple{String,Int,Int,Int,String}, Vector{Float64}}()
    for l in eachline(joinpath(S2_DIR, "fixtures_rplot.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        d[(f[1], parse(Int, f[2]), parse(Int, f[3]), parse(Int, f[4]), f[5])] = s2_num.(f[6:end])
    end
    d
end

# the file that Dynare.jl wrote against MATLAB's copy matlab_<name>
function s2_compare_saved(name)
    j = s2_pairs(joinpath(S2_TMP, name))
    m = s2_pairs(joinpath(S2_DIR, "matlab_" * name))
    @test first.(j) == first.(m)
    @test length(j) == length(m) && all(s2_close.(last.(j), last.(m)))
    @printf("  %-22s %3d values, same text as MATLAB: %s\n", name, length(m),
            s2_lines(joinpath(S2_TMP, name)) == s2_lines(joinpath(S2_DIR, "matlab_" * name)))
end

function s2_compare_typed(name)
    j = s2_lines(joinpath(S2_TMP, name))
    m = s2_lines(joinpath(S2_DIR, "matlab_" * name * ".txt"))
    k = findfirst(i -> i > length(j) || j[i] != m[i], eachindex(m))
    k === nothing || @printf("  %s: line %d: Julia '%s', MATLAB '%s'\n", name, k, get(j, k, ""), m[k])
    @test j == m
end

function s2_compare_mat(name)
    j = MAT.matread(joinpath(S2_TMP, name))
    m = MAT.matread(joinpath(S2_DIR, "matlab_" * name))
    @test sort(collect(keys(j))) == sort(collect(keys(m)))
    for k in keys(m)
        @test haskey(j, k) && s2_close(j[k], m[k])
    end
end

# the figures of rplot against MATLAB's: names of the files, titles, series, limits, colors, line styles
function s2_compare_rplot(ctx, run, ncalls, extension)
    figs = ctx.workspaces[:rplot_figures]
    calls = count(k -> k[1] == run && k[3] == "file", keys(S2_INFO))
    @test calls == ncalls
    files = Dict{Int, Vector{Any}}()
    k = 0
    for call in 1:calls
        base = S2_INFO[(run, call, "file")]
        type2 = count(x -> x[1] == run && x[2] == call && startswith(x[3], "title"), keys(S2_INFO))
        # one figure per call of MATLAB's dyn_saveas (rplottype 1 gives one per variable)
        k += 1
        fig = figs[k]
        @test fig.file == base
        @test length(fig.panels) == type2
        for (j, panel) in enumerate(fig.panels)
            @test panel.title == S2_INFO[(run, call, "title$j")]
            @test length(panel.series) == parse(Int, S2_INFO[(run, call, "lines$j")])
            @test s2_close(collect(panel.xlim), S2_PLOT[(run, call, j, 0, "xlim")])
            for (l, s) in enumerate(panel.series)
                @test s2_close(s.x, S2_PLOT[(run, call, j, l, "x")])
                @test s2_close(s.y, S2_PLOT[(run, call, j, l, "y")])
                @test s.linestyle == S2_INFO[(run, call, "style$(j)_$(l)")]
                @test all(abs.(collect(s.color) .- S2_PLOT[(run, call, j, l, "color")]) .< 1e-3)
            end
        end
        @test S2_INFO[(run, call, "formats")] == (extension == "pdf" ? "pdf" : "eps")
        @test isfile(joinpath(S2_TMP, run, "graphs", base * "." * extension))
    end
    @test length(figs) == k
end

@testset "small commands 2" begin
    @testset "number formats" begin
        v = [0.0, -0.0, NaN, Inf, -Inf, 1e-300, 1e10, 123456789.0, -1.5e-7, pi * 1e20, 0.1 + 0.2, -2 / 3, 100.0,
             -100.5, 1 / 3, 12345.678901234567]
        julia = vcat([@sprintf("%15.8g", x) for x in v], [@sprintf("%.16g", x) for x in v])
        matlab = filter(l -> !startswith(l, "#"), readlines(joinpath(S2_DIR, "fixtures_format.txt")))
        @test julia == matlab
    end

    @testset "save_params_and_steady_state" begin
        for (case, files) in (("sv_save", ("sv_initval.txt", "sv_steady.txt")), ("sv_noinit", ("sv_noinit.txt",)),
                              ("ev_save", ("ev_endval.txt", "ev_steady.txt")), ("sw_save", ("sw_saved.txt",)))
            ctx, err = s2_run(case)
            @test err === nothing && ctx !== nothing
            foreach(s2_compare_saved, files)
        end
    end

    @testset "load_params_and_steady_state" begin
        for (case, files) in (("sv_load", ("sv_loaded.txt",)), ("sw_load", ("sw_loaded.txt", "sw_loaded_steady.txt")),
                              ("sv_fromjulia", ("sv_fromjulia.txt",)), ("sw_fromjulia", ("sw_fromjulia.txt",)))
            ctx, err = s2_run(case)
            @test err === nothing && ctx !== nothing
            foreach(s2_compare_saved, files)
        end
        # after an endval block: the terminal side is replaced and the perfect foresight path uses it
        ctx, err = s2_run("ev_load")
        @test err === nothing && ctx !== nothing
        s2_compare_saved("ev_loaded.txt")
        s2_compare_typed("ev_path")
        # the files that MATLAB read are those that Dynare.jl writes now
        for (julia, now) in (("julia_sv_steady.txt", "sv_steady.txt"), ("julia_sw_saved.txt", "sw_saved.txt"))
            a, b = s2_pairs(joinpath(S2_DIR, julia)), s2_pairs(joinpath(S2_TMP, now))
            @test first.(a) == first.(b)
            @test length(a) == length(b) && all(s2_close.(last.(b), last.(a)))
        end
    end

    @testset "dynatype, dynasave, rplot: perfect foresight" begin
        ctx, err = s2_run("pf")
        @test err === nothing && ctx !== nothing
        foreach(s2_compare_typed, ("pf_all", "pf_sel"))
        foreach(s2_compare_mat, ("pf_all.mat", "pf_sel.mat"))
        s2_compare_rplot(ctx, "pf", count(k -> k[1] == "pf" && k[3] == "file", keys(S2_INFO)), "png")
    end

    @testset "dynatype, dynasave, rplot: stoch_simul" begin
        ctx, err = s2_run("ss")
        @test err === nothing && ctx !== nothing
        foreach(s2_compare_typed, ("ss_all", "ss_sel"))
        s2_compare_mat("ss_sel.mat")
        s2_compare_rplot(ctx, "ss", 2, "pdf")
    end

    @testset "dynatype, dynasave, rplot: extended_path" begin
        ctx, err = s2_run("ep")
        @test err === nothing && ctx !== nothing
        foreach(s2_compare_typed, ("ep_all", "ep_sel", "ep_after_ss"))
        s2_compare_mat("ep_sel.mat")
        s2_compare_rplot(ctx, "ep", 1, "png")
    end

    @testset "no simulation" begin
        for (case, key) in (("err_dynatype", "does not contain simulated series"),
                            ("err_dynasave", "does not contain simulated series"),
                            ("err_rplot", "oo_.endo_simul is empty"))
            ctx, err = s2_run(case)
            @test ctx === nothing && occursin(key, err)
            @test haskey(S2_INFO, (case, 0, "error"))
        end
        @test occursin("does not contain simulated series", S2_INFO[("err_dynasave", 0, "error")])
        @test occursin("oo_.endo_simul is empty", S2_INFO[("err_rplot", 0, "error")])
        # periods <= drop: MATLAB simulates nothing and dynatype stops; Dynare.jl keeps its simulation
        # (PORTING_STATUS.md, stoch_simul)
        @test haskey(S2_INFO, ("ss_short", 0, "error"))
        ctx, err = s2_run("ss_short")
        @test err === nothing && ctx !== nothing
        @test length(readlines(joinpath(S2_TMP, "short"))) == 31
    end

    @testset "set_param_value, set_shock_stderr_value" begin
        ctx, err = s2_run("acc")
        @test err === nothing && ctx !== nothing
        s2_compare_saved("acc.txt")
        n = length(ctx.models[1].Sigma_e)
        @test s2_close(vec(ctx.models[1].Sigma_e), S2_PLOT[("acc", 0, 0, 0, "Sigma_e")])
        @test s2_close(vec(ctx.results.model_results[1].stoch_simul.theoretical_moments.var),
                       S2_PLOT[("acc", 0, 0, 0, "var")])
        for (case, key) in (("acc_err", "Parameter name nope doesn't exist"),
                            ("acc_err2", "Shock name nope doesn't exist"))
            ctx, err = s2_run(case)
            @test ctx === nothing && occursin(key, err)
            @test occursin(key, S2_INFO[(case, 0, "error")])
        end
    end

    @testset "native MATLAB commands" begin
        mod(line) = "var y; varexo e; parameters rho; rho = 0.5;\nmodel; y = rho*y(-1) + e; end;\n" * line * "\n"
        write(joinpath(S2_TMP, "version.mod"), mod("small2_version = dynare_version;\nset_dynare_threads('k_order_perturbation', 2);"))
        ctx, err = s2_run("version")
        @test err === nothing && ctx !== nothing
        @test Dynare.small2_version == Dynare.dynare_version() == S2_INFO[("all", 0, "dynare_version")]
        for (k, line) in enumerate(("print_bytecode_dynamic_model;", "print_bytecode_static_model();", "search y;",
                                    "prior moments(distribution);", "internals --info dynare;",
                                    "internals('--info', 'dynare');", "dplot y;", "clean_current_folder;",
                                    "send_irfs_to_workspace;", "send_endogenous_variables_to_workspace;",
                                    "send_exogenous_variables_to_workspace;", "x0 = get_param_by_name('rho');",
                                    "set_shock_skew_value('e', 0.1);", "pac.initialize('pac');"))
            write(joinpath(S2_TMP, "native$k.mod"), mod(line))
            ctx, err = s2_run("native$k")
            @test ctx === nothing && occursin("is a MATLAB command of Dynare that Dynare.jl doesn't have", err) &&
                  !occursin("UndefVarError", err)
        end
        for (line, key) in (("set_dynare_threads(2, 'x');", "First argument has to be a string"),
                            ("set_dynare_threads('pardiso', 1.5);", "Second argument has to be an integer"))
            write(joinpath(S2_TMP, "threads.mod"), mod(line))
            ctx, err = s2_run("threads")
            @test ctx === nothing && occursin(key, err)
        end
        # lines that are not MATLAB commands are left to the other branches
        for line in ("prior = 2;", "x = 2*y;", "searching(1);", "options_.noprint = true;")
            @test !Dynare.is_matlab_command_line(line)
        end
    end
end
