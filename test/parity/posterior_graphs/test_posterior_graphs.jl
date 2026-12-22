# Parity test of the graphs of the estimation command against MATLAB Dynare 7.2 (README.md here):
# the numbers behind each curve (prior densities, oo_.posterior_density and oo_.prior_density, the
# bandwidths and kernels, the series of the smoother graphs, trace plots and autocorrelations) on
# Smets and Wouters (2007) with MATLAB's own MCMC draws (load_mh_file) and on a variant with the other
# prior shapes; and which graph files the options nograph, nodisplay, posterior_nograph, plot_priors
# and graph_format leave, as in MATLAB.
using Dynare
using Test
using Dynare.Printf: @printf

const PG_DIR = @__DIR__
const PG_TOL = 1e-9        # |Julia - MATLAB| <= PG_TOL * max(1, |MATLAB|)

pg_num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)

# <case>.csv (rows 'quantity,values...'; 'names', 'plot_names' and '<x>_type_<k>': strings;
# 'array,<name>,<offset>,<rows>,<cols>': an array of <case>.f64, float64 little endian, column-major)
function pg_fixture(case)
    raw = read(joinpath(PG_DIR, "$case.f64"))
    v = ltoh.(collect(reinterpret(Float64, raw)))
    scalars = Dict{String, Vector{Float64}}()
    text = Dict{String, Vector{String}}()
    arrays = Dict{String, Matrix{Float64}}()
    for l in eachline(joinpath(PG_DIR, "$case.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        if f[1] == "array"
            off, r, c = parse.(Int, f[end-2:end])
            arrays[join(f[2:end-3], ',')] = reshape(v[off+1:off+r*c], r, c)
        elseif f[1] in ("names", "plot_names") || occursin("_type_", f[1])
            text[f[1]] = String.(f[2:end])
        else
            scalars[f[1]] = pg_num.(f[2:end])
        end
    end
    return (scalars = scalars, text = text, arrays = arrays)
end
pg_scalar(fx, q) = only(fx.scalars[q])

# the gap of Julia's numbers to MATLAB's, relative to max(1, |MATLAB|); NaN where MATLAB has NaN
pg_gap(j::Real, m::Real) = (isnan(j) && isnan(m)) || j == m ? 0.0 : abs(j - m) / max(1.0, abs(m))
pg_gap(j::AbstractArray, m::AbstractArray) = size(j) == size(m) ? maximum(pg_gap.(j, m); init = 0.0) : Inf

# files.csv: the graph files of each MATLAB run, in Dynare.jl's names (<model>_<Name><k>.<format> ->
# <Name>_<k>.<ext>, eps and fig -> png), and the flags 'has_prior_density=', 'has_posterior_density='
function pg_matlab_files()
    files = Dict{String, Set{String}}()
    flags = Dict{String, Dict{String, Bool}}()
    for l in eachline(joinpath(PG_DIR, "files.csv"))
        (startswith(l, "#") || l == "variant,file") && continue
        variant, f = split(l, ','; limit = 2)
        if occursin('=', f)
            k, v = split(f, '=')
            get!(flags, variant, Dict{String, Bool}())[k] = v == "1"
            continue
        end
        m = match(r"^(.*)\.(eps|pdf|fig)$", f)
        base, ext = m.captures[1], m.captures[2] == "pdf" ? "pdf" : "png"
        m = match(r"^pg_(?:sw|priors)_([A-Za-z]+)(\d+)$", base)
        name = m === nothing ? base : "$(m.captures[1])_$(m.captures[2])"
        push!(get!(files, variant, Set{String}()), "$name.$ext")
    end
    return files, flags
end

pg_graph_files(tmp, model) = (d = joinpath(tmp, model, "graphs"); isdir(d) ? Set(readdir(d)) : Set{String}())
pg_clean_graphs(tmp, model) = rm(joinpath(tmp, model, "graphs"); recursive = true, force = true)

function pg_setup(tmp)
    for (dir, file) in (("sw2007", "sw2007_common.inc"), ("sw2007", "usmodel_data.csv"), ("mode_file", "sw_newrat_mode.mat"),
                        ("priors_shocks", "ps_model.inc"), ("posterior_graphs", "pg_priors_mode.mat"),
                        ("posterior_graphs", "pg_sw.mod"), ("posterior_graphs", "pg_priors.mod"))
        cp(joinpath(PG_DIR, "..", dir, file), joinpath(tmp, file); force = true)
    end
    mdir = joinpath(tmp, "pg_sw", "metropolis")
    mkpath(mdir)
    for f in readdir(joinpath(PG_DIR, "metropolis_pg_sw"))
        cp(joinpath(PG_DIR, "metropolis_pg_sw", f), joinpath(mdir, f); force = true)
    end
end

# pg_sw.mod with MATLAB's draws loaded (load_mh_file, mh_replic = 0) and the options `extra`, then
# `lines` after the estimation command
function pg_run_sw(tmp, extra = ""; lines = "")
    text = read(joinpath(PG_DIR, "pg_sw.mod"), String)
    opts = isempty(extra) ? "mh_replic=0, load_mh_file," : "mh_replic=0, load_mh_file, $extra,"
    new = replace(text, "mh_replic=500," => opts)
    @assert new != text
    write(joinpath(tmp, "pg_sw.mod"), new * lines)
    return cd(() -> dynare(joinpath(tmp, "pg_sw.mod"), "stoponerror"), tmp)
end

@testset "posterior graphs (MATLAB Dynare 7.2)" begin
D = Dynare
tmp = mktempdir()
pg_setup(tmp)
mfiles, mflags = pg_matlab_files()
fx = pg_fixture("pg_sw")

# the default run: MATLAB's draws, default graph options
pg_clean_graphs(tmp, "pg_sw")
ctx = pg_run_sw(tmp)
ep = ctx.work.estimated_parameters
npar = length(ep)
perm = D.matlab_parameter_order(ep)          # MATLAB's i-th parameter is Dynare.jl's perm[i]
@test npar == Int(pg_scalar(fx, "npar"))
@test [D.matlab_plot_name(ep, perm[i]) for i in 1:npar] == fx.text["plot_names"]

@testset "pltorg" begin
    P = fx.arrays["pltorg"]
    @test all(collect(D.matlab_pltorg(n)) == P[n, :] for n in 1:30)
end

@testset "prior densities (draw_prior_density, plot_priors)" begin
    gaps = [pg_gap(hcat(D.draw_prior_density(ep, perm[i])...), fx.arrays["prior_grid_$i"]) for i in 1:npar]
    @test maximum(gaps) <= PG_TOL
    pr = D.prior_density_results(ctx)
    @test pr isa D.PriorDensityResults
    @test maximum(pg_gap(hcat(pr.x[perm[i]], pr.density[perm[i]]), fx.arrays["prior_grid_$i"]) for i in 1:npar) <= PG_TOL
    @printf("  SW2007 prior grids: largest gap %.1e\n", maximum(gaps))
end

@testset "posterior densities (oo_.posterior_density, oo_.prior_density)" begin
    r = D.posterior_density_results(ctx)
    @test r isa D.PosteriorDensityResults
    g_post = maximum(pg_gap(r.posterior_density[perm[i]], fx.arrays["posterior_density_$i"]) for i in 1:npar)
    g_bw = pg_gap(r.bandwidth[perm], vec(fx.arrays["bandwidth"]))
    g_prior = maximum(pg_gap(r.prior_density[perm[i]], fx.arrays["prior_density_oo_$i"]) for i in 1:npar)
    g_mode = pg_gap(r.posterior_mode[perm], vec(fx.arrays["posterior_mode"]))
    @test g_post <= PG_TOL
    @test g_bw <= PG_TOL
    @test g_prior <= PG_TOL
    @test g_mode <= PG_TOL
    @printf("  SW2007 posterior densities %.1e, bandwidths %.1e, prior densities %.1e, mode %.1e\n",
            g_post, g_bw, g_prior, g_mode)
    # the kernels and bandwidth rules on the kept draws of MATLAB's first parameter
    chains = ctx.results.model_results[1].estimation.mh_chains
    first = D.mh_first_draw(size(chains.draws, 1), pg_scalar(fx, "mh_drop"))
    xx = sort(reduce(vcat, [chains.draws[first:end, perm[1], b] for b in 1:size(chains.draws, 3)]))
    n = length(xx)
    gaps = Float64[]
    ncomplex = 0
    for k in ("gaussian", "uniform", "triangle", "epanechnikov", "quartic", "triweight", "cosinus"), b in (0, 1)
        haskey(fx.scalars, "kde_h_$(k)_$(b)") || continue
        hm = fx.scalars["kde_h_$(k)_$(b)"]      # real and imaginary parts
        if hm[2] != 0
            # MATLAB's plug-in bandwidth is complex here (DYNARE_BUGS.md #795): Dynare.jl raises an error
            @test_throws ErrorException D.mh_optimal_bandwidth(xx, n, -b, k)
            ncomplex += 1
            continue
        end
        h = D.mh_optimal_bandwidth(xx, n, -b, k)
        x, f = D.kernel_density_estimate(xx, 512, n, h, k)
        push!(gaps, pg_gap(h, hm[1]), pg_gap(hcat(x, f), fx.arrays["kde_$(k)_$(b)"]))
    end
    @test ncomplex + length(gaps) ÷ 2 == 10 && maximum(gaps) <= PG_TOL
    @printf("  kernels and bandwidths: largest gap %.1e\n", maximum(gaps))
    @test pg_scalar(fx, "kde_error_uniform_1") == 1 && pg_scalar(fx, "kde_error_gaussian_2") == 1
    @test_throws ErrorException D.mh_optimal_bandwidth(xx, n, -1, "uniform")
    @test_throws ErrorException D.mh_optimal_bandwidth(xx, n, -2, "gaussian")
end

@testset "smoother graphs" begin
    g = D.smoother_graph_results(ctx)
    @test g isa D.SmootherGraphResults
    gaps = [pg_gap(permutedims(g.smoothed_observed), fx.arrays["smoother_yf"]),
            pg_gap(g.observed, fx.arrays["smoother_rawdata"]), pg_gap(g.shocks, fx.arrays["smoother_shocks"])]
    @test maximum(gaps) <= PG_TOL
    @test g.measurement_errors === nothing && !haskey(fx.arrays, "smoother_me")
    @printf("  SW2007 smoother graphs: yf %.1e, rawdata %.1e, shocks %.1e\n", gaps...)
end

@testset "files of the default run" begin
    @test pg_graph_files(tmp, "pg_sw") == mfiles["default"]
end

@testset "trace plots and autocorrelations" begin
    # the calls of make_fixtures.m, through the .mod file's MATLAB statements and the Julia functions
    D.trace_plot("PosteriorDensity", 1; context = ctx)
    D.graph_native_statement!(ctx, "trace_plot(options_,M_,estim_params_,'DeepParameter',2,'crpi');")
    D.trace_plot("StructuralShock", 1, "ea"; context = ctx)
    D.graph_native_statement!(ctx, "trace_plot(options_, M_, estim_params_, 'DeepParameter', [1 2], 'csigma');")
    D.trace_plot("PosteriorDensity", [1, 2]; context = ctx)
    D.trace_plot("DeepParameter", 1, "cfc"; context = ctx, moving_average = 50)
    D.graph_native_statement!(ctx, "mh_autocorrelation_function(options_,M_,estim_params_,'DeepParameter',1,'crpi');")
    D.mh_autocorrelation_function("StructuralShock", 2, "em"; context = ctx)
    @test pg_scalar(fx, "acf_posterior_density_error") == 1
    @test_throws ErrorException D.mh_autocorrelation_function("PosteriorDensity", 1; context = ctx)
    @test D.mh_autocorrelation_function("PosteriorDensity", 1, "crpi"; context = ctx) === nothing
    tr = D.trace_plot_results(ctx)
    @test length(tr) == Int(pg_scalar(fx, "trace_count"))
    gaps = Float64[]
    for (k, t) in enumerate(tr)
        @test t.type == only(fx.text["trace_type_$k"])
        @test t.chains == Int.(fx.scalars["trace_blck_$k"])
        col = Int(pg_scalar(fx, "trace_column_$k"))
        @test t.column == (col == 0 ? 0 : perm[col])
        push!(gaps, pg_gap(t.draws, fx.arrays["trace_draws_$k"]))
        if haskey(fx.arrays, "trace_ma_$k")
            @test t.window == Int(pg_scalar(fx, "trace_window_$k"))
            push!(gaps, pg_gap(t.moving_average, vec(fx.arrays["trace_ma_$k"])))
        else
            @test t.moving_average === nothing
        end
    end
    @test maximum(gaps) <= PG_TOL
    ac = D.mh_autocorrelation_results(ctx)
    @test length(ac) == Int(pg_scalar(fx, "acf_count"))
    agaps = Float64[]
    for (k, a) in enumerate(ac)
        @test a.type == only(fx.text["acf_type_$k"]) && a.chains == Int.(fx.scalars["acf_blck_$k"])
        @test a.column == perm[Int(pg_scalar(fx, "acf_column_$k"))]
        push!(agaps, pg_gap(a.autocorrelation, vec(fx.arrays["acf_$k"])))
    end
    @test maximum(agaps) <= PG_TOL
    @printf("  trace plots: largest gap %.1e; autocorrelations %.1e\n", maximum(gaps), maximum(agaps))
    @test pg_graph_files(tmp, "pg_sw") == mfiles["trace"]
    # generate_trace_plots, as a MATLAB statement of the .mod file
    for (variant, arg) in (("generate_trace_plots_1", "1"), ("generate_trace_plots_12", "[1 2]"))
        pg_clean_graphs(tmp, "pg_sw")
        D.graph_native_statement!(ctx, "generate_trace_plots($arg);")
        @test pg_graph_files(tmp, "pg_sw") == mfiles[variant]
    end
    @test_throws ErrorException D.generate_trace_plots(3; context = ctx)
end

@testset "graph options: the files left, as MATLAB" begin
    for (variant, extra) in (("nograph", "nograph"), ("nodisplay", "nodisplay"), ("posterior_nograph", "posterior_nograph"),
                             ("plot_priors_0", "plot_priors=0"), ("graph_format_pdf", "graph_format=pdf"),
                             ("graph_format_eps_pdf", "graph_format=(eps,pdf)"), ("graph_format_none", "graph_format=none"))
        pg_clean_graphs(tmp, "pg_sw")
        c = pg_run_sw(tmp, extra)
        @test pg_graph_files(tmp, "pg_sw") == get(mfiles, variant, Set{String}())
        r = D.posterior_density_results(c)
        @test (r !== nothing) == mflags[variant]["has_posterior_density"]
        @test (r.prior_density !== nothing) == mflags[variant]["has_prior_density"]
        variant == "nodisplay" && @test !D.GRAPH_DISPLAY[]
    end
    # the .mod file's MATLAB statements after the estimation command (trace plots: nograph doesn't apply)
    pg_clean_graphs(tmp, "pg_sw")
    pg_run_sw(tmp, "nograph"; lines = "\noptions_.trace_plot_ma = 50;\ntrace_plot(options_,M_,estim_params_,'DeepParameter',1,'cfc');\n")
    @test pg_graph_files(tmp, "pg_sw") == Set(["TracePlot_cfc_blck_1.png"])
end

@testset "the other prior shapes; measurement errors (pg_priors)" begin
    fp = pg_fixture("pg_priors")
    pg_clean_graphs(tmp, "pg_priors")
    c = cd(() -> dynare(joinpath(tmp, "pg_priors.mod"), "stoponerror"), tmp)
    ep2 = c.work.estimated_parameters
    n2 = length(ep2)
    perm2 = D.matlab_parameter_order(ep2)
    @test n2 == Int(pg_scalar(fp, "npar"))
    @test [D.matlab_plot_name(ep2, perm2[i]) for i in 1:n2] == fp.text["plot_names"]
    # MATLAB's hyperparameters recovered from Dynare.jl's priors
    hp = [D.prior_hyperparameters(ep2, perm2[i]) for i in 1:n2]
    @test [h[1] for h in hp] == Int.(fp.scalars["pshape"])
    @test maximum(pg_gap([h[q] for h in hp], fp.scalars[name]) for (q, name) in ((2, "p3"), (4, "p6"), (5, "p7"))) <= PG_TOL
    gaps = [pg_gap(hcat(D.draw_prior_density(ep2, perm2[i])...), fp.arrays["prior_grid_$i"]) for i in 1:n2]
    for i in 1:n2
        gaps[i] <= PG_TOL || @printf("  prior grid of %s (shape %d): gap %.1e\n", fp.text["plot_names"][i], hp[i][1], gaps[i])
    end
    @test maximum(gaps) <= PG_TOL
    @test any(isnan, fp.arrays["prior_grid_$(findfirst(==("constebeta"), fp.text["plot_names"]))"][:, 2])
    g = D.smoother_graph_results(c)
    sgaps = [pg_gap(permutedims(g.smoothed_observed), fp.arrays["smoother_yf"]),
             pg_gap(g.observed, fp.arrays["smoother_rawdata"]), pg_gap(g.shocks, fp.arrays["smoother_shocks"]),
             pg_gap(g.measurement_errors, fp.arrays["smoother_me"])]
    @test maximum(sgaps) <= PG_TOL
    @test g.measurement_errors_plotted == Int.(vec(fp.arrays["smoother_me_index"]))
    @test pg_graph_files(tmp, "pg_priors") == mfiles["pg_priors"]
    @printf("  pg_priors: prior grids %.1e; smoother graphs %.1e\n", maximum(gaps), maximum(sgaps))
end
end
