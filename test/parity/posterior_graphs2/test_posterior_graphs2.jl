# Parity test of the graphs of the posterior IRFs (bayesian_irf), of the smoother and forecasts after an MCMC
# (pm3.m), of the forecasts (forecast command, forecast option of estimation) and of calib_smoother against
# MATLAB Dynare 7.2 (README.md here): every array drawn (MATLAB's XData and YData, read from the figures as
# dyn_saveas saved them), the panels, titles, styles and the limits MATLAB sets, and the graph files written
# under the graph options. The posterior figures are compared on MATLAB's own draws and random numbers
# (its chains loaded with load_mh_file, its sub-draws and forecast shocks replayed, as
# ../mcmc_options/test_mcmc_options_sw2007.jl); the file lists through the .mod files.
using Dynare
using Test
using Dynare.Printf: @printf

const PG2_DIR = @__DIR__
const PG2_TOL = 1e-9        # |Julia - MATLAB| <= PG2_TOL * max(1, |MATLAB|)

pg2_num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)

# <case>.csv and <case>.f64 (see make_fixtures.m): scalars, names, varlist, arrays and the figures MATLAB saved
function pg2_fixture(case)
    raw = read(joinpath(PG2_DIR, "$case.f64"))
    v = ltoh.(collect(reinterpret(Float64, raw)))
    scalars = Dict{String, Vector{Float64}}()
    text = Dict{String, Vector{String}}()
    arrays = Dict{String, Matrix{Float64}}()
    figs = Dict{Int, Any}[]
    for l in eachline(joinpath(PG2_DIR, "$case.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        if f[1] == "array"
            off, r, c = parse.(Int, f[end-2:end])
            arrays[join(f[2:end-3], ',')] = reshape(v[off+1:off+r*c], r, c)
        elseif f[1] in ("names", "varlist")
            text[f[1]] = String.(f[2:end])
        elseif f[1] == "fig"
            push!(figs, Dict(0 => (folder = String(f[3]), file = String(f[4]), name = join(f[5:end], ','))))
        elseif f[1] == "formats"
            figs[parse(Int, f[2])][-1] = String.(f[3:end])
        elseif f[1] == "nodisplay" && length(f) == 3
            figs[parse(Int, f[2])][-2] = f[3] == "1"
        elseif f[1] == "axes"
            a = parse(Int, f[3])
            figs[parse(Int, f[2])][a] = Dict{Symbol, Any}(:grid => pg2_num.(f[4:6]), :title => join(f[7:end], ','),
                                                          :objs => Any[])
        elseif f[1] == "lim"
            ax = figs[parse(Int, f[2])][parse(Int, f[3])]
            x = pg2_num.(f[4:9])
            ax[:xlim], ax[:ylim], ax[:xauto], ax[:yauto] = (x[1], x[2]), (x[3], x[4]), x[5] == 1, x[6] == 1
        elseif f[1] == "obj"
            ax = figs[parse(Int, f[2])][parse(Int, f[3])]
            push!(ax[:objs], (key = "xy_$(f[2])_$(f[3])_$(f[4])", type = String(f[5]), style = String(f[6]),
                              color = Tuple(pg2_num.(f[7:9])), width = pg2_num(f[10]), base = pg2_num(f[11]),
                              n = parse(Int, f[12]), seq = f[13] == "1"))
        else
            scalars[f[1]] = pg2_num.(f[2:end])
        end
    end
    # each figure: its axes in order, and the objects' data
    out = []
    for d in figs
        axes = [d[a] for a in sort([k for k in keys(d) if k > 0])]
        for ax in axes
            # the data ([XData YData]; XData = 1:n when MATLAB stored YData only), nothing when not stored
            ax[:objs] = [(o..., xy = !haskey(arrays, o.key) ? nothing :
                                     o.seq ? hcat(1.0:o.n, vec(arrays[o.key])) : arrays[o.key]) for o in ax[:objs]]
        end
        push!(out, (folder = d[0].folder, file = d[0].file, name = d[0].name, formats = get(d, -1, String[]),
                    nodisplay = get(d, -2, false), axes = axes))
    end
    return (scalars = scalars, text = text, arrays = arrays, figs = out)
end
pg2_scalar(fx, q) = (v = fx.scalars[q]; isempty(v) ? NaN : only(v))

pg2_gap(j::Real, m::Real) = (isnan(j) && isnan(m)) || j == m ? 0.0 : abs(j - m) / max(1.0, abs(m))
pg2_gap(j::AbstractArray, m::AbstractArray) = size(j) == size(m) ? maximum(pg2_gap.(j, m); init = 0.0) : Inf

# Julia's figures (Dynare.GraphFigure) against MATLAB's (the figures of `mfigs`, in order): figure names, file
# names (MATLAB's in Dynare.jl's record), grids, panel positions and titles, objects (type, colour, line style,
# width, BaseValue) exactly; data and the limits MATLAB sets (automatic limits: none in Julia) within PG2_TOL.
# Returns the largest gap of the numbers.
function pg2_compare(jfigs, mfigs, model; label = "")
    gap = 0.0
    @test length(jfigs) == length(mfigs)
    length(jfigs) == length(mfigs) || (println("  $label: $(length(jfigs)) figures, MATLAB $(length(mfigs))"); return Inf)
    for (jf, mf) in zip(jfigs, mfigs)
        ok = jf.name == mf.name && replace(jf.matlab_file, "<model>" => model) == "$(mf.folder)/$(mf.file)"
        ok || println("  $label: figure $(jf.name) / $(jf.matlab_file), MATLAB $(mf.name) / $(mf.folder)/$(mf.file)")
        @test ok
        @test length(jf.panels) == length(mf.axes)
        length(jf.panels) == length(mf.axes) || continue
        for (p, ax) in zip(jf.panels, mf.axes)
            @test [jf.nr, jf.nc, p.position] == ax[:grid]
            @test p.title == ax[:title]
            @test length(p.series) == length(ax[:objs])
            length(p.series) == length(ax[:objs]) || continue
            for (s, o) in zip(p.series, ax[:objs])
                same = String(s.kind) == o.type && s.color == o.color && s.linestyle == o.style && s.width == o.width
                same || println("  $label: $(jf.file) $(p.title): $(s.kind) $(s.color) $(s.linestyle) $(s.width), MATLAB $o")
                @test same
                s.kind == :area && (gap = max(gap, pg2_gap(s.base, o.base)))
                @test o.xy !== nothing
                o.xy === nothing || (gap = max(gap, pg2_gap(hcat(s.x, s.y), o.xy)))
            end
            @test (p.xlim === nothing) == ax[:xauto]
            p.xlim === nothing || (gap = max(gap, pg2_gap(collect(p.xlim), collect(ax[:xlim]))))
            # MATLAB's axis tight (the posterior IRFs) leaves YLimMode 'auto' (its YLimitMethod is 'tight'): the
            # limits Julia sets are compared with MATLAB's values; where Julia sets none, MATLAB's are automatic
            p.ylim === nothing && @test ax[:yauto]
            p.ylim === nothing || (gap = max(gap, pg2_gap(collect(p.ylim), collect(ax[:ylim]))))
        end
    end
    @printf("  %-34s %3d figures, largest gap %.1e\n", label, length(jfigs), gap)
    @test gap <= PG2_TOL
    return gap
end

# files.csv: the graph files of each MATLAB run, in Dynare.jl's names (all in <model>/graphs; <model>_ dropped;
# Name<k> -> Name_<k> for the numbered figures; eps and fig -> png)
function pg2_matlab_files()
    files = Dict{String, Set{String}}()
    for l in eachline(joinpath(PG2_DIR, "files.csv"))
        (startswith(l, "#") || l == "case,folder,file") && continue
        case, folder, f = split(l, ','; limit = 3)
        model = case in ("pg2_irf",) || startswith(case, "pg2_v_") ? "pg2_sw" : case
        m = match(r"^(.*)\.(eps|pdf|fig)$", f)
        base, ext = m.captures[1], m.captures[2] == "pdf" ? "pdf" : "png"
        base = replace(base, Regex("^$(model)_") => "")
        n = match(r"^(PriorsAndPosteriors|Priors|SmoothedShocks|SmoothedObservationErrors|HistoricalAndSmoothedVariables|forcst_ME|forcst)([0-9]+)$", base)
        n === nothing || (base = "$(n.captures[1])_$(n.captures[2])")
        push!(get!(files, String(case), Set{String}()), "$base.$ext")
    end
    return files
end

pg2_graph_files(tmp, model) = (d = joinpath(tmp, model, "graphs"); isdir(d) ? Set(readdir(d)) : Set{String}())
pg2_clean(tmp, model) = rm(joinpath(tmp, model, "graphs"); recursive = true, force = true)

function pg2_setup(tmp)
    for (dir, file) in (("sw2007", "sw2007_common.inc"), ("sw2007", "usmodel_data.csv"), ("mode_file", "sw_newrat_mode.mat"),
                        ("forecast", "fs2000_common.inc"))
        cp(joinpath(PG2_DIR, "..", dir, file), joinpath(tmp, file); force = true)
    end
    for f in readdir(PG2_DIR)
        startswith(f, "pg2_") && endswith(f, ".mod") && cp(joinpath(PG2_DIR, f), joinpath(tmp, f); force = true)
    end
    mdir = joinpath(tmp, "pg2_sw", "metropolis")
    mkpath(mdir)
    for f in readdir(joinpath(PG2_DIR, "metropolis_pg2_sw"))
        cp(joinpath(PG2_DIR, "metropolis_pg2_sw", f), joinpath(mdir, f); force = true)
    end
end

const PG2_EST = "mh_replic=60, mh_nblocks=2, mh_jscale=0.3, nodiagnostic, plot_priors=0, sub_draws=25, mh_conf_sig=0.8, bayesian_irf, irf=6, smoother, filtered_vars, forecast=4"

# pg2_sw.mod with MATLAB's draws loaded and the options `opts` instead of the MCMC's (with `stoch_simul`, after
# stoch_simul(nograph))
function pg2_run_sw(tmp, opts; stoch_simul = false)
    text = read(joinpath(PG2_DIR, "pg2_sw.mod"), String)
    new = replace(text, PG2_EST => "mh_replic=0, load_mh_file, mh_nblocks=2, nodiagnostic, plot_priors=0, " * opts)
    @assert new != text
    stoch_simul && (new = replace(new, "estimation(" => "stoch_simul(order=1, irf=0, noprint, nograph);\nestimation("))
    write(joinpath(tmp, "pg2_sw.mod"), new)
    pg2_clean(tmp, "pg2_sw")
    return cd(() -> dynare(joinpath(tmp, "pg2_sw.mod"), "stoponerror"), tmp)
end
pg2_run(tmp, model) = (pg2_clean(tmp, model); cd(() -> dynare(joinpath(tmp, "$model.mod"), "stoponerror"), tmp))

# context.work.likelihood with another riccati_tol (LikelihoodOptions is immutable)
function pg2_set_riccati_tol!(context, tol)
    lo = context.work.likelihood
    context.work.likelihood = Dynare.LikelihoodOptions(; (f => getfield(lo, f) for f in fieldnames(typeof(lo)))..., riccati_tol = tol)
    return context
end

# MATLAB's uniforms of get_posterior_subsample's call `call`, as a function returning them in order
function pg2_uniforms(fx, call)
    u = Float64[]
    for r in eachrow(fx.arrays["subsample"])
        Int(r[1]) == call && append!(u, r[3:4])
    end
    k = Ref(0)
    return (() -> (k[] += 1; u[k[]])), length(u) ÷ 2
end
pg2_subdraws(fx, call) = (S = fx.arrays["subdraws"]; S[Int.(S[:, 1]) .== call, 2:end])

@testset "posterior IRF, posterior smoother, forecast and calib_smoother graphs (MATLAB Dynare 7.2)" begin
D = Dynare
tmp = mktempdir()
pg2_setup(tmp)
mfiles = pg2_matlab_files()
fx = pg2_fixture("pg2_sw")
varlist = fx.text["varlist"]

# the context of the replays: MATLAB's chains (load_mh_file), no posterior analysis
ctx = pg2_run_sw(tmp, "nograph")
pg2_set_riccati_tol!(ctx, pg2_scalar(fx, "riccati_tol"))
ep = ctx.work.estimated_parameters
npar = length(ep)
perm = D.matlab_parameter_order(ep)          # MATLAB's i-th parameter is Dynare.jl's perm[i]
iperm = invperm(perm)
@test [replace(D.matlab_plot_name(ep, perm[i]), r"^SE_" => "stderr ") for i in 1:npar] == fx.text["names"]   # bayestopt_.name
varobs = ctx.work.observed_variables
observations = D.get_transposed_data!(ctx, joinpath(tmp, "usmodel_data.csv"), D.EstimationOptions().data, varobs,
                                      D.Undated(typemin(Int)), D.Undated(typemin(Int)), 100)
chains = ctx.results.model_results[1].estimation.mh_chains
replic, _, nblck = size(chains.draws)
exo = String.(D.get_exogenous(ctx.symboltable))
mh(fx) = D.MHOptions(replic = replic, nblck = nblck, drop = pg2_scalar(fx, "mh_drop"), conf_sig = pg2_scalar(fx, "mh_conf_sig"),
                     max_number_of_bytes = pg2_scalar(fx, "MaxNumberOfBytes"))
graphs(f, folder, prefix) = [m for m in f.figs if m.folder == folder && startswith(m.file, prefix)]

@testset "posterior IRFs (PosteriorIRF_core2.m)" begin
    for (case, opt) in (("pg2_sw", (irf = 6, irf_shocks = String[], relative_irf = false)),
                        ("pg2_irf", (irf = 5, irf_shocks = ["ea", "em"], relative_irf = true)))
        f = pg2_fixture(case)
        @test f.text["varlist"] == varlist
        o = mh(f)
        B = Int(pg2_scalar(f, "sub_draws"))
        uniform, nu = pg2_uniforms(f, 1)
        @test nu == B
        draws, = D.posterior_subsample(chains, o.drop, B; uniform = uniform, max_nruns = D.mh_max_nruns(npar, o))
        @test draws == pg2_subdraws(f, 1)[:, iperm]
        r = D.posterior_irf(ctx, draws, observations, varobs; variables = varlist, irf = opt.irf, irf_shocks = opt.irf_shocks,
                            relative_irf = opt.relative_irf, conf_sig = o.conf_sig, display = false)
        @test Bool(pg2_scalar(f, "relative_irf")) == opt.relative_irf && Int(pg2_scalar(f, "irf")) == opt.irf
        jfigs = D.posterior_irf_figures(r, exo; threshold = pg2_scalar(f, "irf_plot_threshold"), relative_irf = opt.relative_irf)
        pg2_compare(jfigs, graphs(f, "Output", "pg2_sw_Bayesian_IRF_"), "pg2_sw"; label = "$case Bayesian_IRF")
    end
end

@testset "smoother, filtered variables and forecasts after the MCMC (pm3.m)" begin
    o = mh(fx)
    B = Int(pg2_scalar(fx, "sub_draws"))
    uniform, nu = pg2_uniforms(fx, 2)
    @test nu == B
    draws = D.posterior_statistics_draws(chains, o.drop, B; uniform = uniform, max_nruns = D.mh_max_nruns(npar, o))
    @test draws == fx.arrays["ppsdraws"][:, iperm]
    horizon = Int(pg2_scalar(fx, "forecast"))
    fcn = fx.arrays["fcnormals"]
    nxs = size(fcn, 2) ÷ horizon
    ps = D.posterior_smoother(ctx, draws, observations, varobs; filter_step_ahead = [1], conf_sig = o.conf_sig, display = false,
                              forecast = horizon, forecast_draws = [reshape(r, nxs, horizon) for r in eachrow(fcn)])
    jfigs = D.posterior_smoother_figures(ps, varlist, String.(varobs))
    mfigs = [m for m in fx.figs if m.folder == "graphs" && !startswith(m.file, "pg2_sw_PriorsAndPosteriors")]
    pg2_compare(jfigs, mfigs, "pg2_sw"; label = "pg2_sw pm3")
end

@testset "graph files of the estimation command" begin
    # Dynare.jl's own random sub-draws (the files don't depend on them: the panels left out by the default
    # irf_plot_threshold are responses that are zero at every draw)
    for (case, opts) in (("pg2_sw", "sub_draws=10, mh_conf_sig=0.8, bayesian_irf, irf=6, smoother, filtered_vars, forecast=4"),
                         ("pg2_v_nograph", "sub_draws=10, bayesian_irf, irf=6, smoother, filtered_vars, forecast=4, nograph"),
                         ("pg2_v_posterior_nograph", "sub_draws=10, bayesian_irf, irf=6, smoother, filtered_vars, forecast=4, posterior_nograph"),
                         ("pg2_v_posterior_graph", "sub_draws=10, bayesian_irf, irf=6, smoother, filtered_vars, forecast=4, posterior_graph"),
                         ("pg2_v_nodisplay", "sub_draws=10, bayesian_irf, irf=6, smoother, filtered_vars, forecast=4, nodisplay"),
                         ("pg2_v_pdf", "sub_draws=10, bayesian_irf, irf=6, smoother, filtered_vars, forecast=4, graph_format=pdf"),
                         # after stoch_simul(nograph): MATLAB's options_.nograph persists, no file
                         ("pg2_v_ss_nograph", "sub_draws=10, bayesian_irf, irf=6, smoother, filtered_vars, forecast=4"))
        c = pg2_run_sw(tmp, opts; stoch_simul = case == "pg2_v_ss_nograph")
        files = pg2_graph_files(tmp, "pg2_sw")
        same = files == get(mfiles, case, Set{String}())
        same || println("  $case: Julia only ", setdiff(files, get(mfiles, case, Set{String}())), ", MATLAB only ",
                        setdiff(get(mfiles, case, Set{String}()), files))
        @test same
        g = D.posterior_irf_graph_results(c)
        @test g isa Vector{D.GraphFigure} && isempty(g) == (occursin("nograph", opts) || occursin("nograph", case))
        println("  $case: $(length(files)) files as MATLAB: $same")
    end
    D.GRAPH_DISPLAY[] = true
end

@testset "calib_smoother" begin
    c = pg2_run(tmp, "pg2_cs")
    f = pg2_fixture("pg2_cs")
    sg = D.smoother_graph_results(c)
    gap = 0.0
    # MATLAB: the prior densities (dynare_estimation_init.m, SW2007 has an estimated_params block), then the
    # smoother graphs
    @test [m.file for m in f.figs] == ["pg2_cs_Priors$k" for k in 1:4] ∪ ["pg2_cs_SmoothedShocks1", "pg2_cs_HistoricalAndSmoothedVariables1"]
    priors = D.prior_density_results(c)
    @test priors !== nothing && length(priors.files) == 4
    perm = D.matlab_parameter_order(c.work.estimated_parameters)
    pgap = 0.0
    for (k, ax) in enumerate(reduce(vcat, [m.axes for m in f.figs[1:4]]))
        @test ax[:title] == priors.names[perm[k]]
        pgap = max(pgap, pg2_gap(hcat(priors.x[perm[k]], priors.density[perm[k]]), ax[:objs][1].xy))
    end
    @test pgap <= PG2_TOL
    shocks = [m for m in f.figs if startswith(m.file, "pg2_cs_SmoothedShocks")]
    hist = [m for m in f.figs if startswith(m.file, "pg2_cs_HistoricalAndSmoothedVariables")]
    @test [ax[:title] for ax in shocks[1].axes] == sg.shock_names
    for (k, ax) in enumerate(shocks[1].axes)
        @test ax[:grid] == [3, 3, k]
        gap = max(gap, pg2_gap(sg.shocks[:, k], ax[:objs][2].xy[:, 2]))
    end
    @test [ax[:title] for ax in hist[1].axes] == sg.observed_names
    for (k, ax) in enumerate(hist[1].axes)
        gap = max(gap, pg2_gap(sg.smoothed_observed[:, k], ax[:objs][1].xy[:, 2]))
        gap = max(gap, pg2_gap(sg.observed[:, k], ax[:objs][2].xy[:, 2]))
    end
    @printf("  pg2_cs smoother graphs: largest gap %.1e (prior densities %.1e)\n", gap, pgap)
    @test gap <= PG2_TOL
    @test pg2_graph_files(tmp, "pg2_cs") == mfiles["pg2_cs"]
    # after stoch_simul(nograph): MATLAB's options_.nograph persists, no graph
    c = pg2_run(tmp, "pg2_cs_ng")
    @test isempty(pg2_graph_files(tmp, "pg2_cs_ng")) && !haskey(mfiles, "pg2_cs_ng")
    @test isempty(D.smoother_graph_results(c).files)
end

@testset "forecasts (+forecasts/graph.m)" begin
    for case in ("pg2_fc", "pg2_fc_me", "pg2_est_fc")
        c = pg2_run(tmp, case)
        f = pg2_fixture(case)
        mfigs = [m for m in f.figs if startswith(m.file, "forcst")]
        pg2_compare(D.forecast_graph_results(c), mfigs, case; label = case)
        @test pg2_graph_files(tmp, case) == mfiles[case]
    end
    c = pg2_run(tmp, "pg2_fc_ng")
    @test isempty(pg2_graph_files(tmp, "pg2_fc_ng")) && !haskey(mfiles, "pg2_fc_ng")
    @test isempty(D.forecast_graph_results(c))
end
end
