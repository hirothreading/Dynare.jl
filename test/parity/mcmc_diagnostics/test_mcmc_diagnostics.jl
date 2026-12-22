# Parity test of the MCMC convergence diagnostics of the estimation command against MATLAB Dynare 7.2
# (matlab/convergence_diagnostics/*.m) on Smets and Wouters (2007): inefficiency factors, Geweke,
# Raftery-Lewis and Brooks-Gelman diagnostics, computed by Dynare.jl from MATLAB's own draws
# (metropolis_<case>/), function by function and through the estimation command (load_mh_file,
# mh_replic = 0); smoke tests of the figures and of nodiagnostic, nograph and graph_format.
# Fixtures, cases and tolerance: README.md here.
using Dynare
using Test
using Dynare.Printf: @printf

const D = Dynare
const DG_DIR = @__DIR__
const DG_TOL = 1e-9        # |Julia - MATLAB| <= DG_TOL * max(1, |MATLAB|)

dg_num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)

# <tag>.csv (rows 'quantity,values...'; 'names', 'graph_files': strings; 'which,<function>,<path>';
# 'array,<name>,<offset>,<rows>,<cols>': an array of <tag>.f64, float64 little endian, column-major)
function dg_fixture(tag)
    raw = read(joinpath(DG_DIR, "$tag.f64"))
    v = ltoh.(collect(reinterpret(Float64, raw)))
    scalars = Dict{String,Vector{Float64}}()
    text = Dict{String,Vector{String}}()
    arrays = Dict{String,Matrix{Float64}}()
    for l in eachline(joinpath(DG_DIR, "$tag.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        if f[1] == "array"
            off, r, c = parse.(Int, f[end-2:end])
            arrays[f[2]] = reshape(v[off+1:off+r*c], r, c)
        elseif f[1] in ("names", "graph_files", "which")
            text[f[1] == "which" ? "which_" * f[2] : f[1]] = String.(filter(!isempty, f[(f[1] == "which" ? 3 : 2):end]))
        else
            scalars[f[1]] = dg_num.(f[2:end])
        end
    end
    return (scalars = scalars, text = text, arrays = arrays)
end
dg_scalar(fx, q) = only(fx.scalars[q])

dg_gap(j::Real, m::Real) = (isnan(j) && isnan(m)) || j == m ? 0.0 : abs(j - m) / max(1.0, abs(m))
dg_gap(j::AbstractArray, m::AbstractArray) = size(j) == size(m) ? maximum(dg_gap.(j, m); init = 0.0) : Inf

# MATLAB's draws of a case (metropolis_<case>/, all files of every chain): draws × npar × nblck
# (MATLAB's order of the parameters) and the log posterior kernel, draws × nblck
function dg_draws(case, npar)
    _, draws, logpost = D.read_matlab_mh_files(D.MHStorage(joinpath(DG_DIR, "metropolis_$case"), case), npar)
    return cat(draws...; dims = 3), reduce(hcat, logpost)
end

# the diagnostics of Dynare.jl as the fixture arrays
function dg_geweke_rows(g::D.GewekeDiagnostics, b)
    nt = length(g.taper_steps)
    taper = reduce(hcat, [hcat(g.nse_taper[:, t, b], g.rne_taper[:, t, b]) for t in 1:nt]; init = zeros(size(g.posterior_mean, 1), 0))
    return hcat(g.posterior_mean[:, b], g.posterior_std[:, b], g.nse_iid[:, b], g.rne_iid[:, b], taper,
                g.pooled_mean[:, :, b], g.pooled_nse[:, :, b], g.prob_chi2_test[:, :, b])
end
dg_rl_rows(r::D.RafteryLewisDiagnostics, b) =
    hcat(r.M_burn[:, b], r.N_prec[:, b], r.k_thin[:, b], r.k_ind[:, b], r.I_stat[:, b], r.N_total[:, b])

# every number of the fixture <tag> against the diagnostics d; returns the largest relative gap
function dg_compare(tag, d::D.MCMCDiagnosticsResults)
    fx = dg_fixture(tag)
    nblck = Int(dg_scalar(fx, "nblck"))
    npar = Int(dg_scalar(fx, "npar"))
    gaps = Dict{String,Float64}()
    @test d.names == fx.text["names"]
    gaps["ifac"] = dg_gap(d.inefficiency_factors, fx.arrays["ifac"])
    @test (d.geweke !== nothing) == (dg_scalar(fx, "has_geweke") == 1)
    @test (d.raftery_lewis !== nothing) == (dg_scalar(fx, "has_raftery_lewis") == 1)
    @test (d.brooks_gelman !== nothing) == (dg_scalar(fx, "has_brooks_gelman") == 1)
    if d.geweke !== nothing && dg_scalar(fx, "has_geweke") == 1
        gaps["geweke"] = maximum(dg_gap(dg_geweke_rows(d.geweke, b), fx.arrays["geweke_$b"]) for b in 1:nblck)
        # the column of the largest gap (1 mean, 2 std, 3 nse_iid, 4 rne_iid, then nse/rne per taper step,
        # pooled mean, pooled NSE, p-values)
        colgap = [maximum(dg_gap(dg_geweke_rows(d.geweke, b)[:, c], fx.arrays["geweke_$b"][:, c]) for b in 1:nblck)
                  for c in 1:size(fx.arrays["geweke_1"], 2)]
        @printf("  %-16s geweke: largest gap in column %d of %d\n", tag, argmax(colgap), length(colgap))
    end
    if d.raftery_lewis !== nothing && dg_scalar(fx, "has_raftery_lewis") == 1
        gaps["raftery_lewis"] = max(maximum(dg_gap(dg_rl_rows(d.raftery_lewis, b), fx.arrays["raftery_lewis_$b"]) for b in 1:nblck),
                                    maximum(dg_gap(d.raftery_lewis.N_min, dg_scalar(fx, "raftery_lewis_N_min_$b")) for b in 1:nblck))
    end
    if d.brooks_gelman !== nothing && dg_scalar(fx, "has_brooks_gelman") == 1
        bg = d.brooks_gelman
        @test bg.iterations == Int.(vec(fx.arrays["xx"]))
        gaps["brooks_gelman_univariate"] = dg_gap(reshape(bg.univariate, size(bg.univariate, 1), 6 * npar), fx.arrays["udiag"])
        gaps["brooks_gelman_multivariate"] = dg_gap(bg.multivariate, fx.arrays["mdiag"])
    end
    for (k, g) in sort(collect(gaps))
        @printf("  %-16s %-28s max relative gap %.1e\n", tag, k, g)
        @test g <= DG_TOL
    end
    return maximum(values(gaps))
end

# the diagnostics of Dynare.jl from MATLAB's draws, with the options of the fixture <tag>
function dg_run(tag, case)
    fx = dg_fixture(tag)
    npar = Int(dg_scalar(fx, "npar"))
    X, L = dg_draws(case, npar)
    @test size(X) == (Int(dg_scalar(fx, "replic")), npar, Int(dg_scalar(fx, "nblck")))
    return D.mcmc_convergence_diagnostics(X, L; names = fx.text["names"], mh_drop = dg_scalar(fx, "mh_drop"),
                                          taper_steps = Int.(fx.scalars["taper_steps"]),
                                          geweke_interval = fx.scalars["geweke_interval"],
                                          raftery_lewis = dg_scalar(fx, "raftery_lewis") == 1,
                                          raftery_lewis_qrs = fx.scalars["raftery_lewis_qrs"],
                                          max_nruns = Int(dg_scalar(fx, "MAX_nruns")), display = false)
end

@testset "MCMC convergence diagnostics (MATLAB Dynare 7.2, Smets and Wouters (2007))" begin
    # MATLAB's statistics functions (the Raftery-Lewis quantile is MATLAB's own, not Dynare's
    # replacement of missing/stats)
    fx = dg_fixture("sw_diag")
    @test occursin("toolbox/matlab/datafun/quantile.m", only(fx.text["which_quantile"]))

    @testset "functions on MATLAB's draws" begin
        for (case, tags) in (("sw_diag", ("sw_diag", "sw_diag_drop0", "sw_diag_invalid")),
                             ("sw_diag1", ("sw_diag1", "sw_diag1_b")),
                             ("sw_short", ("sw_short", "sw_short_tiny")))
            for tag in tags
                dg_compare(tag, dg_run(tag, case))
            end
        end
        # DYNARE_BUGS.md #72: fewer than 4 kept draws give -Inf, as MATLAB
        @test all(==(-Inf), D.mcmc_convergence_diagnostics(dg_draws("sw_short", 36)...; names = dg_fixture("sw_short").text["names"],
                                                            mh_drop = 0.99, display = false).inefficiency_factors)
        # mcmc_ifac.m on short series and several numbers of lags
        x = dg_draws("sw_short", 36)[1][:, 1, 1]
        gap = 0.0
        n = 0
        for l in eachline(joinpath(DG_DIR, "kernel_ifac.csv"))
            startswith(l, "ifac") || continue
            k, Nc, ifac = dg_num.(split(l, ',')[2:4])
            gap = max(gap, dg_gap(D.mcmc_ifac(x[1:Int(k)], Nc), ifac))
            n += 1
        end
        @printf("  mcmc_ifac kernel: %d cases, max relative gap %.1e\n", n, gap)
        @test n == 88 && gap <= DG_TOL
        # raftery_lewis.m on chain 1 of sw_short (300 draws) for three quantiles, and on a short series
        # of 0/1 values
        x = dg_draws("sw_short", 36)[1][:, :, 1]
        series = reshape(Float64[1, 0, 0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 0, 1, 1, 0], :, 1)
        gap = 0.0
        n = 0
        for l in eachline(joinpath(DG_DIR, "kernel_raftery_lewis.csv"))
            startswith(l, "rl") || continue
            v = dg_num.(split(l, ',')[2:end])
            j = Int(v[4])
            res = D.raftery_lewis(j == 0 ? series : x[:, j:j], v[1], v[2], v[3])
            gap = max(gap, dg_gap([res.M_burn[1], res.N_prec[1], res.k_thin[1], res.k_ind[1], res.I_stat[1],
                                   res.N_total[1], res.N_min], v[5:11]))
            n += 1
        end
        @printf("  raftery_lewis kernel: %d cases, max relative gap %.1e\n", n, gap)
        @test n == 109 && gap <= DG_TOL
        # DYNARE_BUGS.md #840: raftery_lewis([1;0;0;1], 0.5, 0.1, 0.95) never returns in MATLAB R2026a
        # (checked: still running after 3 minutes; the independence test of a thinned chain of one
        # draw); Dynare.jl raises an error
        @test_throws ErrorException D.raftery_lewis(reshape(Float64[1, 0, 0, 1], 4, 1), 0.5, 0.1, 0.95)
        # each parameter on its own (parameters run in parallel on the threads): the order of the
        # parameters changes nothing
        X, L = dg_draws("sw_diag", 36)
        names = dg_fixture("sw_diag").text["names"]
        d1 = D.mcmc_convergence_diagnostics(X, L; names = names, raftery_lewis = true, display = false)
        d2 = D.mcmc_convergence_diagnostics(X[:, 36:-1:1, :], L; names = names[36:-1:1], raftery_lewis = true, display = false)
        @test d1.inefficiency_factors == d2.inefficiency_factors[:, 36:-1:1]
        @test d1.brooks_gelman.univariate == d2.brooks_gelman.univariate[:, :, 36:-1:1]
        @test d1.geweke.prob_chi2_test == d2.geweke.prob_chi2_test[36:-1:1, :, :]
        @test d1.raftery_lewis.M_burn == d2.raftery_lewis.M_burn[36:-1:1, :]
        # a parameter that never moves: MATLAB's Geweke values are rounding noise, complex where the
        # variance comes out negative (checked in MATLAB R2026a on fill(0.1, 2100)); here NaN, and the
        # diagnostics run to the end
        v = D.geweke_moments(fill(0.1, 2100), [4, 8, 15])
        @test isnan(v[2]) || abs(v[2]) < 1e-6
        Xc = copy(X)
        Xc[:, 5, 1] .= 0.1
        dc = D.mcmc_convergence_diagnostics(Xc, L; names = names, raftery_lewis = true, display = false)
        @test dc.brooks_gelman !== nothing && dc.geweke.posterior_mean[1:4, :] == d1.geweke.posterior_mean[1:4, :]
        # the figures, with a last page of one parameter (36 = 5 x 7 + 1) and of six (36 = 3 x 10 + 6)
        gdir = mktempdir()
        for (rows, pages) in ((7, 6), (10, 4))
            files = D.plot_mcmc_diagnostics(d1, gdir, "p$rows"; plotrows = rows, formats = ["pdf", "none"], display = false)
            @test basename.(files) == vcat(["p$(rows)_udiag$(i).pdf" for i in 1:pages], "p$(rows)_mdiag.pdf")
            @test all(isfile, files)
        end
    end

    @testset "estimation command (load_mh_file of MATLAB's draws)" begin
        tmp = mktempdir()
        for f in ("sw_diag.mod", "sw_short.mod")
            cp(joinpath(DG_DIR, f), joinpath(tmp, f))
        end
        cp(joinpath(DG_DIR, "..", "sw2007", "sw2007_common.inc"), joinpath(tmp, "sw2007_common.inc"))
        cp(joinpath(DG_DIR, "..", "sw2007", "usmodel_data.csv"), joinpath(tmp, "usmodel_data.csv"))
        cp(joinpath(DG_DIR, "..", "mode_file", "sw_newrat_mode.mat"), joinpath(tmp, "sw_newrat_mode.mat"))
        function run(case, from, to)
            mdir = joinpath(tmp, case, "metropolis")
            rm(joinpath(tmp, case); recursive = true, force = true)
            mkpath(mdir)
            for f in readdir(joinpath(DG_DIR, "metropolis_$case"))
                cp(joinpath(DG_DIR, "metropolis_$case", f), joinpath(mdir, f))
            end
            text = read(joinpath(DG_DIR, "$case.mod"), String)
            @assert occursin(from, text)
            write(joinpath(tmp, "$case.mod"), replace(text, from => to))
            return cd(() -> dynare(joinpath(tmp, "$case.mod"), "stoponerror"), tmp)
        end
        graphs(case) = isdir(joinpath(tmp, case, "graphs")) ?
            sort(filter(f -> occursin(r"_(udiag\d+|mdiag)\.", f), readdir(joinpath(tmp, case, "graphs")))) : String[]
        matlab_graphs = dg_fixture("sw_diag").text["graph_files"]
        @test length(matlab_graphs) == 13    # 12 univariate figures of 3 parameters, 1 multivariate

        # MATLAB's default options and raftery_lewis_diagnostics, as the MATLAB run
        ctx = run("sw_diag", "mh_replic=2100, mh_nblocks=2,", "mh_replic=0, mh_nblocks=2, load_mh_file,")
        d = D.mcmc_diagnostics_results(ctx)
        @test d isa D.MCMCDiagnosticsResults
        dg_compare("sw_diag", d)
        # the figures: MATLAB's names, eps saved as png
        @test graphs("sw_diag") == sort(replace.(matlab_graphs, ".eps" => ".png"))
        # nograph: MATLAB draws the convergence diagnostics all the same (DYNARE_BUGS.md #1000; the
        # MATLAB run of the fixtures had nograph); graph_format
        ctx = run("sw_diag", "mh_replic=2100, mh_nblocks=2,", "mh_replic=0, mh_nblocks=2, load_mh_file, nograph, graph_format=(pdf, eps),")
        @test D.mcmc_diagnostics_results(ctx) !== nothing
        @test graphs("sw_diag") == sort(vcat(replace.(matlab_graphs, ".eps" => ".png"), replace.(matlab_graphs, ".eps" => ".pdf")))
        # nodiagnostic: no diagnostics, no figures
        ctx = run("sw_diag", "mh_replic=2100, mh_nblocks=2,", "mh_replic=0, mh_nblocks=2, load_mh_file, nodiagnostic,")
        @test D.mcmc_diagnostics_results(ctx) === nothing
        @test isempty(graphs("sw_diag"))
        # fewer than 2001 draws per chain: the inefficiency factors only, and MATLAB's warning
        ctx = @test_logs (:warn, r"not bigger than 2000") match_mode = :any run("sw_short", "mh_replic=300, mh_nblocks=2,", "mh_replic=0, mh_nblocks=2, load_mh_file,")
        dg_compare("sw_short", D.mcmc_diagnostics_results(ctx))
        @test isempty(graphs("sw_short"))
    end
end
