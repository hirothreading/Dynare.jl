# Parity test against MATLAB Dynare 7.2: the third and fourth prior parameters (p3, p4) of estimated_params, for
# every prior shape and wherever the prior is used. Dynare.jl: src/estimation/generalized_priors.jl, priors.jl.
# Cases, fixtures and how to regenerate them: README.md here.
# Tolerance: |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|); the prior i8, listed as ill conditioned, with the
# measured-noise criterion (../measured_noise.jl); newrat's end point with the protocol and the tolerances of
# ../newrat_sw2007; draws with a two-sample Kolmogorov-Smirnov test.
using Dynare
using CSV
using LinearAlgebra
using Serialization
using Dynare.Printf: @printf
using Test

const PB_DIR = @__DIR__
include(joinpath(PB_DIR, "..", "measured_noise.jl"))
const PB_DIST = Dynare.Distributions   # Distributions is not a test dependency
const PB_TOL = 1e-9
const PB_INPUTS = [joinpath(PB_DIR, "pb_model.inc"), joinpath(PB_DIR, "..", "priors_shocks", "ps_model.inc"),
                   joinpath(PB_DIR, "..", "occbin_nkm", "NKM_common.inc"), joinpath(PB_DIR, "..", "covariance_checks", "cc_data.csv")]

pb_gap(julia, matlab) = isequal(julia, matlab) || julia == matlab ? 0.0 :
                        isfinite(matlab) ? abs(julia - matlab) / max(1.0, abs(matlab)) : Inf
pb_clean(s) = strip(replace(replace(s, '"' => '\''), r"\s+" => " "))

pb_fixture(file, types) = [(; (k => (v = getproperty(r, k); ismissing(v) ? "" : v) for k in propertynames(r))...)
                           for r in CSV.File(joinpath(PB_DIR, file); comment = "#", stringtype = String, types = types)]
const PB_NUMBERS = Dict(:value => Float64, :point => String, :name => String)
const PB_PRIORS = pb_fixture("fixtures_priors.csv", PB_NUMBERS)
const PB_MODELS = pb_fixture("fixtures_models.csv", PB_NUMBERS)
const PB_ERRORS = pb_fixture("fixtures_errors.csv", Dict(:text => String))
const PB_MODE = pb_fixture("fixtures_mode.csv", Dict(:value => Float64))

# The prior listed as ill conditioned: i8 of pb_priors.mod (inverse gamma 1, mean 1, standard deviation 0.01). Its
# ν = 5002 solves an equation whose terms, log Γ(ν/2), are 2e4 and whose slope there is 2e-8: in Float64 the root is fixed
# only to about 1e-8 (relative). MATLAB's own ν moves by 1.7e-4 when the prior's mean and standard deviation are nudged
# by 1e-13 (make_noise.m, fixtures_noise.csv); against a 256-bit solution MATLAB's ν is off by 1.45e-8 (README.md).
# Every result of that prior that MATLAB's script measured is compared with the measured-noise criterion,
# |Julia - MATLAB| <= 10 move + 1e-9 max(1, |MATLAB|); an entry whose 10 move is below the plain tolerance keeps the
# plain rule (measured_noise_check). Dynare.jl's ν depends on the machine in the same way: on the M4 it is 3.7e-6
# from MATLAB's, on the Xeon of the 2013 Mac Pro 1.7e-4 (Julia 1.13 and 1.10, 2026-12-24).
const PB_NOISE = Dict((r.model, r.point, r.quantity, r.name) => (value = r.value, move = r.move)
                      for r in pb_fixture("fixtures_noise.csv", Dict(:value => Float64, :move => Float64, :point => String, :name => String)))

# One comparison: the plain tolerance, or the measured-noise criterion for a result listed in fixtures_noise.csv.
# Returns (ok, gap relative to max(1, |MATLAB|)); `matlab` is then the value the noise was measured from.
function pb_compare(label, julia, matlab, key; plain = measured_noise_plain(matlab), reference = matlab)
    g = pb_gap(julia, matlab)
    haskey(PB_NOISE, key) && isfinite(matlab) || return g <= PB_TOL, g
    c = measured_noise_check(label, julia, matlab, PB_NOISE[key].move; plain = plain)
    return c.ok && isequal(PB_NOISE[key].value, reference), g
end

# runs `text` as a .mod file in a temporary folder: (context or nothing, error message, warnings, files written
# in the graphs folder)
function pb_run(name, text)
    mktempdir() do tmp
        foreach(f -> cp(f, joinpath(tmp, basename(f))), PB_INPUTS)
        write(joinpath(tmp, name * ".mod"), text)
        logger = Test.TestLogger(min_level = Base.CoreLogging.Warn)
        context, msg = open(joinpath(tmp, "out.txt"), "w") do io
            redirect_stdout(io) do
                try
                    Base.CoreLogging.with_logger(() -> cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp), logger), ""
                catch e
                    nothing, sprint(showerror, e)
                end
            end
        end
        files = [f for (_, _, fs) in walkdir(tmp) for f in fs]
        return context, String(pb_clean(msg)), [String(pb_clean(string(l.message))) for l in logger.logs], files
    end
end

function pb_cases()
    cases = Pair{String, Vector{String}}[]
    for l in eachline(joinpath(PB_DIR, "cases_errors.txt"))
        if startswith(l, "===")
            push!(cases, String(strip(split(l[4:end], '|')[1])) => String[])
        elseif !startswith(l, "#") && !isempty(strip(l))
            push!(cases[end][2], l)
        end
    end
    return cases
end

pb_names(ep) = Dynare.matlab_parameter_name.(Dynare.get_parameter_names(ep))

# pshape, p1 to p7, the bounds and the starting value of every parameter, against the rows of `model`
function pb_check_priors(context, rows, model)
    D = Dynare
    ep = context.work.estimated_parameters
    names = pb_names(ep)
    table = Dict((r.point, r.quantity, r.name) => r.value for r in rows if r.model == model)
    @test sort(names) == sort(unique(r.name for r in rows if r.model == model && r.quantity == "pshape"))
    start = D.get_initial_value_or_mean(context = context)
    bounds = Dict("prior" => D.prior_bounds(ep), "trunc1e-10" => D.prior_bounds(ep, 1e-10),
                  "trunc0.05" => D.prior_bounds(ep, 0.05), "estimation" => (ep.lower_bound, ep.upper_bound))
    worst = Dict{String, Float64}()
    function compare(quantity, n, julia, matlab, point = "")
        label = strip("$quantity $point")
        ok, g = pb_compare("$model $n $label", julia, matlab, (model, point, quantity, n))
        ok || @printf("  %s %s %s: Julia %.17g, MATLAB %.17g\n", model, n, label, julia, matlab)
        # the largest gaps printed below: of the results compared with the plain tolerance
        haskey(PB_NOISE, (model, point, quantity, n)) || (worst[label] = max(get(worst, label, 0.0), g))
        @test ok
    end
    for (k, n) in enumerate(names)
        m(q, point = "") = table[(point, q, n)]
        pshape, p3, p4, p6, p7 = D.prior_hyperparameters(ep, k)
        d = ep.prior[k]
        @test pshape == m("pshape")
        compare("p1", n, PB_DIST.mean(d), m("p1"))
        compare("p2", n, PB_DIST.std(d), m("p2"))
        compare("p3", n, p3, m("p3"))
        # MATLAB keeps in bayestopt_.p4 a p4 that it ignores (gamma, inverse gammas, Weibull): the bound is Inf
        pshape in (1, 3, 5) ? compare("p4", n, p4, m("p4")) : @test p4 == Inf == m("ub", "prior")
        # MATLAB's mode of a uniform prior is NaN, Dynare.jl's its mean (../priors_shocks/README.md)
        pshape == 5 ? (@test isnan(m("p5"))) : compare("p5", n, D.prior_mode(d), m("p5"))
        compare("p6", n, p6, m("p6"))
        compare("p7", n, p7, m("p7"))
        for (b, (lb, ub)) in bounds
            compare("lb", n, lb[k], m("lb", b), b)
            compare("ub", n, ub[k], m("ub", b), b)
        end
        compare("start", n, start[k], m("start"))
    end
    @printf("  %s: largest gaps %s\n", model, join(["$q $(round(g, sigdigits = 2))" for (q, g) in sort(collect(worst))], ", "))
end

# cases where Dynare.jl's message is not MATLAB's (tested with @test_broken), with the reason
const PB_MESSAGES = Dict(
    "ig1_low" => "MATLAB hands sprintf its arguments in the wrong order; Dynare.jl prints the message it means",
    "ig1_equal" => "the same", "ig2_low" => "the same",
    "uniform_reversed" => "MATLAB stops later, on the starting value, and advises on prior_trunc; Dynare.jl says that p3 >= p4")

@testset "prior bounds p3 and p4 (MATLAB Dynare 7.2)" begin
    D = Dynare
    context, msg, _, _ = pb_run("pb_priors", read(joinpath(PB_DIR, "pb_priors.mod"), String))
    context === nothing && println(msg)
    @test context isa D.Context
    ep = context.work.estimated_parameters
    names = pb_names(ep)

    @testset "hyperparameters, modes, bounds, starting values" begin
        # the noise must come from the machine of the fixtures (MATLAB differs in the last bits between platforms)
        @test measured_noise_machine(joinpath(PB_DIR, "fixtures_noise.csv")) ==
              measured_noise_machine(joinpath(PB_DIR, "fixtures_priors.csv")) !== nothing
        @test unique(k[4] for k in keys(PB_NOISE)) == ["i8"]
        pb_check_priors(context, PB_PRIORS, "pb_priors")
    end

    @testset "log densities" begin
        worst = 0.0
        for r in PB_PRIORS
            r.quantity == "lpdf" || continue
            k = findfirst(==(r.name), names)
            x = parse(Float64, r.point)
            key = (r.model, r.point, r.quantity, r.name)
            ok, g = pb_compare("$(r.name) log density at $(r.point)", D.prior_logpdf(ep.prior[k], x), r.value, key)
            ok || @printf("  %s at %.17g: Julia %.17g, MATLAB %.17g\n", r.name, x, D.prior_logpdf(ep.prior[k], x), r.value)
            haskey(PB_NOISE, key) || (worst = max(worst, g))
            @test ok
            # the log prior of the estimation: this parameter at x, the others at their means
            θ = PB_DIST.mean.(ep.prior)
            rest = D.logpriordensity(θ, ep) - D.prior_logpdf(ep.prior[k], θ[k])
            θ[k] = x
            @test pb_compare("$(r.name) log prior at $(r.point)", D.logpriordensity(θ, ep), rest + r.value, key; reference = r.value)[1]
        end
        @printf("  log densities: largest gap %.1e (plain tolerance)\n", worst)
    end

    @testset "curves of plot_priors" begin
        worst = 0.0
        for k in eachindex(names)
            x, f = D.draw_prior_density(ep, k)
            for r in PB_PRIORS
                r.name == names[k] && r.quantity in ("curve_x", "curve_f") || continue
                j = (r.quantity == "curve_x" ? x : f)[parse(Int, r.point)]
                key = (r.model, r.point, r.quantity, r.name)
                ok, g = pb_compare("$(r.name) $(r.quantity) $(r.point)", j, r.value, key)
                ok || @printf("  %s %s %s: Julia %.17g, MATLAB %.17g\n", r.name, r.quantity, r.point, j, r.value)
                haskey(PB_NOISE, key) || (worst = max(worst, g))
                @test ok
            end
        end
        @printf("  curves: largest gap %.1e (plain tolerance)\n", worst)
    end

    @testset "draws" begin
        # Two samples of 1e5 draws, MATLAB's (prior_draw) and Dynare.jl's: the largest difference of the empirical
        # distribution functions at MATLAB's 18 points is at most the Kolmogorov-Smirnov statistic; its critical
        # value at level 1e-6 per parameter is sqrt(log(2/1e-6)/2 * 2/n) = 0.012
        n = 100_000
        critical = sqrt(log(2 / 1e-6) / n)
        rng = D.Random.MersenneTwister(20261224)
        worst = 0.0
        for k in eachindex(names)
            x = [D.prior_draw(rng, ep, k) for _ in 1:n]
            lb, ub = D.prior_support(ep, k)
            @test all(lb .<= x .<= ub)
            rows = [(parse(Float64, r.point), r.value) for r in PB_PRIORS if r.quantity == "draws" && r.name == names[k]]
            @test length(rows) == 18
            s = maximum(abs(count(<=(q), x) / n - F) for (q, F) in rows)
            s <= critical || @printf("  %s: %.4f\n", names[k], s)
            worst = max(worst, s)
            @test s <= critical
        end
        θ = zeros(length(names))
        D.prior_draw!(θ, ep)
        @test isfinite(D.logpriordensity(θ, ep))
        @printf("  draws: largest difference %.4f (critical value %.4f)\n", worst, critical)
    end

    @testset "distribution functions" begin
        # MATLAB's quantiles (prior_bounds with prior_trunc = 0.05), and the numerical integral of the density
        # (Simpson's rule) between them
        for (k, d) in enumerate(ep.prior)
            lb, ub = (only(r.value for r in PB_PRIORS if r.point == "trunc0.05" && r.quantity == q && r.name == names[k]) for q in ("lb", "ub"))
            if haskey(PB_NOISE, ("pb_priors", "trunc0.05", "cdf_lb", names[k]))
                # i8: against MATLAB's own distribution function at its two bounds (0.05 and 0.95 to 2e-15), with its noise
                for (q, x) in (("cdf_lb", lb), ("cdf_ub", ub))
                    matlab = PB_NOISE[("pb_priors", "trunc0.05", q, names[k])].value
                    @test pb_compare("$(names[k]) $q", PB_DIST.cdf(d, x), matlab, ("pb_priors", "trunc0.05", q, names[k]))[1]
                    @test abs(matlab - (q == "cdf_lb" ? 0.05 : 0.95)) <= PB_TOL
                end
            elseif !(d isa PB_DIST.Normal && isfinite(sum(D.prior_support(ep, k))))   # n2: the bounds cut the quantiles
                names[k] in ("n3", "n4") || (@test abs(PB_DIST.cdf(d, lb) - 0.05) <= PB_TOL && abs(PB_DIST.cdf(d, ub) - 0.95) <= PB_TOL)
            end
            names[k] in ("b5", "b6", "g5", "g6") && continue      # densities that are infinite at a bound
            m = 20_000
            h = (ub - lb) / m
            w = [i in (0, m) ? 1 : isodd(i) ? 4 : 2 for i in 0:m]
            integral = h / 3 * sum(w[i+1] * PB_DIST.pdf(d, lb + i * h) for i in 0:m)
            @test abs(PB_DIST.cdf(d, ub) - PB_DIST.cdf(d, lb) - integral) <= 1e-8
        end
    end

    @testset "mean of an inverse gamma 1 distribution with a large shape parameter" begin
        # gamma(α) overflows above α = 171 (a standard deviation small against the mean): the mean and the variance of
        # the distribution are the declared ones (not a MATLAB fixture: the two moments that define α and θ)
        for (μ, σ) in ((1.0, 0.03), (1.0, 0.01), (0.3, 0.005))
            α, θ = D.inverse_gamma_1_specification(μ, σ^2)
            d = D.InverseGamma1(α, θ)
            @test α > 171
            @test abs(PB_DIST.mean(d) - μ) <= 1e-7 * μ
            @test abs(sqrt(PB_DIST.var(d)) - σ) <= 1e-6 * σ
        end
    end

    @testset "transformation to the real line" begin
        T = D.DSGETransformation(ep)
        # standard deviations stay positive for the decreasing transformation of n4 (an upper bound only)
        ones_ = ones(length(names))
        @test all(>(0), D.transform_std(T, zero(ones_), ones_)) && all(>(0), D.inverse_transform_std(T, zero(ones_), ones_))
        TV = D.TransformVariables
        for (k, d) in enumerate(ep.prior)
            lb, ub = D.prior_support(ep, k)
            t = T.inner[k]
            for y in (-1.3, 0.0, 0.7)
                x, logjac = TV.transform_and_logjac(t, y)
                @test lb < x < ub
                @test TV.inverse(t, x) ≈ y atol = 1e-9
                h = 1e-5
                slope = (TV.transform(t, y + h) - TV.transform(t, y - h)) / 2h
                @test exp(logjac) ≈ abs(slope) rtol = 1e-7
                @test D._dxdy(t, y) ≈ slope rtol = 1e-7
            end
        end
    end

    @testset "parameter_set, proposal covariance" begin
        modes = D.smoother_parameter_values(context, "prior_mode", "calib_smoother")
        means = D.smoother_parameter_values(context, "prior_mean", "calib_smoother")
        for r in PB_PRIORS
            r.quantity in ("p1", "p5") && !isnan(r.value) || continue
            k = findfirst(==(r.name), names)
            @test pb_gap((r.quantity == "p1" ? means : modes)[k], r.value) <= PB_TOL
        end
        # MATLAB's error for infinite prior variances (set_mcmc_jumping_covariance.m)
        @test_throws "Infinite prior variances" D.mcmc_jumping_covariance(nothing, ep, "prior_variance")
        # a saved context (the .jls files that mode_file and load_mh_file read) keeps the priors and the bounds
        io = IOBuffer()
        serialize(io, ep)
        ep2 = deserialize(seekstart(io))
        θ = [r.value for n in names for r in PB_PRIORS if r.name == n && r.quantity == "start"]
        @test D.logpriordensity(θ, ep2) == D.logpriordensity(θ, ep)
        @test D.prior_bounds(ep2) == D.prior_bounds(ep)
        # priorprediction draws each parameter between two quantiles
        @test all(all(isfinite, D.quantile.(d, [0.001, 0.999])) for d in ep.prior)
    end

    @testset "input $name" for (name, lines) in pb_cases()
        rows(q) = [r.text for r in PB_ERRORS if r.case == name && r.quantity == q]
        status = only(rows("status"))
        msg = replace(only(rows("message")), "\\n" => "")
        text = join(["@#include \"pb_model.inc\""; "estimated_params;"; lines; "end;";
                     "estimation(datafile='cc_data.csv', mode_compute=0, mh_replic=0, nograph, plot_priors=0);"], "\n") * "\n"
        jcontext, jmsg, jwarnings, _ = pb_run("e_$name", text)
        @test (jcontext === nothing ? "error" : "ok") == status
        same = status == "ok" ? jmsg == "" : occursin(msg, jmsg)
        same || @printf("  %-18s MATLAB %s\n  %-18s Julia  %s\n", name, msg, "", first(jmsg, 300))
        if haskey(PB_MESSAGES, name)
            @test_broken same
        else
            @test same
        end
        prior_warnings(ws) = filter(w -> occursin("Your prior allows", w), ws)
        if name == "corr_gamma_p4"
            # MATLAB's check reads the p4 that its prior ignores; Dynare.jl warns, the support being unbounded
            @test_broken prior_warnings(jwarnings) == prior_warnings(rows("warning"))
        else
            @test prior_warnings(jwarnings) == prior_warnings(rows("warning"))
        end
    end

    @testset "the estimation command" begin
        text = """
        @#include "pb_model.inc"
        estimated_params;
        rho, 0.6, , , BETA_PDF, 0.5, 0.2, -1, 1;
        stderr e, 0.3, , , INV_GAMMA_PDF, 0.3, 0.2, 0.05;
        end;
        estimation(datafile='cc_data.csv', mode_compute=5, mh_replic=2000, mh_nblocks=2, mcmc_jumping_covariance=prior_variance, mh_jscale=0.3, nodisplay, graph_format=pdf);
        """
        c, msg, _, files = pb_run("pb_command", text)
        c === nothing && println(msg)
        @test c isa D.Context
        if c isa D.Context
            e = c.work.estimated_parameters
            @test all(e.prior_lower_bound .< e.posterior_mean .< e.prior_upper_bound)
            @test any(f -> occursin("Priors", f), files)
        end
    end

    @testset "$model" for (model, datafile, nobs) in (("pb_sw2007", joinpath("sw2007", "usmodel_data.csv"), 230), ("pb_nkm", joinpath("occbin_nkm", "nkm_data.csv"), 120))
        c, msg, _, _ = pb_run(model, read(joinpath(PB_DIR, model * ".mod"), String))
        c === nothing && println(msg)
        @test c isa D.Context
        e = c.work.estimated_parameters
        pb_check_priors(c, PB_MODELS, model)
        # make_fixtures.m: the full Kalman filter in every period; stock Dynare has no bound on the OccBin likelihood
        D.set_riccati_tol!(c, -1)
        model == "pb_nkm" && D.set_occbin_likelihood_trap!(c, false)
        varobs = c.work.observed_variables
        u = D.Undated(typemin(Int))
        Y = D.get_transposed_data!(c, joinpath(PB_DIR, "..", datafile), D.EstimationOptions().data, varobs, u, u, nobs)
        n = pb_names(e)
        g = D.newrat_objective(c, Y, varobs)
        problem = D.DSGELogPosteriorDensity(c, Y, varobs)
        for point in ("initial", "moved", "moved2")
            rows = [r for r in PB_MODELS if r.model == model && r.point == point]
            value(q, name = "") = only(r.value for r in rows if r.quantity == q && r.name == name)
            θ = [value("param", name) for name in n]
            gl = maximum(pb_gap(D.prior_logpdf(e.prior[k], θ[k]), value("lpdf", n[k])) for k in eachindex(n))
            gp = pb_gap(D.logpriordensity(θ, e), value("logprior"))
            f, code, _, _ = g(θ)
            go = pb_gap(-f, value("logpost"))
            gd = pb_gap(problem(θ), value("logpost"))
            @printf("  %s %s: gaps log densities %.1e, log prior %.1e, log posterior %.1e (newrat), %.1e (MCMC)\n", model, point, gl, gp, go, gd)
            @test code == value("info")
            @test gl <= PB_TOL
            @test gp <= PB_TOL
            @test go <= PB_TOL
            @test gd <= PB_TOL
        end
        model == "pb_sw2007" || continue

        @testset "posterior mode (newrat)" begin
            fixture(run, q) = [r.value for r in PB_MODE if r.run == run && r.quantity == q]
            perm = D.matlab_parameter_order(e)
            iperm = invperm(perm)
            f = x -> g(x[iperm])
            xm = fixture("full", "x")
            fm = only(fixture("full", "fval"))
            @test pb_gap(f(xm)[1], fm) <= PB_TOL
            # ../newrat_sw2007: restarted at MATLAB's end point, newrat stops by its rule (exit flag 1) with an
            # improvement of at most tolerance.f per iteration, after as many iterations as MATLAB's restart
            res = D.newrat(f, xm, hcat(e.lower_bound, e.upper_bound)[perm, :])
            improvement = f(xm)[1] - res.fval
            @test res.exitflag == 1
            @test res.iterations == only(fixture("restart", "iterations"))
            @test 0 <= improvement <= res.iterations * D.NewratOptions().tolerance_f
            # the Hessian (hessian.m), the standard deviations and the Laplace approximation there
            start = D.mode_search_steady_state_start(c)
            objective = θ -> (D.reset_steady_state_start!(c, start); -problem(θ))
            θ = xm[iperm]
            H = D.dynare_hessian(objective, θ)[perm, perm]
            Hm = reshape(fixture("hessian", "hh"), length(xm), length(xm))
            s = sqrt.(abs.(diag(Hm)))
            hgap = maximum(abs.(H .- Hm) ./ (s * s'))
            invhess = D.dynare_inverse_hessian(H)
            sgap = maximum(abs.(sqrt.(diag(invhess)) ./ fixture("hessian", "std") .- 1))
            laplace = D.laplace_approximation(invhess, objective(θ))
            lgap = abs(laplace - only(fixture("hessian", "laplace")))
            moved = maximum(abs.(res.x .- xm) ./ fixture("hessian", "std"))
            @printf("  newrat from MATLAB's end point: %d iterations (MATLAB %d), improvement %.1e, moved %.1e posterior std; Hessian gap %.1e, std gap %.1e, Laplace gap %.1e\n",
                    res.iterations, Int(only(fixture("restart", "iterations"))), improvement, moved, hgap, sgap, lgap)
            @test hgap <= 1e-6
            @test sgap <= 1e-5
            @test lgap <= 1e-4
        end
    end
end
