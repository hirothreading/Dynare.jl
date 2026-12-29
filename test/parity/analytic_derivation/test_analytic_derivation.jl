# Parity test: the options analytic_derivation and analytic_derivation_mode of estimation and osr (src/estimation/analytic_derivation.jl,
# kalman_derivatives.jl, src/params_derivs.jl, src/osr.jl) against MATLAB Dynare 7.2 (stock files). Cases, fixtures and tolerances: README.md.
# The .mod files run through dynare() in a temporary folder.
using Dynare
using Dynare.Printf: @printf
using LinearAlgebra
using Test

const AD_DIR = @__DIR__
const AD_PARITY = dirname(AD_DIR)
const AD = Dynare

ad_lines(file) = [l for l in eachline(joinpath(AD_DIR, file)) if !startswith(l, "#") && !isempty(strip(l))]
const AD_CASES = [NamedTuple{(:name, :model, :defines, :data, :settings, :modes, :hessians, :points)}(Tuple(String.(strip.(split(l, '|')))))
                  for l in ad_lines("cases.txt")]
# case,quantity,... => values
function ad_read(file)
    d = Dict{Tuple{String, Vararg{String}}, Vector{Float64}}()
    names = Dict{String, Vector{String}}()
    for l in ad_lines(file)
        f = String.(split(l, ','))
        if f[2] == "names"
            names[f[1]] = split(f[3], ';')
            continue
        end
        n = f[2] in ("gradient", "opg", "asymptotic", "full") ? 4 : f[2] in ("x", "fval") ? 3 : 2
        d[Tuple(f[1:n])] = parse.(Float64, f[n+1:end])
    end
    return d, names
end
const AD_FX, AD_NAMES = ad_read("fixtures.csv")

ad_gap(x::Real, y::Real) = isequal(x, y) || x == y ? 0.0 : (g = abs(x - y)/max(1.0, abs(y)); isnan(g) ? Inf : g)
ad_gap(x, y) = length(x) == length(y) ? maximum(ad_gap(a, b) for (a, b) in zip(x, y); init = 0.0) : Inf
# the rule of ../hessian: each entry relative to the scale of its row and column
function ad_hessian_gap(H, M)
    size(H) == size(M) || return Inf
    s = sqrt.(abs.(diag(M)))
    return maximum(abs.(H - M)./(s*s'))
end
function ad_symmetric(lower, n)
    H = zeros(n, n)
    k = 0
    for i in 1:n, j in 1:i
        H[i, j] = H[j, i] = lower[k += 1]
    end
    return H
end

# runs the text of a .mod file through dynare() in a temporary folder with the models and data of this folder, then f(context). params_derivs_order=0:
# with analytic_derivation in the file the preprocessor would write the derivatives of the model with respect to the parameters, which nothing here needs
function ad_run(f, text; name = "ad_case", output = devnull, args = ("params_derivs_order=0",))
    return mktempdir() do tmp
        for d in ("analytic_derivation", "sw2007", "params_derivs")
            mkdir(joinpath(tmp, d))
        end
        cp(joinpath(AD_PARITY, "sw2007", "sw2007_common.inc"), joinpath(tmp, "sw2007", "sw2007_common.inc"))
        cp(joinpath(AD_PARITY, "params_derivs", "nkm.mod"), joinpath(tmp, "params_derivs", "nkm.mod"))
        work = joinpath(tmp, "analytic_derivation")
        for file in ("fs2000_common.inc", "fs2000_data.csv", "fs2000_newrat_data.csv", "fs2000_missing_data.csv")
            cp(joinpath(AD_DIR, file), joinpath(work, file))
        end
        cp(joinpath(AD_PARITY, "sw2007", "usmodel_data.csv"), joinpath(work, "usmodel_data.csv"))
        cp(joinpath(AD_PARITY, "occbin_nkm", "nkm_data.csv"), joinpath(work, "nkm_data.csv"))
        cd(work) do
            write(name*".mod", text)
            context = redirect_stdout(output) do
                dynare(name*".mod", "stoponerror", args...)
            end
            return f(context)
        end
    end
end

ad_model(model, defines) = join("@#define $(replace(d, "=" => " = "))\n" for d in split(defines))*read(joinpath(AD_DIR, model*".mod"), String)*"\n"
ad_settings(case) = [Symbol(a) => parse(Float64, b) for (a, b) in (split(s, '=') for s in split(case.settings))]

# the estimation command of make_fixtures.m
function ad_text(case)
    options = join(", $k=$(Int(v))" for (k, v) in ad_settings(case) if k != :riccati_tol)
    return ad_model(case.model, case.defines)*
           "estimation(order=1, datafile='$(case.data)', mode_compute=0, mh_replic=0, plot_priors=0, nograph, analytic_derivation$options);\n"
end

function ad_observations(context, case)
    nobs = Int(get(Dict(ad_settings(case)), :nobs, 0))
    varobs = context.work.observed_variables
    undated = Undated(typemin(Int))
    return AD.get_transposed_data!(context, case.data, AD.EstimationOptions().data, varobs, undated, undated, nobs), varobs
end

function ad_set_options!(context; options...)
    o = context.work.likelihood
    context.work.likelihood = AD.LikelihoodOptions(; (k => getfield(o, k) for k in fieldnames(AD.LikelihoodOptions) if !haskey(options, k))..., options...)
    return context
end

# the objective with its derivatives in MATLAB's order of the parameters, for data with missing observations too
function ad_objective(context, observations, varobs, mode)
    ep = context.work.estimated_parameters
    perm = AD.matlab_parameter_order(ep)
    iperm = invperm(perm)
    start = AD.mode_search_steady_state_start(context)
    f = if any(ismissing, observations)
        # newrat_objective doesn't accept missing observations: the same steps
        ssws = AD.SSWs(context, observations, varobs)
        function (x; hessian = :none)
            AD.reset_steady_state_start!(context, start)
            fval = -AD.loglikelihood(x, context, observations, ssws) - AD.logpriordensity(x, ep)
            r = AD.likelihood_derivatives(context, x, observations, ssws; hessian = hessian == :opg ? :none : hessian, mode = mode, steady_state_start = start)
            d, d2 = AD.prior_derivatives(ep, x)
            H = hessian == :none ? zeros(0, 0) : hessian == :opg ? r.scores'*r.scores + d*d' : hessian == :asymptotic ? -r.hessian : r.hessian - Diagonal(d2)
            return fval, 0, 0.0, r.gradient - d, H
        end
    else
        AD.analytic_objective(context, observations, varobs; mode = mode, steady_state_start = start)
    end
    return function (x; hessian = :none)
        fval, info1, _, g, H = f(x[iperm]; hessian = hessian)
        return (fval = fval, info = info1, gradient = g[perm], H = isempty(H) ? H : H[perm, perm])
    end
end

const AD_SEARCHES = [NamedTuple{(:name, :model, :defines, :command)}(Tuple(String.(strip.(split(l, '|'))))) for l in ad_lines("searches.txt")]
const AD_SEARCH_FX = Dict((String(f[1]), String(f[2])) => parse.(Float64, f[3:end]) for f in (split(l, ',') for l in ad_lines("searches.csv")))
# MATLAB's evaluations of a search, and evaluation => (gradient, lower triangle of the Hessian)
function ad_trace(name)
    rows = [parse.(Float64, split(l, ',')) for l in ad_lines("trace_$name.csv")]
    n = length(rows[1]) - 4
    derivs = Dict(Int(r[1]) => (r[2:n+1], r[n+2:end]) for r in (parse.(Float64, split(l, ',')) for l in ad_lines("derivs_$name.csv")))
    return [r[2:n+1] for r in rows], [r[n+2] for r in rows], [Int(r[n+3]) for r in rows], [r[n+4] for r in rows], derivs
end
const AD_REPLAY_TOL = 1e-9
const AD_OSR_CASES = [NamedTuple{(:name, :model, :defines, :commands)}(Tuple(String.(strip.(split(l, '|'; limit = 4))))) for l in ad_lines("osr_cases.txt")]
const AD_OSR_FX = Dict(Tuple(String.(f[1:n])) => parse.(Float64, f[n+1:end])
                       for (f, n) in ((f, f[2] in ("optimum", "search") ? 2 : 3) for f in (split(l, ',') for l in ad_lines("osr.csv"))))

@testset "analytic_derivation" begin
    @testset "fixed points: $(case.name)" for case in AD_CASES
        ad_run(ad_text(case)) do context
            fx(key...) = AD_FX[(case.name, string.(key)...)]
            settings = Dict(ad_settings(case))
            haskey(settings, :riccati_tol) && ad_set_options!(context; riccati_tol = settings[:riccati_tol])
            observations, varobs = ad_observations(context, case)
            # analytic_derivation_mode after the command, as dynare_estimation_init.m. Smets and Wouters: three parameters have no value, and
            # MATLAB takes NaN - NaN for a parameter that the steady state changes: mode -2, finite differences. Here the derivatives stay exact
            @test only(fx("mode_after_init")) == (case.model == "fs2000" ? 0 : -2)
            @test AD.current_analytic_derivation(context).mode == (case.model == "nkm" ? -2 : 0)
            gaps = Dict{String, Float64}()
            for point in 1:parse(Int, case.points)
                x = fx("x", point)
                fval = fx("fval", point)
                k = 1
                for mode in parse.(Int, split(case.modes))
                    f = ad_objective(context, observations, varobs, mode)
                    for hessian in ["none"; split(case.hessians)]
                        r = f(x; hessian = Symbol(hessian))
                        @test r.info == 0
                        # (with a Hessian the gradient comes from MATLAB's recursions, without one from the pass back)
                        k += 1
                        gaps["fval"] = max(get(gaps, "fval", 0.0), ad_gap(r.fval, fval[k]), ad_gap(r.fval, fval[1]))
                        gaps["gradient $mode"] = max(get(gaps, "gradient $mode", 0.0), ad_gap(r.gradient, fx("gradient", point, mode)))
                        hessian == "none" && continue
                        g = ad_hessian_gap(r.H, ad_symmetric(fx(hessian, point, mode), length(x)))
                        gaps["$hessian $mode"] = max(get(gaps, "$hessian $mode", 0.0), g)
                    end
                end
            end
            println(rpad("  $(case.name)", 28), join(("$k $(round(v, sigdigits = 2))" for (k, v) in sort!(collect(gaps))), ", "))
            for (k, v) in gaps
                @test v <= (k == "fval" ? 1e-9 : startswith(k, "gradient") ? 1e-7 : 1e-6)
            end
        end
    end

    # the gradient and the full Hessian against finite differences of Dynare.jl's own likelihood and gradient (README.md for the bounds)
    @testset "against finite differences: $name" for name in ("fs2000_deep_full_filter", "fs2000_missing", "fs2000_no_corr_me", "nkm_me", "sw2007")
        case = name == "fs2000_no_corr_me" ?
               # a calibrated correlation of the measurement errors: MATLAB's gradient is wrong there (checks.txt)
               (name = name, model = "fs2000", defines = "NO_CORR_ME=1", data = "fs2000_data.csv", settings = "nobs=100") :
               only(c for c in AD_CASES if c.name == name)
        ad_run(ad_text(case)) do context
            ad_set_options!(context; riccati_tol = -1.0)     # the switch to the steady-state filter makes the likelihood jump
            observations, varobs = ad_observations(context, case)
            f = ad_objective(context, observations, varobs, AD.current_analytic_derivation(context).mode)
            perm = AD.matlab_parameter_order(context.work.estimated_parameters)
            x = Float64.(AD.get_initial_value_or_mean(context = context))[perm]
            r = f(x; hessian = :full)
            step(k) = 1e-4*max(abs(x[k]), 1e-2)
            function difference(g, k)
                D(h) = (y = copy(x); y[k] = x[k] + h; a = g(y); y[k] = x[k] - h; (a - g(y))/2h)
                return (4*D(step(k)/2) - D(step(k)))/3
            end
            gap = maximum(abs(r.gradient[k] - difference(y -> f(y).fval, k))/max(1, abs(r.gradient[k]), 1e-10*abs(r.fval)/step(k)) for k in eachindex(x))
            columns = name == "sw2007" ? (1:9:36) : eachindex(x)
            s = sqrt.(abs.(diag(r.H)))
            hgap = maximum(maximum(abs.(r.H[:, k] - difference(y -> f(y).gradient, k))./(s*s[k])) for k in columns)
            @printf("  %-26s gradient %.1e, full Hessian %.1e\n", name, gap, hgap)
            @test gap <= 1e-5
            # the second derivatives of mode -2 are finite differences with steps of 2.5e-3 times the parameter (hessian_sparse.m)
            @test hgap <= (startswith(name, "nkm") ? 1e-3 : 1e-5)
        end
    end

    # a filter that reaches its steady state before the end of the presample: MATLAB counts the rest of the presample in the gradient (checks.txt)
    @testset "presample = 60" begin
        case = (name = "fs2000_presample60", model = "fs2000", defines = "", data = "fs2000_data.csv", settings = "nobs=100 presample=60")
        ad_run(ad_text(case)) do context
            observations, varobs = ad_observations(context, case)
            ep = context.work.estimated_parameters
            x = Float64.(AD.get_initial_value_or_mean(context = context))
            ssws = AD.SSWs(context, observations, varobs)
            r = map((1e-3, -1.0)) do riccati_tol
                ad_set_options!(context; riccati_tol = riccati_tol)
                loglik = AD.loglikelihood(x, context, observations, ssws)
                d = AD.likelihood_derivatives(context, x, observations, ssws; hessian = :asymptotic)
                @test (ssws.steady_state_start[] <= 60) == (riccati_tol > 0)
                @test ad_gap(d.loglik, loglik) <= 1e-9        # the filter with derivatives is the filter of the likelihood
                @test size(d.scores) == (40, length(x)) && ad_gap(vec(sum(d.scores; dims = 1)), d.gradient) <= 1e-9
                d
            end
            # the steady-state filter with this large riccati_tol is an approximation (4e-3 for the gradient); MATLAB's fault changes it by 1.3
            @test ad_gap(r[1].gradient, r[2].gradient) <= 2e-2
            @test ad_hessian_gap(r[1].hessian, r[2].hessian) <= 2e-2
        end
    end

    @testset "mode searches: $(search.name)" for search in AD_SEARCHES
        points, values, info1, info4, derivs = ad_trace(search.name)
        fx(q) = AD_SEARCH_FX[(search.name, q)]
        n = length(points[1])
        newrat = occursin("newrat", search.name)
        maxiter = (m = match(r"'MaxIter', (\d+)", search.command); m === nothing ? 1000 : parse(Int, m[1]))
        # 1. the replay: Julia's optimizer with MATLAB's values and derivatives must ask for MATLAB's points in order. The first gradient is an output of
        # the first evaluation, every other one a further evaluation of MATLAB
        requested = Vector{Float64}[]
        take(x) = (push!(requested, copy(x)); min(length(requested), length(points)))
        f(x) = (k = take(x); (values[k], info1[k], info4[k], Float64[]))
        first_gradient = true
        function derivatives(x)
            k = first_gradient ? 1 : take(x)
            first_gradient = false
            g, h = derivs[k]
            return g, isempty(h) ? zeros(0, 0) : ad_symmetric(h, n), info1[k] == 0
        end
        res = newrat ?
              AD.newrat(f, points[1], hcat(fx("lb"), fx("ub")), AD.newrat_options_from_optim("'MaxIter',$maxiter"; analytic_derivation = true); derivatives = derivatives) :
              AD.csminwel1(f, points[1], AD.CsminwelOptions(nit = maxiter); gradient = x -> ((g, _, ok) = derivatives(x); (g, !ok)))
        @test length(requested) == length(points)
        gap = maximum(ad_gap(a, b) for (a, b) in zip(requested, points))
        @test gap <= AD_REPLAY_TOL
        @test ad_gap(res.x, fx("x")) <= AD_REPLAY_TOL
        @test ad_gap(res.fval, only(fx("fval"))) <= AD_REPLAY_TOL
        @test (res.iterations, res.fcount) == (only(fx("iterations")), only(fx("fcount")))
        @test (newrat ? res.exitflag : res.retcode) == only(fx("exitflag"))
        # 2. the estimation command
        text = join("@#define $(replace(d, "=" => " = "))\n" for d in split(search.defines))*
               "@#define COMMAND = \"analytic_derivation, $(search.command)\"\n"*read(joinpath(AD_DIR, search.model*".mod"), String)
        ad_run(text) do context
            results = context.results.model_results[1].estimation
            ep = context.work.estimated_parameters
            perm = AD.matlab_parameter_order(ep)
            mode = Float64.(results.posterior_mode)[perm]
            sd = results.posterior_mode_std[perm]
            H = inv(results.posterior_mode_covariance[perm, perm])
            laplace = results.marginal_density["LaplaceApproximation"]
            observed = context.work.observed_variables
            g = (x = maximum(abs.(mode - fx("x"))./fx("std")), h = ad_hessian_gap(H, ad_symmetric(fx("hh"), n)), sd = ad_gap(sd, fx("std")),
                 laplace = abs(laplace - only(fx("laplace"))))
            stopped = newrat && maxiter < 1000
            @printf("  %-28s replay %.1e (%d evaluations)", search.name, gap, length(points))
            stopped ? println() :
                @printf("; the command: mode %.1e standard deviations from MATLAB's, Hessian %.1e, sd %.1e, Laplace %.1e\n", g.x, g.h, g.sd, g.laplace)
            # the end of Dynare.jl's own search, with the tolerances of ../hessian for the command; not where newrat is stopped after two iterations: its
            # univariate steps are finite differences, whose rounding errors decide where these are
            if !stopped
                @test g.x <= 1e-2
                @test g.sd <= 1e-2
                @test g.laplace <= 1e-2
            end
        end
    end

    @testset "osr: $(case.name)" for case in AD_OSR_CASES
        fx(q...) = AD_OSR_FX[(case.name, string.(q)...)]
        defines = join("@#define $(replace(d, "=" => " = "))\n" for d in split(case.defines))
        file = case.model == "osr_example" ? joinpath(AD_PARITY, "osr", "osr_example.mod") : joinpath(AD_DIR, case.model*".mod")
        ad_run(defines*read(file, String)*"\n"*case.commands*"\n") do context
            D = Dynare
            state = D.osr_state(context)
            result = context.results.model_results[1].osr
            names = D.get_parameter(context.symboltable)[state.parameters]
            n = length(names)
            options = D.StochSimulOptions(Dict{String, Any}("order" => 1))
            context.work.params[state.parameters] = fx("x", 1)
            D.compute_steady_state!(context)
            f = D.osr_objective(context, options)
            g = D.osr_gradient(context, options, state.analytic_derivation_mode)
            variables = sort(unique(state.variables))
            W = state.weights[variables, variables]
            gaps = zeros(3)
            for point in 1:3
                x = fx("x", point)
                plain, analytic = fx("loss", point)
                loss, info1, _, _ = f(x)
                @test info1 == 0
                gaps[1] = max(gaps[1], ad_gap(loss, plain))
                gradient, bad = g(x)
                @test !bad
                # MATLAB's objective with the option has the products of the steady states too (README.md): its difference, and that of its gradient
                ys = context.results.model_results[1].trends.endogenous_steady_state
                m = ys[variables]
                d = D.params_derivs(context, Vector{Int}(state.parameters))
                dm = d.dYss[invperm(d.order_var)[variables], :]
                gaps[2] = max(gaps[2], ad_gap(loss + m'*W*m, analytic))
                gaps[3] = max(gaps[3], ad_gap(gradient + [dm[:, k]'*W*m + m'*W*dm[:, k] for k in 1:n], fx("gradient", point)))
            end
            @test gaps[1] <= 1e-9
            @test gaps[2] <= 1e-9
            @test gaps[3] <= 1e-7
            @test result.error_indicator == 0
            end_gap = ad_gap(collect(Float64, values(result.optim_params)), fx("optimum"))
            @printf("  %-16s loss %.1e, MATLAB's loss with the option %.1e, gradient %.1e; the search: %d iterations, %d evaluations (MATLAB %d, %d), optimum %.1e\n",
                    case.name, gaps..., result.optimization_info.iterations, result.optimization_info.funcCount, fx("search")[1:2]..., end_gap)
            # the search of the command: the objective at its end (osr_level: MATLAB minimizes another one)
            case.name == "osr_level" || @test ad_gap(result.objective_function, fx("loss", 3)[1]) <= 1e-7
        end
    end

    @testset "options and errors" begin
        estimation(options; model = "fs2000", defines = "", data = "fs2000_data.csv", before = "") =
            ad_run(identity, ad_model(model, defines)*before*"estimation(order=1, datafile='$data', mh_replic=0, plot_priors=0, nograph, nobs=60, analytic_derivation, $options);\n")
        stopped(message, options; kwargs...) = @test_throws message estimation(options; kwargs...)
        stopped("analytic derivation is incompatible with diffuse filter", "mode_compute=4, diffuse_filter")
        stopped("The analytic_derivation and loglinear options are not compatible", "mode_compute=4, loglinear")
        stopped("analytic_derivation with lik_init = 5 is not supported", "mode_compute=4, lik_init=5")
        stopped("analytic_derivation with lik_init = 4 is not supported", "mode_compute=4, lik_init=4")
        stopped("needs the univariate filter (kalman_algo = 2)", "mode_compute=4"; data = "fs2000_missing_data.csv")
        stopped("newrat: analytic_derivation is incompatible with numerical Hessian", "mode_compute=5, optim=('Hessian', 1)")
        stopped("isn't available for heteroskedastic_filter", "mode_compute=4, heteroskedastic_filter"; before = "heteroskedastic_shocks; var e_a; periods 5; scales 2; end;\n")
        # the option holds for its command alone
        context = estimation("mode_compute=0")
        command(options...) = AD.estimation!(context, Dict{String, Any}("options" => Dict{String, Any}("datafile" => joinpath(AD_DIR, "fs2000_data.csv"), "nobs" => 60,
                              "mh_replic" => 0, "plot_priors" => 0, "nograph" => true, "mode_compute" => 4, "analytic_derivation" => true, options...)))
        @test_throws "analytic_derivation_mode = -1 is not supported with a mode search" command("analytic_derivation_mode" => -1)
        @test_throws "analytic_derivation_mode = 3: the modes are" command("analytic_derivation_mode" => 3)
        context = estimation("mode_compute=0")
        @test AD.current_analytic_derivation(context) == AD.AnalyticDerivation(0)
        context = ad_run(identity, ad_model("fs2000", "")*"estimation(order=1, datafile='fs2000_data.csv', mh_replic=0, plot_priors=0, nograph, nobs=60, mode_compute=0, analytic_derivation);\n"*
                                   "estimation(order=1, datafile='fs2000_data.csv', mh_replic=0, plot_priors=0, nograph, nobs=60, mode_compute=0);\n")
        @test AD.current_analytic_derivation(context) === nothing
        # an optimizer that uses no gradient: the Hessian after it is the analytic one all the same (dynare_estimation_1.m)
        context = estimation("mode_compute=8, optim=('MaxIter', 5)")
        results = context.results.model_results[1].estimation
        varobs = context.work.observed_variables
        undated = Undated(typemin(Int))
        observations = AD.get_transposed_data!(context, joinpath(AD_DIR, "fs2000_data.csv"), AD.EstimationOptions().data, varobs, undated, undated, 60)
        H = AD.analytic_objective(context, observations, varobs)(Float64.(results.posterior_mode); hessian = :full)[5]
        @test ad_hessian_gap(inv(results.posterior_mode_covariance), H) <= 1e-6
        # SolvOpt takes the gradient, as in MATLAB (parity: ../solvopt_gradient)
        context = estimation("mode_compute=101, optim=('MaxIter', 3)")
        search = only(AD.estimation_optimization_info(context))
        @test (search.algorithm, search.iterations, search.exitflag) == (101, 3, -9)
        # osr
        osr(options) = ad_run(identity, read(joinpath(AD_PARITY, "osr", "osr_example.mod"), String)*
                                        "\noptim_weights; inflation 1; y 1; end; osr_params gammax0 gammac0; osr(order=1, irf=0, analytic_derivation, $options);\n")
        # SolvOpt with the gradient: the optimum of the case osr_kronecker, the same problem
        context = osr("opt_algo=101, silent_optimizer")
        result = context.results.model_results[1].osr
        @test result.optimization_info.exitflag == 1
        @test ad_gap(result.objective_function, AD_OSR_FX[("osr_kronecker", "loss", "3")][1]) <= 1e-7
        @test_throws "osr: analytic_derivation_mode = 3" osr("analytic_derivation_mode=3")
        # (the preprocessor doesn't accept loglinear in osr)
        context = osr("silent_optimizer")
        @test_throws "loglinear is not supported by Dynare.jl with analytic_derivation" AD.osr!(context, Dict{String, Any}("options" =>
            Dict{String, Any}("order" => 1, "irf" => 0, "loglinear" => true)))
    end
end
