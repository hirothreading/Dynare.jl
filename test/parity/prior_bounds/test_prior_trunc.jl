# Parity test against MATLAB Dynare 7.2: the option prior_trunc of the estimation command, and the bounds that the check of the
# starting values, the mode search, the Hessian after it, mode_check and the MCMC use. Dynare.jl:
# src/estimation/generalized_priors.jl (mode_search_bounds, mcmc_prior_bounds). Fixtures: make_fixtures_trunc.m, README_trunc.md.
# Tolerance: |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|).
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @printf
using Test

const PT_DIR = @__DIR__
const PT_TOL = 1e-9
const PT_INPUTS = [joinpath(PT_DIR, f) for f in ("pb_model.inc", "pt_small.mod", "pb_sw2007.mod", "pb_nkm.mod",
                   "../priors_shocks/ps_model.inc", "../occbin_nkm/NKM_common.inc", "../covariance_checks/cc_data.csv",
                   "../sw2007/usmodel_data.csv", "../occbin_nkm/nkm_data.csv")]

pt_gap(julia, matlab) = isequal(julia, matlab) || julia == matlab ? 0.0 :
                        isfinite(matlab) ? abs(julia - matlab) / max(1.0, abs(matlab)) : Inf
pt_clean(s) = strip(replace(replace(s, '"' => '\''), r"\s+" => " "))
pt_fixture(file, types) = [(; (k => (v = getproperty(r, k); ismissing(v) ? "" : v) for k in propertynames(r))...)
                           for r in CSV.File(joinpath(PT_DIR, file); comment = "#", stringtype = String, types = types)]
const PT_ROWS = pt_fixture("fixtures_trunc.csv", Dict(:model => String, :trunc => String, :point => String, :quantity => String,
                                                      :name => String, :value => Float64))
const PT_CASES = pt_fixture("fixtures_trunc_cases.csv", Dict(:text => String))
const PT_REPLAY = pt_fixture("fixtures_trunc_replay.csv", Dict(:case => String, :kind => String, :index => Int, :values => String))
const PT_TABLE = Dict((r.model, r.trunc, r.point, r.quantity, r.name) => r.value for r in PT_ROWS)

pt_names(ep) = Dynare.matlab_parameter_name.(Dynare.get_parameter_names(ep))
pt_option(trunc) = trunc == "default" ? "" : ", prior_trunc=$trunc"

# runs `text` as a .mod file in a temporary folder: (context or nothing, error message)
function pt_run(name, text)
    mktempdir() do tmp
        foreach(f -> cp(f, joinpath(tmp, basename(f))), PT_INPUTS)
        write(joinpath(tmp, name * ".mod"), text)
        open(joinpath(tmp, "out.txt"), "w") do io
            redirect_stdout(io) do
                try
                    Base.CoreLogging.with_logger(() -> cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp), Base.CoreLogging.NullLogger()), ""
                catch e
                    nothing, String(pt_clean(sprint(showerror, e)))
                end
            end
        end
    end
end

function pt_cases()
    cases = Pair{String, Vector{String}}[]
    for l in eachline(joinpath(PT_DIR, "cases_trunc.txt"))
        if startswith(l, "===")
            push!(cases, String(strip(split(l[4:end], '|')[1])) => String[])
        elseif !startswith(l, "#") && !isempty(strip(l))
            push!(cases[end][2], replace(l, r"^EST\((.*)\);$" => m -> (o = m[5:end-2];
                "estimation(datafile='cc_data.csv', mode_compute=0, mh_replic=0, nograph, plot_priors=0" * (o == "" ? "" : ", $o") * ");")))
        end
    end
    return cases
end

pt_init(names, x) = "estimated_params_init;\n" * join(["$n, $v;\n" for (n, v) in zip(names, x)]) * "end;\n"

@testset "prior_trunc (MATLAB Dynare 7.2)" begin
    D = Dynare
    models = (("pt_small", "cc_data.csv", 0), ("pb_sw2007", "usmodel_data.csv", 0), ("pb_nkm", "nkm_data.csv", 120))

    @testset "$model: bounds, objective, proposals" for (model, datafile, nobs) in models
        fx(trunc, point, quantity, name = "") = PT_TABLE[(model, trunc, point, quantity, name)]
        c, msg = pt_run(model, read(joinpath(PT_DIR, model * ".mod"), String))
        c === nothing && println(msg)
        @test c isa D.Context
        ep = c.work.estimated_parameters
        names = pt_names(ep)
        perm = D.matlab_parameter_order(ep)
        iperm = invperm(perm)
        D.set_riccati_tol!(c, -1)
        model == "pb_nkm" && D.set_occbin_likelihood_trap!(c, false)
        varobs = c.work.observed_variables
        u = D.Undated(typemin(Int))
        Y = D.get_transposed_data!(c, joinpath(dirname(only(f for f in PT_INPUTS if basename(f) == datafile)), datafile),
                                   D.EstimationOptions().data, varobs, u, u, nobs)
        points = unique(r.point for r in PT_ROWS if r.model == model && r.quantity == "param")
        for trunc in ("default", "0", "0.05")
            trunc == "default" || (c.workspaces[:prior_trunc] = parse(Float64, trunc))
            @test D.current_prior_trunc(c) == fx(trunc, "", "prior_trunc")
            worst = 0.0
            for (set, (lb, ub)) in ("search" => D.mode_search_bounds(c), "sampler" => D.mcmc_prior_bounds(c)), (k, n) in enumerate(names)
                g = max(pt_gap(lb[k], fx(trunc, set, "lb", n)), pt_gap(ub[k], fx(trunc, set, "ub", n)))
                worst = max(worst, g)
                @test g <= PT_TOL
            end
            f = D.newrat_objective(c, Y, varobs)
            gf = 0.0
            for point in points
                x = [fx("", point, "param", n) for n in names]
                fval, code, info4, _ = f(x)
                matlab = fx(trunc, point, "search fval")
                gf = max(gf, pt_gap(fval, matlab), pt_gap(info4, fx(trunc, point, "search info4")))
                @test code == fx(trunc, point, "search info1")
                @test pt_gap(fval, matlab) <= PT_TOL
                @test pt_gap(info4, fx(trunc, point, "search info4")) <= PT_TOL
            end
            @printf("  %s, prior_trunc %s: largest gaps bounds %.1e, objective and penalty %.1e\n", model, trunc, worst, gf)
        end

        # the MCMC with MATLAB's random numbers: the same proposals rejected outside the bounds, the same draws
        for case in unique(r.case for r in PT_REPLAY if startswith(r.case, model * " "))
            trunc = split(case)[2]
            c.workspaces[:prior_trunc] = trunc == "default" ? 0.0 : parse(Float64, trunc)
            rows(kind) = [parse.(Float64, split(r.values)) for r in sort([r for r in PT_REPLAY if r.case == case && r.kind == kind], by = r -> r.index)]
            one(kind) = only(rows(kind))
            s = D.mh_setup(c, Y, varobs)
            # the bounds that posterior_sampler_iteration.m used, and those of the initial points
            @test all(pt_gap.(s.proposal_bounds[1], one("lb")) .<= PT_TOL) && all(pt_gap.(s.proposal_bounds[2], one("ub")) .<= PT_TOL)
            @test all(pt_gap.(s.lb, one("initial_lb")) .<= PT_TOL) && all(pt_gap.(s.ub, one("initial_ub")) .<= PT_TOL)
            n = length(perm)
            invhess = D.mcmc_jumping_covariance(nothing, ep, "prior_variance")[perm, perm]
            @test maximum(abs.(invhess .- reshape(one("invhess"), n, n))) <= PT_TOL
            proposals = reduce(hcat, rows("proposal"))
            uniforms = filter(!isnan, proposals[2, :])
            normals = Matrix(reduce(hcat, rows("normals")))
            rng = D.MHReplayRandom(normals, uniforms)
            trace = Tuple{Float64, Float64}[]
            options = D.MHOptions(replic = Int(only(one("replic"))), nblck = 2, jscale = only(one("jscale")),
                                  init_scale_factor = only(one("init_scale")))
            chains = D.rwmh_sampler(s.logpost, one("start"), invhess, s.lb, s.ub; proposal_bounds = s.proposal_bounds,
                                    options = options, rng = rng, trace = trace)
            @test rng.iuniform == length(uniforms)
            lp = first.(trace)
            @test isinf.(lp) == isinf.(proposals[1, :])
            finite = isfinite.(lp) .& isfinite.(proposals[1, :])
            gap, k = findmax(pt_gap.(lp[finite], proposals[1, finite]))
            @test gap <= PT_TOL
            draws = maximum(maximum(pt_gap.(chains.logpost[:, b], rows("logpost")[b])) for b in 1:2)
            @test draws <= PT_TOL
            @test all(maximum(pt_gap.(chains.draws[end, :, b], rows("last")[b])) <= PT_TOL for b in 1:2)
            @printf("  MCMC %s: %d proposals, %d without likelihood; largest gaps %.1e (proposals, at log posterior %.6g), %.1e (draws)\n",
                    case, length(lp), count(isinf, lp), gap, proposals[1, finite][k], draws)
        end
    end

    @testset "starting values: $name" for (name, lines) in pt_cases()
        c, msg = pt_run("t_$name", join(["@#include \"pb_model.inc\""; lines], "\n") * "\n")
        status, message = (only(r.text for r in PT_CASES if r.case == name && r.quantity == q) for q in ("status", "message"))
        @test (c === nothing ? "error" : "ok") == status
        @test status == "ok" ? msg == "" : occursin(message, msg)
        status == "ok" || occursin(message, msg) || println("  $name\n    MATLAB $message\n    Julia  $msg")
    end

    @testset "starting values: $model, $trunc" for (model, datafile, nobs) in models[2:3], trunc in ("default", "0", "0.05")
        n = nobs == 0 ? "" : ", nobs=$nobs"
        c, msg = pt_run("t_$model", "@#include \"$model.mod\"\nestimation(datafile='$datafile'$n, mode_compute=0, mh_replic=0, nograph, plot_priors=0$(pt_option(trunc)));\n")
        status, message = (only(r.text for r in PT_CASES if r.case == "$model $trunc" && r.quantity == q) for q in ("status", "message"))
        @test (c === nothing ? "error" : "ok") == status
        @test status == "ok" ? msg == "" : occursin(message, msg)
        status == "ok" || occursin(message, msg) || println("  $model $trunc\n    MATLAB $message\n    Julia  $msg")
    end

    @testset "estimation command: mode_compute = $mc, prior_trunc $trunc" for mc in (5, 4), trunc in ("default", "0", "0.05")
        point = "mode$mc"
        fx(quantity, name = "") = PT_TABLE[("pt_small", trunc, point, quantity, name)]
        names = [r.name for r in PT_ROWS if r.model == "pt_small" && r.trunc == trunc && r.quantity == "start"]
        x0 = [PT_TABLE[("pt_small", trunc, "", "start", n)] for n in names]
        c, msg = pt_run("t_mode", """
            @#include "pt_small.mod"
            $(pt_init(names, x0))
            options_.riccati_tol = -1;
            estimation(datafile='cc_data.csv', mode_compute=$mc, mh_replic=0, mode_check, nograph, plot_priors=0$(pt_option(trunc)));
            """)
        c === nothing && println(msg)
        @test c isa D.Context
        c isa D.Context || continue
        ep = c.work.estimated_parameters
        perm = D.matlab_parameter_order(ep)
        res = c.results.model_results[1].estimation
        lb, ub = D.mode_search_bounds(c)
        @test all(lb .<= res.posterior_mode .<= ub)
        xm = [fx("x", n) for n in names]
        fj = res.posterior_mode[perm]
        varobs = c.work.observed_variables
        u = D.Undated(typemin(Int))
        Y = D.get_transposed_data!(c, joinpath(PT_DIR, "..", "covariance_checks", "cc_data.csv"), D.EstimationOptions().data, varobs, u, u, 0)
        start = D.mode_search_steady_state_start(c)
        objective = D.bounded_minus_log_posterior(c, Y, varobs, start)
        fval = objective(xm[invperm(perm)])
        @printf("  mode_compute %d, prior_trunc %s: Julia %.12g, MATLAB %.12g, end points differ by %.1e\n", mc, trunc,
                objective(res.posterior_mode), fx("fval"), maximum(abs.(fj .- xm)))
        @test pt_gap(fval, fx("fval")) <= PT_TOL
        # the Hessian at MATLAB's end point: infinite and NaN in the same places
        H = D.dynare_hessian(objective, xm[invperm(perm)])[perm, perm]
        Hm = reshape([fx("hh", string(i)) for i in 1:length(xm)^2], length(xm), length(xm))
        @test isfinite.(H) == isfinite.(Hm)
        @test isnan.(H) == isnan.(Hm)
        s = [isfinite(h) ? sqrt(abs(h)) : 1.0 for h in diag(Hm)]
        k = isfinite.(H) .& isfinite.(Hm)
        @test maximum((abs.(H .- Hm) ./ (s * s'))[k]) <= 1e-6      # the tolerance of ../newrat_sw2007
        # no standard deviations then, nor a Laplace approximation
        @test isnan(fx("laplace")) && isnan(res.marginal_density["LaplaceApproximation"])
        @test all(isnan, res.posterior_mode_covariance) == all(isnan(fx("variance", string(i))) for i in 1:length(xm)^2)
        if mc == 5
            # mode_check.m at MATLAB's mode
            r = D.mode_check(c, xm[invperm(perm)], Y, varobs; display = false)
            worst = 0.0
            for (k, n) in enumerate(names)
                j = perm[k]
                m = length([1 for r in PT_ROWS if r.trunc == trunc && startswith(r.point, "mode_check") && r.quantity == "z" && r.name == n])
                @test length(r.grid[j]) == m
                for i in 1:min(m, length(r.grid[j])), (q, v) in ("z" => r.grid[j][i], "logpost" => r.log_posterior[j][i], "loglik" => r.log_likelihood_kernel[j][i])
                    g = pt_gap(v, PT_TABLE[("pt_small", trunc, "mode_check $i", q, n)])
                    worst = max(worst, g)
                    @test g <= PT_TOL
                end
            end
            @printf("  mode_check, prior_trunc %s: largest gap %.1e\n", trunc, worst)
        end
    end

    @testset "MCMC of the estimation command, prior_trunc = 0.05" begin
        c, msg = pt_run("t_mcmc", """
            @#include "pt_small.mod"
            estimation(datafile='cc_data.csv', mode_compute=5, mh_replic=500, mh_nblocks=2, mcmc_jumping_covariance=prior_variance,
                       mh_jscale=0.4, nodiagnostic, nograph, plot_priors=0, prior_trunc=0.05);
            """)
        c === nothing && println(msg)
        @test c isa D.Context
        lb, ub = D.mode_search_bounds(c)
        perm = D.matlab_parameter_order(c.work.estimated_parameters)
        draws = c.results.model_results[1].estimation.mh_chains.draws
        @test all(lb[perm][k] <= minimum(draws[:, k, :]) && maximum(draws[:, k, :]) <= ub[perm][k] for k in eachindex(perm))
    end
end
