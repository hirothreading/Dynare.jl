# Parity test against MATLAB Dynare 7.2: the rank condition of Blanchard and Kahn (error 5 of
# matlab/stochastic_solver/dyn_first_order_solver.m: rcond(Z22) < 1e-9) in stoch_simul, check, osr's failure codes, the estimation
# command and the objectives of the estimation (NKM with its OccBin constraint, both filters; Smets and Wouters 2007). Fixtures and
# how they were made: README.md here.
# Tolerance: |Julia - MATLAB| <= 1e-9 max(1, |MATLAB|) for every number; codes and messages exactly.
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @printf
using Test

const RC_DIR = @__DIR__
const RC_TOL = 1e-9
# no point has a reciprocal condition number between these bounds: rounding decides nowhere (1e-9 is MATLAB's threshold)
const RC_BELOW, RC_ABOVE = 1e-11, 1e-7

rc_gap(julia, matlab) = julia == matlab ? 0.0 : abs(julia - matlab) / max(1.0, abs(matlab))
rc_quiet(f) = redirect_stdout(f, devnull)

const RC_FX = [(model = r.model, point = r.point, quantity = r.quantity, name = coalesce(r.name, ""), value = r.value)
               for r in CSV.File(joinpath(RC_DIR, "fixtures.csv"); comment = "#", stringtype = String,
                                 types = Dict(:value => Float64, :name => String))]
const RC_MESSAGES = Dict((r.model, r.point, r.command) => coalesce(r.message, "")
                         for r in CSV.File(joinpath(RC_DIR, "messages.csv"); comment = "#", stringtype = String, types = Dict(:message => String)))
rc_points(model) = unique(r.point for r in RC_FX if r.model == model)
rc_rows(model, point, quantity) = [r for r in RC_FX if r.model == model && r.point == point && r.quantity == quantity]
rc_rows_all(model, point) = [r for r in RC_FX if r.model == model && r.point == point]
rc_value(model, point, quantity) = only(rc_rows(model, point, quantity)).value

function rc_dynare(name, text, args...; files = String[])
    mktempdir() do tmp
        foreach(f -> cp(f, joinpath(tmp, basename(f))), files)
        write(joinpath(tmp, name * ".mod"), text)
        return rc_quiet(() -> cd(() -> dynare(joinpath(tmp, name * ".mod"), args..., "stoponerror"), tmp))
    end
end

# `f()`: (its value, "") or (nothing, the message of its error)
function rc_try(f)
    try
        return f(), ""
    catch e
        return nothing, sprint(showerror, e)
    end
end

function rc_replace(text, old, new)
    @assert count(old, text) == 1
    return replace(text, old => new)
end

# the largest residual of the first-order matrix equation f_- + f_0 G + f_+ G G = 0, relative to the size of its terms
function rc_residual(context)
    D = Dynare
    m = context.models[1]
    n = m.endogenous_nbr
    results = context.results.model_results[1]
    J = D.dynamic_jacobian_dense(context, Vector{Float64}(results.trends.endogenous_steady_state), Vector{Float64}(results.trends.exogenous_steady_state))
    G = zeros(n, n)
    G[:, m.i_bkwrd_b] = results.linearrationalexpectations.g1_1
    A, B, C = J[:, 1:n], J[:, n+1:2n], J[:, 2n+1:3n]
    return norm(A + B*G + C*G*G)/(norm(A) + norm(B*G) + norm(C)*norm(G)^2), norm(G)
end

const RC_NKM = joinpath(RC_DIR, "..", "occbin_nkm")
const RC_SW = joinpath(RC_DIR, "..", "sw2007")
# the models of make_fixtures.m: the prior of the persistence of a shock is wide enough for an explosive root
rc_nkm_text(filter) = rc_replace(read(joinpath(RC_NKM, "NKM_common.inc"), String), "rhos,,,,BETA_PDF,0.8,0.1;", "rhos,0.8,0,1.5,UNIFORM_PDF,,,0,1.5;") *
    "\noccbin_setup(likelihood_$(filter == "ivf" ? "inversion" : "piecewise_kalman")_filter);\n"
rc_sw_text() = rc_replace(rc_replace(read(joinpath(RC_SW, "sw2007_common.inc"), String), "crhoa,.9676 ,.01,.9999,BETA_PDF,0.5,0.20;", "crhoa,.9676,.01,1.5,UNIFORM_PDF,,,0,1.5;"),
                          "crpi,1.7985,1.0,3,NORMAL_PDF,1.5,0.25;", "crpi,1.7985,0.1,3,NORMAL_PDF,1.5,0.25;")

# the explosive process depends on an endogenous variable, with the coefficient `coupling`: rcond(Z22) is then small but not zero
rc_coupled(text, model, coupling) = model == "nkm" ? rc_replace(text, "rhos*s(-1)+sigs*epss", "rhos*s(-1)+sigs*epss+$coupling*(pigap-1)") :
                                                     rc_replace(text, "a = crhoa*a(-1)  + ea;", "a = crhoa*a(-1)  + ea + $coupling*pinf;")

function rc_objective(model, filter, coupling)
    D = Dynare
    text = model == "nkm" ? rc_nkm_text(filter) : rc_sw_text()
    context = rc_dynare("rcm_$(model)_$filter", coupling == "0" ? text : rc_coupled(text, model, coupling))
    varobs = context.work.observed_variables
    file, nobs = model == "nkm" ? (joinpath(RC_NKM, "nkm_data.csv"), 120) : (joinpath(RC_SW, "usmodel_data.csv"), 0)
    observations = D.get_transposed_data!(context, file, D.EstimationOptions().data, varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), nobs)
    names = D.matlab_parameter_name.(D.get_parameter_names(context.work.estimated_parameters))
    θ(point) = (rows = rc_rows(model, point, "param"); [only(r.value for r in rows if r.name == n) for n in names])
    return context, D.newrat_objective(context, observations, varobs), D.DSGELogPosteriorDensity(context, observations, varobs), θ
end

@testset verbose = true "rank condition (MATLAB Dynare 7.2)" begin
    D = Dynare

    @testset "the points are clearly on one side of MATLAB's threshold" begin
        rconds = [r.value for r in RC_FX if endswith(r.quantity, "rcond") && !isnan(r.value)]
        below, above = filter(<(1e-9), rconds), filter(>=(1e-9), rconds)
        @printf("  rcond(Z22): at most %.1e where the condition fails (%d values), at least %.1e where it holds (%d values)\n",
                maximum(below), length(below), minimum(above), length(above))
        @test maximum(below) < RC_BELOW
        @test minimum(above) > RC_ABOVE
    end

    @testset "$model" for model in ("rc_toy", "rc_scalar", "rc_nk")
        text = read(joinpath(RC_DIR, model == "rc_nk" ? "rc_nk.mod" : "rc_toy.mod"), String)
        context = model == "rc_scalar" ? rc_dynare("rc_toy", text, "-DSCALAR=1") : rc_dynare(model, text)
        params0 = copy(context.work.params)
        endogenous, exogenous = String.(D.get_endogenous(context.symboltable)), String.(D.get_exogenous(context.symboltable))
        @testset "$point" for point in rc_points(model)
            context.work.params .= params0
            for r in rc_rows(model, point, "param")
                context.work.params[context.symboltable[r.name].orderintype] = r.value
            end
            code = Int(rc_value(model, point, "info1"))
            message = RC_MESSAGES[(model, point, "stoch_simul")]
            options = D.StochSimulOptions(Dict{String, Any}("order" => 1, "irf" => 0, "nograph" => true, "noprint" => true))
            _, jmessage = rc_try(() -> rc_quiet(() -> D.stoch_simul!(context, Dict{String, Any}("options" => Dict{String, Any}("order" => 1, "irf" => 0, "nograph" => true, "noprint" => true)))))
            residual, size = rc_residual(context)
            @printf("  %-9s %-18s MATLAB info %d, rcond %.1e; Julia: %s; norm of the solution %.1e, residual %.1e\n", model, point, code,
                    rc_value(model, point, "rcond"), isempty(jmessage) ? "a solution" : first(jmessage, 90), size, residual)
            @test isempty(jmessage) == (code == 0)
            # the messages of the codes 3 and 4 are the solver's exceptions (test/parity/covariance_checks, known differences)
            code == 5 && @test occursin(message, jmessage)
            code == 3 && @test occursin("UnstableSystemException", jmessage)
            code == 4 && @test occursin("UndeterminateSystemException", jmessage)
            # the code as osr, the moments and the sensitivity analysis read it
            ws = D.StochSimulWs(context, 1).dynamicws
            jcode = try
                D.compute_stoch_simul!(context, ws, D.ComputeStochSimulWs(context), context.work.params, options; variance_decomposition = false)
                0
            catch e
                D.osr_failure(e, context, options)[1]
            end
            @test jcode == code
            # check: the rank condition, where the order condition holds
            if code in (0, 5)
                r = D.check_eigenvalues(context, Vector{Float64}(context.results.model_results[1].trends.endogenous_steady_state),
                                        Vector{Float64}(context.results.model_results[1].trends.exogenous_steady_state))
                @test r.n_explosive == r.n_forward
                @test r.full_rank == (code == 0)
            end
            # the values, unless the solution is so large that rounding errors reach its tenth digit
            if code == 0 && isempty(jmessage) && size < 1e4
                results = context.results.model_results[1].linearrationalexpectations
                states = endogenous[context.models[1].i_bkwrd_b]
                gap = 0.0
                for r in RC_FX
                    r.model == model && r.point == point && r.quantity in ("ghx", "ghu") || continue
                    v, c = split(r.name, ':')
                    i = findfirst(==(v), endogenous)
                    x = r.quantity == "ghx" ? results.g1_1[i, findfirst(==(c), states)] : results.g1_2[i, findfirst(==(c), exogenous)]
                    gap = max(gap, rc_gap(x, r.value))
                end
                @printf("  %-9s %-18s decision rule: largest gap %.1e\n", model, point, gap)
                @test gap <= RC_TOL
            end
        end
    end

    @testset "estimation: initial values where the rank condition fails" begin
        text = read(joinpath(RC_DIR, "rc_toy.mod"), String) * "\n" * read(joinpath(RC_DIR, "rc_est.inc"), String)
        context, message = rc_try(() -> rc_dynare("rc_estimation", text; files = [joinpath(RC_DIR, "rc_data.csv")]))
        println("  estimation: ", first(message, 200))
        @test context === nothing
        @test occursin(RC_MESSAGES[("rc_toy", "initial_values", "estimation")], message)
    end

    @testset "objective: $model, $filter, coupling $coupling" for (model, filter) in (("nkm", "pkf"), ("nkm", "ivf"), ("sw", "linear")), coupling in ("0", "1e-13", "0.5")
        context, f, density, θ = rc_objective(model, filter, coupling)
        finite, ngap = 0, 0.0
        points = [p for p in rc_points(model) if any(r -> r.quantity == "$(filter)_$(coupling)_info1", rc_rows_all(model, p))]
        for point in points
            code, penalty, value = (rc_value(model, point, "$(filter)_$(coupling)_$q") for q in ("info1", "info4", "fval"))
            fval, jcode, jpenalty, _ = f(θ(point))
            logpost = density(θ(point))     # what the samplers evaluate
            startswith(point, "random") || @printf("  %-4s %-7s %-5s %-14s MATLAB info %d, info(4) %.4g, fval %.10g; Julia info %d, info(4) %.4g, fval %.10g, log posterior %.10g\n",
                                                   model, filter, coupling, point, code, penalty, value, jcode, jpenalty, fval, logpost)
            @test jcode == code
            @test isfinite(value) ? rc_gap(fval, value) <= RC_TOL : fval == value
            @test isfinite(value) ? rc_gap(-logpost, value) <= RC_TOL : logpost == -Inf
            finite += isfinite(logpost) && !isfinite(value)
            # check: MATLAB's dr.full_rank is the same test of the same matrix (task = 1), where the number of explosive roots is right
            # (at check's criterion 1 + 1e-6: not at unit_root)
            if code in (0, 5) && point != "unit_root"
                trends = context.results.model_results[1].trends
                r = D.check_eigenvalues(context, Vector{Float64}(trends.endogenous_steady_state), Vector{Float64}(trends.exogenous_steady_state))
                @test r.n_explosive == r.n_forward
                @test r.full_rank == (rc_value(model, point, "$(filter)_$(coupling)_rcond") >= 1e-9)
            end
            # the penalty of code 5, -log(rcond(Z22)): the 1-norm depends on the order of the variables and of the eigenvalues in the
            # decomposition, and rounding errors reach a condition number of 1e13: printed, not compared
            code == 5 ? (@test isfinite(jpenalty) && jpenalty > 0) : (@test rc_gap(jpenalty, penalty) <= RC_TOL)
            code == 5 && (ngap = max(ngap, abs(jpenalty - penalty)))
        end
        @printf("  %-4s %-7s %-5s %d points, %d with a finite log posterior where MATLAB has none; largest difference of the penalties of code 5: %.3g\n",
                model, filter, coupling, length(points), finite, ngap)
    end
end
