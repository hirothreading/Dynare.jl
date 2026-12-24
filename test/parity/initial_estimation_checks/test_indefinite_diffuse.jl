# Parity test against MATLAB Dynare 7.2: the likelihood of the diffuse filter at an indefinite covariance matrix
# of the shocks (Sigma_e) or of the measurement errors (H) that no check rejects (dsge_likelihood.m with
# kalman_filter_d.m, missing_observations_kalman_filter_d.m, univariate_kalman_filter_d.m, then kalman_filter.m,
# ...). Dynare.jl: filter_loglikelihood! (likelihood.jl), KalmanFilterTools' kalman_filter_d_likelihood. Part e of
# README.md here: cases_diffuse.txt, fixtures_diffuse.csv, make_fixtures.m.
# Tolerance: |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|) for every number; codes and messages exactly.
using Dynare
using CSV
using Dynare.Printf: @printf
using Test

const IED_DIR = @__DIR__
const IED_CC = joinpath(IED_DIR, "..", "covariance_checks")
const IED_TOL = 1e-9
const IED_DATA = Dict("full" => joinpath(IED_CC, "ccs_diffuse.csv"), "missing" => joinpath(IED_CC, "ccs_diffuse_missing.csv"),
                      "start" => joinpath(IED_DIR, "iec_data_diffuse_start.csv"),
                      "early" => joinpath(IED_DIR, "iec_data_diffuse_early.csv"))
# make_fixtures.m's settings: kalman_algo, riccati_tol, use_univariate_filters_if_singularity_is_detected, presample
const IED_SETTINGS = ["full_filter" => (3, -1.0, true, 0), "default" => (3, 1e-6, true, 0), "nouni" => (3, 1e-6, false, 0),
                      "univariate" => (4, 1e-6, true, 0), "presample1" => (3, 1e-6, true, 1), "presample4" => (3, 1e-6, true, 4)]

ied_clean(s) = strip(replace(replace(s, '"' => '\''), r"\s+" => " "))
ied_gap(julia, matlab) = julia == matlab ? 0.0 : abs(julia - matlab) / max(1.0, abs(matlab))

function ied_cases(file)
    cases = Pair{String, Vector{String}}[]
    for l in eachline(joinpath(IED_DIR, file))
        if startswith(l, "===")
            push!(cases, String(strip(split(l[4:end], '|')[1])) => String[])
        elseif !startswith(l, "#") && !isempty(strip(l))
            push!(cases[end][2], l)
        end
    end
    return cases
end

const IED_FX = [(; case = r.case, data = r.data, setting = r.setting, quantity = r.quantity, value = r.value,
                 text = coalesce(r.text, ""))
                for r in CSV.File(joinpath(IED_DIR, "fixtures_diffuse.csv"); comment = "#", stringtype = String)]

function ied_run(name, lines)
    mktempdir() do tmp
        for f in [joinpath(IED_CC, "cc_diffuse.inc"); collect(values(IED_DATA))]
            cp(f, joinpath(tmp, basename(f)))
        end
        write(joinpath(tmp, name * ".mod"), join(lines, "\n") * "\n")
        redirect_stdout(devnull) do
            try
                cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp), ""
            catch e
                nothing, String(ied_clean(sprint(showerror, e)))
            end
        end
    end
end

# (info(1), info(4), objective) of the linear likelihood, as dsge_likelihood.m returns them
function ied_objective(context, Y, θ)
    D = Dynare
    ll = try
        D.loglikelihood(θ, context, Y, D.SSWs(context, Y, context.work.observed_variables))
    catch e
        e isa D.ComplexLikelihoodError || rethrow()
        return 46, 0.1, Inf
    end
    isnan(ll) && return 45, 0.1, Inf
    isfinite(ll) || return 50, 0.1, Inf
    return 0, 0.0, -ll - D.logpriordensity(θ, context.work.estimated_parameters)
end

@testset "Diffuse filter at an indefinite covariance matrix (MATLAB Dynare 7.2)" begin
    D = Dynare
    maxgap = 0.0
    @testset "part e: $name" for (name, lines) in ied_cases("cases_diffuse.txt")
        mod = ["@#include \"cc_diffuse.inc\""; lines]
        context, jmsg = ied_run("d_$name", mod)
        @test context isa D.Context
        context isa D.Context || (println(jmsg); continue)
        u = D.Undated(typemin(Int))
        for data in ("full", "missing", "start", "early")
            Y = D.get_transposed_data!(context, IED_DATA[data], D.EstimationOptions().data, context.work.observed_variables, u, u, 60)
            for (setting, (ka, riccati, uni, pre)) in IED_SETTINGS
                rows = [r for r in IED_FX if r.case == name && r.data == data && r.setting == setting]
                m1, m4, mf = (only(r.value for r in rows if r.quantity == q) for q in ("info1", "info4", "fval"))
                context.work.likelihood = D.LikelihoodOptions(kalman_algo = ka, riccati_tol = riccati, presample = pre, lik_init = 3,
                                                              diffuse_filter = true,
                                                              use_univariate_filters_if_singularity_is_detected = uni)
                θ = [only(r.value for r in rows if r.quantity == "param")]      # rho, the only estimated parameter
                code, penalty, fval = ied_objective(context, Y, θ)
                g = isfinite(mf) ? ied_gap(fval, mf) : (fval == mf ? 0.0 : Inf)
                isfinite(g) && (maxgap = max(maxgap, g))
                (code == m1 && g <= IED_TOL) ||
                    @printf("  %-10s %-8s %-12s MATLAB info %d fval %.12g; Julia info %d fval %.12g\n", name, data, setting, m1, mf, code, fval)
                @test code == m1
                @test ied_gap(penalty, m4) <= IED_TOL
                @test g <= IED_TOL
                # the posterior density (the MCMC's)
                lp = D.DSGELogPosteriorDensity(context, Y, context.work.observed_variables)(θ)
                @test m1 == 0 ? ied_gap(-lp, mf) <= IED_TOL : !isfinite(lp)
            end
        end
        # (after the likelihoods: another .mod file replaces the functions of the model)
        for data in ("full", "missing", "start", "early")
            est = [r for r in IED_FX if r.case == name && r.data == data && r.setting == "estimation"]
            command, status, msg = (only(r.text for r in est if r.quantity == q) for q in ("command", "status", "message"))
            jcontext, jmsg = ied_run("d_$(name)_est", [mod; command])
            same = (jcontext === nothing ? "error" : "ok") == status && (status == "ok" || occursin(msg, jmsg))
            same || println("  $name $data estimation: MATLAB $status $msg; Julia: $(first(jmsg, 200))")
            @test same
        end
    end
    @printf("  part e: largest gap %.2e\n", maxgap)
end
