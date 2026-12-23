# Parity test against MATLAB Dynare 7.2: the checks of the covariance matrices of the shocks (Sigma_e) and
# of the measurement errors (H). MATLAB: check_model.m with check_consistency_covariances.m (stoch_simul),
# check_bounds_and_definiteness_estimation.m (dsge_likelihood.m, +occbin/IVF_posterior.m). Dynare.jl:
# src/check_model.jl. Cases, fixtures and tolerances: README.md here.
#
# Part a: calibrated cases on a small model (cc_model.inc with cc_<case>.inc), each with stoch_simul,
# estimation, calib_smoother and perfect foresight: the run ends or stops as MATLAB's, with MATLAB's
# message; stoch_simul's theoretical variances; the objective at the initial values (info(1), info(4)).
# Part b: the objective of the estimation (Dynare.jl's newrat_objective: value, info(1), info(4)) at points
# with estimated correlations on Smets and Wouters (2007) and NKM (PKF and IVF).
# Tolerance: |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|) for every number; codes and messages exactly.
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @printf
using Test

const CC_DIR = @__DIR__
const CC_TOL = 1e-9

cc_gap(julia, matlab) = julia == matlab ? 0.0 : abs(julia - matlab) / max(1.0, abs(matlab))
# make_fixtures.m's clean(): one line, no double quotes
cc_clean(s) = strip(replace(replace(s, '"' => '\''), r"\s+" => " "))

const CC_FX = [(case = r.case, command = r.command, quantity = r.quantity, name = coalesce(r.name, ""),
                name2 = coalesce(r.name2, ""), value = r.value, text = coalesce(r.text, ""))
               for r in CSV.File(joinpath(CC_DIR, "fixtures_calibrated.csv"); comment = "#", stringtype = String,
                                 types = Dict(:value => Float64, :name => String, :name2 => String, :text => String))]
const CC_PT = [(variant = r.variant, point = r.point, quantity = r.quantity, name = coalesce(r.name, ""), value = r.value)
               for r in CSV.File(joinpath(CC_DIR, "fixtures_points.csv"); comment = "#", stringtype = String,
                                 types = Dict(:value => Float64, :name => String))]

cc_text(case, command, quantity) = only(r.text for r in CC_FX if r.case == case && r.command == command && r.quantity == quantity)
cc_rows(case, command, quantity) = [r for r in CC_FX if r.case == case && r.command == command && r.quantity == quantity]
cc_value(case, command, quantity) = only(r.value for r in CC_FX if r.case == case && r.command == command && r.quantity == quantity)
pt_rows(variant, point, quantity) = [r for r in CC_PT if r.variant == variant && r.point == point && r.quantity == quantity]
pt_value(variant, point, quantity) = only(r.value for r in pt_rows(variant, point, quantity))

# where Dynare.jl's run doesn't end as MATLAB's, for reasons outside these checks (README.md, "Known
# differences"): (case, command) => (whether both stop, reason). The run is tested with @test_broken
# (and, where both stop, that both stop with @test).
const CC_COMPLEX = "MATLAB's Kalman filter returns a complex likelihood (info 46, \"Likelihood is a complex number\") " *
                   "where Sigma_e or H is indefinite and no check applies; Dynare.jl's filter takes the log of a " *
                   "negative determinant (a DomainError, info 50)"
const CC_KNOWN = Dict{Tuple{String,String},Tuple{Bool,String}}(
    ("cc_negvar", "estimation") => (true, CC_COMPLEX),
    ("cc_cov", "estimation") => (true, CC_COMPLEX),
    ("cc_me_negvar", "estimation") => (true, CC_COMPLEX),
    ("cc_indef", "estimation") => (true, CC_COMPLEX),
    ("cc_ow", "estimation") =>
        (true, "MATLAB's initial_estimation_checks.m stops first: too many shocks calibrated with a zero variance " *
               "(not ported; Dynare.jl then fails in its Kalman filter)"),
    ("cc_negvar", "calib_smoother") =>
        (true, "MATLAB's smoother stops with \"F is singular\"; Dynare.jl's with a DomainError in its filter"),
    ("cc_me_negvar", "calib_smoother") =>
        (true, "MATLAB's smoother stops with \"F is singular\"; Dynare.jl's with a DomainError in its filter"),
    ("cc_me_cov", "calib_smoother") =>
        (true, "MATLAB's smoother stops with \"F is singular\"; Dynare.jl's: singular F with a non-diagonal H not supported"),
    ("cc_cov", "calib_smoother") => (false, "MATLAB's smoother runs with the inconsistent Sigma_e; Dynare.jl's filter fails (DomainError)"),
    ("cc_ow", "calib_smoother") => (false, "MATLAB's smoother runs with the inconsistent Sigma_e; Dynare.jl's filter fails (DomainError)"),
    ("cc_indef", "calib_smoother") => (false, "MATLAB's smoother runs with the indefinite Sigma_e; Dynare.jl's filter fails (DomainError)"),
    ("cc_indef", "stoch_simul") =>
        (true, "both stop on the Cholesky decomposition of the indefinite Sigma_e: MATLAB's chol message, Dynare.jl's PosDefException"),
)

# runs `lines` as `name`.mod in a temporary folder with the input files; returns (context or nothing,
# error message or "")
function cc_run(name, lines; files = String[])
    mktempdir() do tmp
        for f in files
            cp(f, joinpath(tmp, basename(f)))
        end
        write(joinpath(tmp, name * ".mod"), join(lines, "\n") * "\n")
        try
            return cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp), ""
        catch e
            return nothing, sprint(showerror, e)
        end
    end
end

cc_files(case) = [joinpath(CC_DIR, "cc_model.inc"), joinpath(CC_DIR, case * ".inc"), joinpath(CC_DIR, "cc_data.csv")]

# the estimated parameters of `context` in Dynare.jl's order, from the fixture rows (names as MATLAB's
# bayestopt_.name)
function cc_theta(context, rows)
    D = Dynare
    names = D.matlab_parameter_name.(D.get_parameter_names(context.work.estimated_parameters))
    @assert sort(names) == sort([r.name for r in rows]) "parameters: $names vs $([r.name for r in rows])"
    return [only(r.value for r in rows if r.name == n) for n in names]
end

function cc_objective(context, datafile, nobs)
    D = Dynare
    varobs = context.work.observed_variables
    observations = D.get_transposed_data!(context, datafile, D.EstimationOptions().data, varobs,
                                          D.Undated(typemin(Int)), D.Undated(typemin(Int)), nobs)
    # make_fixtures.m evaluates dsge_likelihood with riccati_tol = -1
    D.set_riccati_tol!(context, -1)
    return D.newrat_objective(context, observations, varobs), D.DSGELogPosteriorDensity(context, observations, varobs)
end

@testset "Covariance checks (MATLAB Dynare 7.2)" begin
    D = Dynare
    cases = unique(r.case for r in CC_FX if r.case != "cc_current")

    @testset "part a: $case, $command" for case in cases,
                                            command in ("stoch_simul", "estimation", "calib_smoother", "perfect_foresight")
        status = cc_text(case, command, "status")
        msg = cc_text(case, command, "message")
        lines = ["@#include \"cc_model.inc\"", "@#include \"$case.inc\"", cc_text(case, command, "command")]
        context, jmsg = cc_run("$(case)_$command", lines; files = cc_files(case))
        jstatus = context === nothing ? "error" : "ok"
        @printf("  %-15s %-17s MATLAB %-5s %s\n  %-15s %-17s Julia  %-5s %s\n", case, command, status, msg, "", "",
                jstatus, first(cc_clean(jmsg), 300))
        same = jstatus == status && (status == "ok" || occursin(msg, cc_clean(jmsg)))
        if haskey(CC_KNOWN, (case, command))
            both_stop, reason = CC_KNOWN[(case, command)]
            println("    known difference: ", reason)
            both_stop && @test jstatus == status == "error"
            @test_broken same
        else
            @test same
        end
        if command == "stoch_simul" && status == "ok" && context !== nothing
            rows = cc_rows(case, command, "var")
            tm = context.results.model_results[1].stoch_simul.theoretical_moments
            en = String.(D.get_endogenous(context.symboltable))
            g = maximum(cc_gap(tm.var[findfirst(==(r.name), en), findfirst(==(r.name2), en)], r.value) for r in rows)
            @printf("  %-15s %-17s theoretical variances: gap %.1e\n", case, command, g)
            @test g <= CC_TOL
        end
    end

    @testset "part a: $case, objective at the initial values" for case in cases
        @test cc_text(case, "objective", "status") == "ok"
        lines = ["@#include \"cc_model.inc\"", "@#include \"$case.inc\""]
        context, jmsg = cc_run("$(case)_init", lines; files = cc_files(case))
        @test context isa D.Context
        context isa D.Context || continue
        f, _ = cc_objective(context, joinpath(CC_DIR, "cc_data.csv"), 200)
        θ = cc_theta(context, cc_rows(case, "objective", "param"))
        fval, info1, info4, _ = f(θ)
        m1 = cc_value(case, "objective", "info1")
        m4 = cc_value(case, "objective", "info4")
        mf = cc_value(case, "objective", "fval")
        @printf("  %-15s objective: MATLAB info %d, info(4) %.6g, fval %.10g; Julia info %d, info(4) %.6g, fval %.10g\n",
                case, m1, m4, mf, info1, info4, fval)
        if m1 == 46
            # MATLAB: "Likelihood is a complex number" (the Kalman filter with an indefinite Sigma_e or a
            # negative variance, which no check rejects); Dynare.jl's filter has no complex likelihood
            # (CC_COMPLEX; README.md, "Known differences"); both reject the point with penalty 0.1
            @test_broken info1 == m1
            @test fval == Inf
            @test cc_gap(info4, m4) <= CC_TOL
        else
            @test info1 == m1
            @test cc_gap(info4, m4) <= CC_TOL
            @test isfinite(mf) ? cc_gap(fval, mf) <= CC_TOL : fval == mf
        end
    end

    @testset "part a: a variable that never appears in the current period" begin
        warning = "Problem in the model specification: some variables don't appear as current. Check whether this is desired."
        @test cc_text("cc_current", "stoch_simul", "warning") == warning
        status = cc_text("cc_current", "stoch_simul", "status")
        msg = cc_text("cc_current", "stoch_simul", "message")
        # the warning comes first (check_model, before the solution), whatever the run does next
        context, jmsg = @test_logs (:warn, warning) match_mode = :any cc_run("cc_current", readlines(joinpath(CC_DIR, "cc_current.mod")))
        jstatus = context === nothing ? "error" : "ok"
        @printf("  %-15s %-17s MATLAB %-5s %s\n  %-15s %-17s Julia  %-5s %s\n", "cc_current", "stoch_simul", status, msg, "", "",
                jstatus, first(cc_clean(jmsg), 300))
        @test jstatus == status == "error"
        # both stop on the Blanchard-Kahn conditions (indeterminacy); Dynare.jl's stoch_simul raises the
        # solver's UndeterminateSystemException, not MATLAB's message (print_info.m), a difference outside
        # these checks (README.md, "Known differences")
        @test_broken occursin(msg, cc_clean(jmsg))
    end

    variants = unique(r.variant for r in CC_PT)
    @testset "part b: $variant" for variant in variants
        nkm = startswith(variant, "nkm")
        files = nkm ? [joinpath(CC_DIR, "..", "occbin_nkm", "NKM_common.inc")] : [joinpath(CC_DIR, "..", "priors_shocks", "ps_model.inc")]
        append!(files, filter(f -> endswith(f, ".inc") && startswith(basename(f), "sw_"), readdir(CC_DIR; join = true)))
        context, jmsg = cc_run(variant, readlines(joinpath(CC_DIR, variant * ".mod")); files = files)
        @test context isa D.Context
        context isa D.Context || (println(jmsg); continue)
        datafile = nkm ? joinpath(CC_DIR, "..", "occbin_nkm", "nkm_data.csv") : joinpath(CC_DIR, "..", "sw2007", "usmodel_data.csv")
        f, posterior = cc_objective(context, datafile, nkm ? 120 : 230)
        for point in unique(r.point for r in CC_PT if r.variant == variant)
            θ = cc_theta(context, pt_rows(variant, point, "param"))
            fval, info1, info4, _ = f(θ)
            m1 = pt_value(variant, point, "info1")
            m4 = pt_value(variant, point, "info4")
            mf = pt_value(variant, point, "fval")
            g = isfinite(mf) ? cc_gap(fval, mf) : (fval == mf ? 0.0 : Inf)
            @printf("  %-13s %-18s MATLAB info %2d, info(4) %.6g; Julia info %2d, info(4) %.6g; objective gap %.1e\n",
                    variant, point, m1, m4, info1, info4, g)
            @test info1 == m1
            @test cc_gap(info4, m4) <= CC_TOL
            @test g <= CC_TOL
            # the posterior density (the MCMC's): -Inf where MATLAB rejects the point
            lp = posterior(θ)
            @test m1 == 0 ? cc_gap(-lp, mf) <= CC_TOL : lp == -Inf
        end
    end
end
