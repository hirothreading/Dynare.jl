# Parity test against MATLAB Dynare 7.2: the Kalman smoother (calib_smoother, and the smoother of the estimation
# command) where the forecast error variance F of a period is not positive definite: a negative calibrated
# variance, an indefinite covariance matrix of the shocks or of the measurement errors. MATLAB: DsgeSmoother.m,
# missing_DiffuseKalmanSmootherH1_Z.m, missing_DiffuseKalmanSmootherH3_Z.m. Dynare.jl: dsge_smoother,
# dsge_smoother_redux, run_univariate_smoother (src/estimation/smoother.jl), diffuse_smoother_results
# (src/filters/kalman/kalman.jl), KalmanFilterTools' dynare_smoother.jl. And the OccBin smoother (MATLAB:
# +occbin/DSGE_smoother.m, +occbin/kalman_update_algo_3.m; src/occbin/smoother.jl) on NKM. Cases
# (cases_smoother*.txt), fixtures and how to regenerate them: README.md here, "The smoother".
# Tolerance: |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|) for every number; messages exactly.
using Dynare
using CSV
using Dynare.Printf: @printf
using Test

const CCS_DIR = @__DIR__
const CCS_TOL = 1e-9

const CCS_NOPRINT = "options_.noprint, set by stoch_simul(noprint), persists in MATLAB and silences the error (print_info.m): " *
                    "MATLAB goes on with the univariate smoother; Dynare.jl's commands don't keep noprint"
const CCS_FINF0 = "bug of missing_DiffuseKalmanSmootherH1_Z.m in a diffuse period with Finf = 0: atilde is not set, so that the " *
                  "updated states and the next prediction are 0"
const CCS_ME = "measurement errors with a correlation, univariate smoother, missing observations: MATLAB's smoothed measurement errors " *
               "are those of the state vector, also where nothing is observed; Dynare.jl's multivariate smoother (F is positive " *
               "definite) gives 0 there"
# (case, object) => reason: tested with @test_broken; object "status": the end of the run
const CCS_KNOWN = Dict{Tuple{String, String}, String}(
    ("negvar_noprint", "status") => CCS_NOPRINT, ("d2_negw_noprint", "status") => CCS_NOPRINT,
    ("ok_ka2_missing", "SmoothedMeasurementErrors") => CCS_ME, ("indef_me_ka2_missing", "SmoothedMeasurementErrors") => CCS_ME)
for c in ("d3m_ok", "d3m_cov", "d3m_mecov"), o in ("SmoothedVariables", "UpdatedVariables", "SmoothedShocks")
    CCS_KNOWN[(c, o)] = CCS_FINF0
end
for o in ("SmoothedMeasurementErrors", "Smoother.Init_State_Vector")
    CCS_KNOWN[("d3m_mecov", o)] = CCS_FINF0
end
for o in ("SmoothedVariables", "UpdatedVariables")
    CCS_KNOWN[("d3x_ok", o)] = "a random walk (x) that is not observed: MATLAB's initial variance of the diffuse smoother is " *
                               "T*Pstar*T' + R*Q*R' (period 0 is a step of the filter), Dynare.jl's is Pstar; not changed"
end
for o in ("SmoothedVariables", "UpdatedVariables", "FilteredVariables", "SmoothedShocks", "SmoothedMeasurementErrors",
          "FilteredVariablesKStepAhead.step3", "Smoother.Init_State_Vector")
    CCS_KNOWN[("me_cov_ka2", o)] = "the univariate smoother diverges (smoothed values up to 5e10 after 60 periods): the rounding of " *
                                   "the two programs differs by up to 7e-4 of the values; me_cov_ka2_short, 15 periods, agrees"
end

ccs_gap(julia, matlab) = julia == matlab ? 0.0 : abs(julia - matlab) / max(1.0, abs(matlab))
ccs_clean(s) = strip(replace(replace(s, '"' => '\''), r"\s+" => " "))

function ccs_cases(file)
    cases = Pair{String, Vector{String}}[]
    for l in eachline(joinpath(CCS_DIR, file))
        if startswith(l, "===")
            push!(cases, String(strip(split(l[4:end], '|')[1])) => String[])
        elseif !startswith(l, "#") && !isempty(strip(l))
            push!(cases[end][2], l)
        end
    end
    return cases
end

# fixtures_smoother*.csv: ragged rows case,object,variable,v1,...
function ccs_values(file)
    fx = Dict{String, Vector{Tuple{String, String, Vector{Float64}}}}()
    for l in eachline(joinpath(CCS_DIR, file))
        startswith(l, "#") && continue
        f = split(l, ',')
        push!(get!(fx, String(f[1]), []), (String(f[2]), String(f[3]), parse.(Float64, f[4:end])))
    end
    return fx
end

function ccs_run(name, lines)
    mktempdir() do tmp
        for f in [readdir(CCS_DIR; join = true); joinpath(CCS_DIR, "..", "occbin_nkm", "NKM_common.inc")]
            (endswith(f, ".inc") || basename(f) == "cc_data.csv" || startswith(basename(f), "ccs_")) && cp(f, joinpath(tmp, basename(f)))
        end
        cp(joinpath(CCS_DIR, "..", "occbin_nkm", "nkm_data.csv"), joinpath(tmp, "nkm_data.csv"))
        write(joinpath(tmp, name * ".mod"), join(lines, "\n") * "\n")
        redirect_stdout(devnull) do
            try
                cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp), ""
            catch e
                nothing, String(ccs_clean(sprint(showerror, e)))
            end
        end
    end
end

function ccs_julia_value(context, object, name)
    results = context.results.model_results[1].estimation
    s = results.smoother
    ci = results.calib_smoother
    endo(n) = findfirst(==(n), s.endogenous_names)
    exo(n) = findfirst(==(n), s.exogenous_names)
    object == "SmoothedVariables" && return s.smoothed_variables[:, endo(name)]
    object == "UpdatedVariables" && return s.updated_variables[:, endo(name)]
    object == "FilteredVariables" && return s.filtered_variables[:, endo(name)]
    object == "SmoothedShocks" && return s.smoothed_shocks[:, exo(name)]
    object == "SmoothedMeasurementErrors" && return s.smoothed_measurement_errors[:, findfirst(==(name), s.observed_names)]
    object == "Smoother.Init_State_Vector" && return s.initial_state
    object == "FilteredVariablesKStepAhead.step3" && return s.filtered_variables_k_step_ahead[3, endo(name), :]
    if startswith(object, "occbin.")
        o = context.results.model_results[1].occbin.smoother
        h = object == "occbin.regime_history" ? o.regime_history : o.realtime_regime_history
        return Float64.([[r.regime[1][1] for r in h]; [r.regimestart[1][end] for r in h]])
    end
    a, b = split(name, ':')
    object == "Smoother.State_uncertainty" && return s.state_uncertainty[endo(a), endo(b), :]
    object == "Smoother.Variance" && return ci.variance[endo(a), endo(b), :]
    object == "FilteredVariablesKStepAheadVariances.step3" && return ci.k_step_ahead_variances[3, endo(a), endo(b), :]
    object == "FilteredVariablesShockDecomposition.step2" && return ci.filter_decomposition[2, endo(a), exo(b), :]
    error("unknown fixture object $object")
end

function ccs_test(cases, fixtures)
    fx = ccs_values(fixtures * ".csv")
    info = Dict((r.case, r.quantity) => string(coalesce(r.text, ""))
                for r in CSV.File(joinpath(CCS_DIR, fixtures * "_info.csv"); comment = "#", types = String))
    largest = 0.0
    @testset "$name" for (name, lines) in ccs_cases(cases)
        status, msg = info[(name, "status")], info[(name, "message")]
        context, jmsg = ccs_run("s_" * name, lines)
        jstatus = context === nothing ? "error" : "ok"
        same = jstatus == status && (status == "ok" || occursin(msg, jmsg))
        same || println("  $name: MATLAB $status $msg; Julia $jstatus $(first(jmsg, 200))")
        if haskey(CCS_KNOWN, (name, "status"))
            @test_broken same
            continue
        end
        @test same
        (status == "ok" && context !== nothing) || continue
        # the OccBin smoother's error code, and whether there are results
        haskey(info, (name, "error_flag")) && !occursin("ivf", name) &&
            @test context.results.model_results[1].occbin.smoother.error_flag == parse(Int, info[(name, "error_flag")])
        has_results = context.results.model_results[1].estimation.smoother !== nothing
        if haskey(CCS_KNOWN, (name, "results"))
            @test_broken has_results == (info[(name, "results")] == "1")
        else
            @test has_results == (info[(name, "results")] == "1")
        end
        has_results || continue
        gaps = Dict{String, Float64}()
        for (object, var, m) in fx[name]
            j = ccs_julia_value(context, object, var)
            if object == "Smoother.Init_State_Vector" && any(isnan, j)
                # the state in period 0 is not available with KalmanFilterTools' diffuse smoother (diffuse_filter)
                @test startswith(name, "d")
                continue
            end
            @test length(j) == length(m)
            length(j) == length(m) || continue
            # MATLAB's smoothed measurement errors are NaN where nothing is observed (Y - Z*alphahat); the
            # updated variables of the inversion filter are NaN
            object == "SmoothedMeasurementErrors" || occursin("ivf", name) || @test !any(isnan, m)
            g = maximum(ccs_gap(j[t], m[t]) for t in eachindex(m) if !isnan(m[t]); init = 0.0)
            gaps[object] = max(get(gaps, object, 0.0), isnan(g) ? Inf : g)
        end
        for (object, g) in sort(collect(gaps))
            if haskey(CCS_KNOWN, (name, object))
                @printf("  %-18s %-35s known difference, gap %.1e\n", name, object, g)
                @test_broken g <= CCS_TOL
            else
                largest = max(largest, g)
                g <= CCS_TOL || @printf("  %-18s %-35s gap %.1e\n", name, object, g)
                @test g <= CCS_TOL
            end
        end
    end
    @printf("  %s: largest gap (known differences excluded) %.1e\n", cases, largest)
end

@testset "Smoother with an indefinite forecast error variance (MATLAB Dynare 7.2)" begin
    ccs_test("cases_smoother.txt", "fixtures_smoother")
end

@testset "OccBin smoother with a negative variance or an indefinite covariance matrix (MATLAB Dynare 7.2)" begin
    ccs_test("cases_smoother_occbin.txt", "fixtures_smoother_occbin")
end
