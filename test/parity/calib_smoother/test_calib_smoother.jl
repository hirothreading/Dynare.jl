# Parity test: the calib_smoother command against MATLAB Dynare 7.2. Fixtures, option table,
# surprises and how to regenerate them: README.md here (made by make_fixtures.m, run_matlab.sh).
# Each fixture .mod runs unchanged through dynare() in a temporary folder.
using Dynare
using LinearAlgebra
using Dynare.Printf: @printf
using Test

const CS_DIR = @__DIR__
const CS_PARITY = joinpath(CS_DIR, "..")
const CS_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

# the runs of make_fixtures.m
const CS_RUNS = ["fs_cs", "fs_cs_filt", "fs_cs_prefilter", "fs_cs_window", "fs_cs_nobs_range", "fs_cs_redux",
                 "fs_cs_ka3", "fs_cs_ka4", "fs_cs_ka2", "fs_cs_prior_mean", "fs_cs_prior_mode", "fs_cs_covdec",
                 "fs_cs_initstate", "sw_cs", "sw_cs_redux", "nkm_cs_pkf", "nkm_cs_pkf_filt", "nkm_cs_ivf",
                 "nkm_cs_linear"]

cs_dynare(modfile) = dynare(modfile, "stoponerror")

# fixtures_cs.csv: ragged rows run,object,variable,v1,...
function cs_read_values(path)
    fx = Dict{Tuple{String, String, String}, Vector{Float64}}()
    for line in eachline(path)
        startswith(line, "#") && continue
        f = split(line, ',')
        fx[(String(f[1]), String(f[2]), String(f[3]))] = parse.(Float64, f[4:end])
    end
    return fx
end

# fixtures_cs_info.csv: run,kind,name,value (the value may be empty)
function cs_read_info(path)
    rows = NamedTuple{(:run, :kind, :name, :value), NTuple{4, String}}[]
    for line in eachline(path)
        (startswith(line, "#") || startswith(line, "run,kind")) && continue
        f = split(line, ','; limit = 4)
        push!(rows, (run = String(f[1]), kind = String(f[2]), name = String(f[3]), value = length(f) > 3 ? String(f[4]) : ""))
    end
    return rows
end

# the inputs that run_matlab.sh copies next to the .mod files
function cs_inputs(tmp)
    for f in readdir(CS_DIR)
        (endswith(f, ".mod") || endswith(f, ".inc")) && cp(joinpath(CS_DIR, f), joinpath(tmp, f))
    end
    for f in (joinpath("sw2007", "sw2007_common.inc"), joinpath("sw2007", "usmodel_data.csv"),
              joinpath("occbin_nkm", "NKM_common.inc"), joinpath("occbin_nkm", "nkm_data.csv"),
              joinpath("fs2000_likelihood", "fs2000_data.csv"))
        cp(joinpath(CS_PARITY, f), joinpath(tmp, basename(f)))
    end
end

# relative gap, NaN equal to NaN (UpdatedVariables of the inversion filter)
cs_gap(a, b) = maximum((isnan(x) && isnan(y)) ? 0.0 : abs(x - y) / max(1.0, abs(y)) for (x, y) in zip(a, b); init = 0.0)

# the Julia value of a fixture row
function cs_julia_value(context, object, var)
    results = context.results.model_results[1]
    s = results.estimation.smoother
    ci = results.estimation.calib_smoother
    idx(v) = findfirst(==(v), s.endogenous_names)
    if object == "SmoothedVariables"
        return s.smoothed_variables[:, idx(var)]
    elseif object == "UpdatedVariables"
        return s.updated_variables[:, idx(var)]
    elseif object == "FilteredVariables"
        return s.filtered_variables[:, idx(var)]
    elseif object == "SmoothedShocks"
        return s.smoothed_shocks[:, findfirst(==(var), s.exogenous_names)]
    elseif object == "SmoothedMeasurementErrors"
        return s.smoothed_measurement_errors[:, findfirst(==(var), s.observed_names)]
    elseif object == "Smoother.Constant"
        return [ci.constant[idx(var)]]
    elseif object == "Smoother.Constant.length"
        return [Float64(ci.nobs)]
    elseif object == "Smoother.SteadyState"
        return ci.steady_state
    elseif object == "Smoother.TrendCoeffs"
        return ci.trend_coeffs
    elseif (m = match(r"^FilteredVariablesKStepAhead\.step(\d+)$", object)) !== nothing
        k = findfirst(==(parse(Int, m[1])), s.filter_step_ahead)
        return s.filtered_variables_k_step_ahead[k, idx(var), :]
    elseif (m = match(r"^FilteredVariablesKStepAheadVariances\.step(\d+)\.diag$", object)) !== nothing
        k = findfirst(==(parse(Int, m[1])), ci.filter_step_ahead)
        return ci.k_step_ahead_variances[k, idx(var), idx(var), :]
    elseif (m = match(r"^FilteredVariablesShockDecomposition\.step(\d+)\.component(\d+)$", object)) !== nothing
        k = findfirst(==(parse(Int, m[1])), ci.filter_step_ahead)
        return ci.filter_decomposition[k, idx(var), parse(Int, m[2]), :]
    elseif object in ("occbin.regime_history.regime_and_start", "occbin.realtime_regime_history.regime_and_start")
        oc = results.occbin.smoother
        h = object == "occbin.regime_history.regime_and_start" ? oc.regime_history : oc.realtime_regime_history
        return Float64.(vcat([r.regime[1][1] for r in h], [r.regimestart[1][1] for r in h]))
    end
    error("unknown fixture object $object")
end

# checks of the info file: options, sizes, presence, OccBin flags
function cs_check_info(context, rows)
    results = context.results.model_results[1]
    s = results.estimation.smoother
    ci = results.estimation.calib_smoother
    n = length(s.endogenous_names)
    dims(v) = Tuple(parse.(Int, filter(!isempty, split(v, 'x'))))
    for r in rows
        if r.kind == "option"
            r.name == "nobs" && @test ci.nobs == parse(Int, r.value)
            r.name == "first_obs" && @test ci.first_obs == parse(Int, r.value)
            r.name == "kalman_algo" && @test ci.kalman_algo == parse(Int, r.value)
            r.name == "smoother_redux" && @test ci.smoother_redux == (r.value == "1")
            r.name == "filtered_vars" && @test ci.filtered_vars == (r.value == "1")
            r.name == "filter_step_ahead" && @test ci.filter_step_ahead == parse.(Int, split(r.value))
            r.name == "parameter_set" && @test ci.parameter_set == r.value
            r.name == "occbin_smoother_status" && @test ci.occbin == (r.value == "1")
        elseif r.kind == "size"
            if r.name == "SmoothedVariables" && endswith(r.value, "periods")
                @test size(s.smoothed_variables, 1) == parse(Int, split(r.value)[1])
            elseif r.name == "SmoothedVariables"
                @test size(s.smoothed_variables, 2) == parse(Int, split(r.value)[1])
            elseif r.name == "SmoothedShocks"
                @test size(s.smoothed_shocks, 2) == parse(Int, split(r.value)[1])
            elseif r.name == "FilteredVariablesKStepAhead"
                @test size(s.filtered_variables_k_step_ahead) == dims(r.value)
            elseif r.name == "Smoother.Variance"
                @test ci.variance !== nothing && size(ci.variance) == dims(r.value)
            elseif r.name == "FilteredVariablesKStepAheadVariances"
                @test ci.k_step_ahead_variances !== nothing && size(ci.k_step_ahead_variances) == dims(r.value)
            elseif r.name == "FilteredVariablesShockDecomposition"
                @test ci.filter_decomposition !== nothing && size(ci.filter_decomposition) == dims(r.value)
            end
        elseif r.kind == "absent"
            # MATLAB stores no filtered variables without filtered_vars / filter_step_ahead, no
            # measurement errors without them in the model
            r.name == "FilteredVariables" && @test !ci.filtered_vars
            r.name == "SmoothedMeasurementErrors" && @test all(iszero, context.work.Sigma_m)
        elseif r.kind == "field"
            # with filter_covariance MATLAB stores oo_.Smoother.Variance
            @test (ci.variance !== nothing) == occursin("Variance", r.value)
        elseif r.kind == "occbin"
            oc = results.occbin.smoother
            r.name == "error_flag" && @test oc.error_flag == parse(Int, r.value)
            r.name == "warning_flag" && @test oc.warning_flag == parse(Int, r.value)
        end
    end
end

@testset "calib_smoother parity (MATLAB Dynare 7.2)" begin
    fx = cs_read_values(joinpath(CS_DIR, "fixtures_cs.csv"))
    info = cs_read_info(joinpath(CS_DIR, "fixtures_cs_info.csv"))
    worst = Dict{String, Float64}()
    mktempdir() do tmp
        cs_inputs(tmp)
        for run in CS_RUNS
            @testset "$run" begin
                rows = [r for r in info if r.run == run]
                err = [r for r in rows if r.kind == "error"]
                if !isempty(err)
                    # MATLAB stops with an error: so must Dynare.jl, with MATLAB's message
                    msg = replace(only(err).value, ";" => ",")
                    caught = try
                        cd(() -> cs_dynare(joinpath(tmp, run * ".mod")), tmp)
                        nothing
                    catch e
                        sprint(showerror, e)
                    end
                    @test caught !== nothing && occursin(msg, replace(caught, ";" => ","))
                    @printf("  %-17s error as MATLAB: %s\n", run, caught === nothing ? "none" : msg)
                    continue
                end
                context = cd(() -> cs_dynare(joinpath(tmp, run * ".mod")), tmp)
                results = context.results.model_results[1]
                @test results.estimation.smoother !== nothing
                @test results.estimation.calib_smoother !== nothing
                cs_check_info(context, rows)
                gaps = Dict{String, Float64}()
                for ((r, object, var), values) in fx
                    r == run || continue
                    v = cs_julia_value(context, object, var)
                    @test length(v) == length(values)
                    length(v) == length(values) || continue
                    key = replace(object, r"\.step\d+" => ".step", r"\.component\d+" => ".component")
                    if startswith(object, "occbin.")
                        # regimes and their start periods: exact
                        @test v == values
                        g = v == values ? 0.0 : Inf
                    else
                        g = cs_gap(v, values)
                        @test g <= CS_TOL
                    end
                    gaps[key] = max(get(gaps, key, 0.0), g)
                end
                for (k, g) in sort(collect(gaps))
                    @printf("  %-17s %-46s gap %.1e\n", run, k, g)
                    worst[k] = max(get(worst, k, 0.0), g)
                end
                # the results of the command are those of the estimation smoother (results.smoother:
                # smoothed variables and shocks, periods of the sample)
                s = results.estimation.smoother
                @test size(results.smoother, 1) == size(s.smoothed_variables, 1)
            end
        end
    end
    println("calib_smoother: largest gap per object over all runs")
    for (k, g) in sort(collect(worst))
        @printf("  %-46s %.1e\n", k, g)
    end
end
