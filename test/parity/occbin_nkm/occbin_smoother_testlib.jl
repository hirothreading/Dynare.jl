# Helpers shared by the OccBin smoother parity tests (test_occbin_smoother_me.jl,
# test_occbin_smoother_missing.jl): reading the fixtures of make_smoother_fixtures.m (field,name,
# step,period,name2,value; regime files with a `run` column; per-stage traces) and measuring the
# gaps |Julia - MATLAB| / max(1, |MATLAB|).
using Dynare
using CSV

# NaN in MATLAB (e.g. a measurement error in a period without the observation) must be NaN here
occbin_smoother_testlib_gap(j, m) = isnan(m) ? (isnan(j) ? 0.0 : Inf) : abs(j - m) / max(1.0, abs(m))

read_occbin_smoother_fixture(path) =
    CSV.File(path; comment = "#", stringtype = String,
             types = Dict(:value => Float64, :name => String, :name2 => String), validate = false)

"Largest gap of each field of a results fixture (`s`: SmootherResults, `lin`: the linear smoother)."
function occbin_smoother_field_gaps(s, lin, fx)
    idx = Dict(n => i for (i, n) in enumerate(s.endogenous_names))
    xidx = Dict(n => i for (i, n) in enumerate(s.exogenous_names))
    oidx = Dict(n => i for (i, n) in enumerate(s.observed_names))
    gap = Dict{String, Float64}()
    for r in fx
        f = r.field
        v = f == "SmoothedVariables" ? s.smoothed_variables[r.period, idx[r.name]] :
            f == "UpdatedVariables" ? s.updated_variables[r.period, idx[r.name]] :
            f == "FilteredVariables" ? s.filtered_variables[r.period, idx[r.name]] :
            f == "SmoothedShocks" ? s.smoothed_shocks[r.period, xidx[r.name]] :
            f == "SmoothedMeasurementErrors" ? s.smoothed_measurement_errors[r.period, oidx[r.name]] :
            f == "FilteredVariablesKStepAhead" ?
                s.filtered_variables_k_step_ahead[findfirst(==(r.step), s.filter_step_ahead), idx[r.name], r.period] :
            f == "State_uncertainty" ? s.state_uncertainty[idx[r.name], idx[coalesce(r.name2, r.name)], r.period] :
            f == "Init_State" ? s.initial_state[idx[r.name]] :
            f == "linear_SmoothedVariables" ? lin.smoothed_variables[r.period, idx[r.name]] :
            f == "linear_SmoothedShocks" ? lin.smoothed_shocks[r.period, xidx[r.name]] :
            f == "linear_UpdatedVariables" ? lin.updated_variables[r.period, idx[r.name]] :
            error("unexpected fixture field $f")
        gap[f] = max(get(gap, f, 0.0), occbin_smoother_testlib_gap(v, r.value))
    end
    return gap
end

"The regime histories and scalar flags of a `*_regimes.csv` file, for `run`."
function read_occbin_smoother_regimes(path, run)
    rg = CSV.File(path; comment = "#", stringtype = String,
                  types = Dict(:run => String, :regime => String, :regimestart => String))
    rows = [r for r in rg if r.run == run]
    ints(x) = parse.(Int, split(strip(x)))
    history(h, it) = [Dynare.OccbinRegime([Bool.(ints(r.regime))], [ints(r.regimestart)])
                      for r in sort([r for r in rows if r.history == h && r.iteration == it], by = r -> r.period)]
    flags = Dict(r.history => r.iteration for r in rows if r.period == 0)
    niter = flags["loop_counter"]
    return (final = history("final", 1), realtime = history("realtime", 1),
            iter = [history("iter", k) for k in 1:niter+1], flags = flags)
end

"The parameter vector of a `*_point.csv` file, in Dynare.jl's order of the estimated parameters."
function read_occbin_smoother_point(path, context)
    p = CSV.File(path; comment = "#", stringtype = String)
    value = Dict(r.name => Float64(r.value) for r in p)
    names = Dynare.matlab_parameter_name.(Dynare.get_parameter_names(context.work.estimated_parameters))
    return [value[n] for n in names]
end

"Largest gap of each stage and quantity of a `*_trace.csv` file, against a `trace` of occbin_dsge_smoother."
function occbin_smoother_trace_gaps(path, trace, s)
    tr = CSV.File(path; comment = "#", stringtype = String, types = Dict(:value => Float64))
    idx = Dict(n => i for (i, n) in enumerate(s.endogenous_names))
    xidx = Dict(n => i for (i, n) in enumerate(s.exogenous_names))
    oidx = Dict(n => i for (i, n) in enumerate(s.observed_names))
    gap = Dict{String, Float64}()
    for r in tr
        p = trace[r.stage]
        q = r.quantity
        v = q == "alphahat" ? p.alphahat[idx[r.name], r.period] :
            q == "alphahat0" ? p.alphahat0[idx[r.name]] :
            q == "ahat" ? p.ahat[idx[r.name], r.period] :
            q == "etahat" ? p.etahat[xidx[r.name], r.period] :
            q == "epsilonhat" ? p.epsilonhat[oidx[r.name], r.period] :
            error("unexpected trace quantity $q")
        key = r.stage * " " * q
        gap[key] = max(get(gap, key, 0.0), occbin_smoother_testlib_gap(v, r.value))
    end
    return gap
end
