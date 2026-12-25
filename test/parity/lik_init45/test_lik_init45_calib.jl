# Parity test: calib_smoother (and shock_decomposition) after estimation(lik_init = 4 or 5), whose value MATLAB Dynare 7.2 keeps in
# options_: linear models and OccBin (piecewise smoother, inversion filter). Cases, reference and how to regenerate the
# fixtures: README.md here, "calib_smoother". Where the fixtures were written on a machine whose kalman_steady_state mex file
# doesn't load, the cases that need it only check that Dynare.jl runs.
using Dynare
using Dynare.Printf: @printf   # Printf is not a test dependency
using Test

include(joinpath(@__DIR__, "..", "measured_noise.jl"))

const L45C_DIR = @__DIR__
const L45C_PARITY = joinpath(L45C_DIR, "..")
const L45C_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)
const L45C_INPUTS = joinpath.(L45C_PARITY, ["lik_init45/l45_unit.inc", "lik_init45/l45_sw.inc", "sw2007/sw2007_common.inc",
                                            "sw2007/usmodel_data.csv", "sw2007/usmodel_mode.mat", "covariance_checks/ccs_diffuse.csv",
                                            "covariance_checks/ccs_diffuse_missing.csv", "occbin_nkm/NKM_common.inc",
                                            "occbin_nkm/nkm_data.csv", "occbin_nkm/full_7.2/NKM_mh_mode_saved.mat",
                                            "occbin_filter_options/nkm_rw.inc", "occbin_filter_options/occopt_rw_full.csv",
                                            "occbin_filter_options/occopt_rw_late.csv"])

# {case => {quantity => text}} and {case => {object => values}}; `skip`: leading columns that select the rows
function l45c_info(file; skip = "")
    d = Dict{String, Dict{String, String}}()
    for l in eachline(joinpath(L45C_DIR, file))
        (startswith(l, "#") || startswith(l, "case,") || !startswith(l, skip)) && continue
        f = split(l[(length(skip) + 1):end], ','; limit = 3)
        length(f) == 3 && (get!(Dict{String, String}, d, String(f[1]))[String(f[2])] = strip(f[3], '"'))
    end
    return d
end
function l45c_values(file; skip = "")
    d = Dict{String, Dict{String, Vector{Float64}}}()
    for l in eachline(joinpath(L45C_DIR, file))
        (startswith(l, "#") || !startswith(l, skip)) && continue
        f = split(l[(length(skip) + 1):end], ',')
        get!(Dict{String, Vector{Float64}}, d, String(f[1]))[String(f[2])] = parse.(Float64, f[3:end])
    end
    return d
end

# [(name, kind, lines)] of each '=== name | kind' section
function l45c_cases(file)
    cases = Tuple{String, String, Vector{String}}[]
    for l in eachline(joinpath(L45C_DIR, file))
        if startswith(l, "===")
            push!(cases, (String.(strip.(split(l[4:end], "|")))..., String[]))
        elseif !startswith(l, "#") && !isempty(strip(l))
            push!(cases[end][3], l)
        end
    end
    return cases
end

# runs `lines` as a .mod file in a temporary folder with the input files: (context or nothing, error message)
function l45c_run(name, lines)
    mktempdir() do tmp
        foreach(f -> cp(f, joinpath(tmp, basename(f))), L45C_INPUTS)
        write(joinpath(tmp, name * ".mod"), join(lines, "\n") * "\n")
        redirect_stdout(devnull) do
            try
                cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp), ""
            catch e
                nothing, String(strip(replace(sprint(showerror, e), r"\s+" => " ")))
            end
        end
    end
end

l45c_gap(j, m) = length(j) != length(m) ? Inf :
    maximum((isnan(a) && isnan(b)) || a == b ? 0.0 : abs(a - b) / max(1, abs(b)) for (a, b) in zip(j, m); init = 0.0)

# Dynare.jl's series for the object `q:v` of the fixtures
function l45c_series(results, q, v)
    est = results.estimation
    if startswith(q, "shock_decomposition")
        sd = est.shock_decomposition
        i = findfirst(==(v), String.(sd.endogenous_names))
        return sd.shock_decomposition[i, parse(Int, q[(length("shock_decomposition") + 1):end]), :]
    end
    s, info = est.smoother, est.calib_smoother
    q == "initial_state" && return s.initial_state
    i = findfirst(==(v), String.(s.endogenous_names))
    q == "SmoothedVariables" && return s.smoothed_variables[:, i]
    q == "UpdatedVariables" && return s.updated_variables[:, i]
    q == "SmoothedShocks" && return s.smoothed_shocks[:, findfirst(==(v), String.(s.exogenous_names))]
    q == "SmoothedMeasurementErrors" && return s.smoothed_measurement_errors[:, findfirst(==(v), String.(s.observed_names))]
    q == "variance" && return s.state_uncertainty[i, i, :]
    m = match(r"^(filtered|filter_variance|filter_decomposition)(\d*)(?:_(\d+))?$", q)
    m === nothing && error("unknown object $q")
    step = isempty(m[2]) ? 0 : findfirst(==(parse(Int, m[2])), s.filter_step_ahead)
    m[1] == "filtered" && return s.filtered_variables_k_step_ahead[step, i, :]
    j = parse(Int, m[3])
    m[1] == "filter_decomposition" && return info.filter_decomposition[step, i, j, :]
    return step == 0 ? info.variance[i, j, :] : info.k_step_ahead_variances[step, i, j, :]
end

# The variances of the OccBin smoother with lik_init = 5 on the model with a unit root (initial variance 10, states with standard
# deviations near 0.005): every case of that setting, with MATLAB's movement (rows variance_move), as in test_lik_init45.jl
l45c_ill_conditioned(name) = startswith(name, "rw") && occursin("_pkf_5", name)

# compares every object of `fx` with Dynare.jl's results; `move`: MATLAB's movement of the variances (measured-noise criterion)
function l45c_compare(name, results, fx)
    gaps = Dict{String, Float64}()
    noisy = NTuple{3, Vector{Float64}}[]
    for (object, m) in fx
        q, v = String.(split(object, ':'))
        q == "variance_move" && continue
        jl = l45c_series(results, q, v)
        if q == "variance" && l45c_ill_conditioned(name)
            push!(noisy, (jl, m, fx["variance_move:$v"]))
            continue
        end
        k = replace(q, r"\d.*$" => "")
        gaps[k] = max(get(gaps, k, 0.0), l45c_gap(jl, m))
    end
    @test !isempty(gaps)
    println("  $name: ", join(["$q $(round(g, sigdigits = 2))" for (q, g) in sort!(collect(gaps))], ", "))
    for (q, g) in gaps
        @test g <= L45C_TOL
    end
    if l45c_ill_conditioned(name)
        @test !isempty(noisy)
        c = measured_noise_check("$name variances", (reduce(vcat, getindex.(noisy, k)) for k in 1:3)...)
        @test c.listable
        @test c.ok
    end
    return nothing
end

l45c_regimes(results) = join([join(Int.(r.regime[1]), " ") * "/" * join(Int.(r.regimestart[1]), " ")
                              for r in results.occbin.smoother.regime_history], ";")

@testset verbose = true "calib_smoother after estimation(lik_init = 4 or 5) (MATLAB Dynare 7.2)" begin
    D = Dynare
    info = l45c_info("fixtures_calib_info.csv")
    values = l45c_values("fixtures_calib_values.csv")
    mex_loads = info["mex"]["loads"] == "1"
    cases = l45c_cases("cases_calib.txt")
    @test Set(first.(cases)) == setdiff(Set(keys(info)), ["mex"])
    println("  kalman_steady_state in the MATLAB of the fixtures: ", mex_loads ? "loads" : "doesn't load")

    for (name, kind, lines) in cases
        @testset "$name" begin
            text = info[name]
            context, msg = l45c_run("k_" * name, lines)
            needs_mex = kind == "mex" && any(l -> occursin("lik_init=4", l), lines) && !occursin("_ivf_", name)
            if endswith(name, "_nosolution")
                # a unit root without shocks: no stabilizing solution. Dynare.jl's smoother stops
                @test context === nothing && occursin("the Riccati equation can't be solved", msg)
                # so does MATLAB's, unless rounding lets its solver through (README.md, "Where the Riccati equation has no usable solution")
                text["status"] == "error" ? (@test true) : (@test_broken text["status"] == "error")
                continue
            elseif needs_mex && !mex_loads
                # MATLAB can't call its solver there (it stops, in the estimation or in calib_smoother): Dynare.jl runs
                @test text["status"] == "error"
                context === nothing && println("  $name: ", first(msg, 300))
                @test context isa D.Context
                context isa D.Context || continue
                s = context.results.model_results[1].estimation.smoother
                @test s !== nothing && all(isfinite, s.smoothed_variables) && all(isfinite, s.smoothed_shocks)
                continue
            end
            (context === nothing ? "error" : "ok") == text["status"] ||
                println("  $name: MATLAB: $(text["status"]) $(text["message"]); Julia: ", first(msg, 300))
            @test (context === nothing ? "error" : "ok") == text["status"]
            context === nothing && continue
            results = context.results.model_results[1]
            @test context.work.likelihood.lik_init == parse(Int, text["lik_init"])
            haskey(text, "gap_with_estimation") && @test parse(Float64, text["gap_with_estimation"]) == 0
            l45c_compare(name, results, values[name])
            if occursin("_ivf_", name)
                # evaluate_smoother.m doesn't store the regimes of the inversion filter: oo_ keeps those of the estimation command,
                # on 75 periods. The filter runs forward, so its first 60 are those of calib_smoother
                regimes = split(text["regimes"], ';')
                @test length(regimes) == 75 && join(regimes[1:60], ";") == l45c_regimes(results)
            elseif haskey(text, "regimes")
                @test text["regimes"] == l45c_regimes(results)
            end
        end
    end

    # In MATLAB the smoother of calib_smoother is that of the estimation command when the sample and the options are the same
    # (rows gap_with_estimation: 0). So the smoothers of fixtures_values.csv with lik_init = 4 (2013 Mac Pro, Dynare's own
    # solver) are a reference for calib_smoother too, on any machine
    @testset "the estimation smoothers of the Mac Pro" begin
        einfo = l45c_info("fixtures_info.csv"; skip = "c,")
        evalues = l45c_values("fixtures_values.csv"; skip = "c,")
        for (name, kind, lines) in l45c_cases("cases_smoother.txt")
            name in ("yzc_me_4", "nkm_pkf_4", "rw_pkf_4", "nkm_ivf_4", "rw_ivf_4") || continue
            @testset "$name" begin
                @test einfo[name]["status"] == "ok"
                estimation = only(l for l in lines if startswith(l, "estimation("))
                pick(r) = (m = match(r, estimation); m === nothing ? "" : ", " * m.match)
                calib = "calib_smoother(" * match(r"datafile='[^']*'", estimation).match * pick(r"filter_step_ahead=\[[^\]]*\]") *
                        (occursin("nobs=", estimation) ? pick(r"nobs=\d+") : ", nobs=60") * ");"     # 60: the whole file
                # the estimation command on fewer observations: its smoother can't be mistaken for that of calib_smoother
                short = replace(estimation, r", nobs=\d+" => "", "lik_init=4" => "nobs=50, lik_init=4")
                context, msg = l45c_run("e_" * name, vcat(replace(lines, estimation => short), calib))
                context === nothing && println("  $name: ", first(msg, 300))
                @test context isa D.Context
                context isa D.Context || continue
                results = context.results.model_results[1]
                # (these fixtures hold the last step of filter_step_ahead only, as filtered<step>)
                l45c_compare("$name (estimation's)", results, evalues[name])
                haskey(einfo[name], "regimes") && @test einfo[name]["regimes"] == l45c_regimes(results)
            end
        end
    end

    @testset "options that can't work" begin
        unit = ["@#define ORDER = \"yzc\"", "@#define ME = 1", "@#include \"l45_unit.inc\"",
                "estimation(datafile='ccs_diffuse.csv', mode_compute=0, mh_replic=0, nograph, plot_priors=0, lik_init=5);"]
        for (command, message) in (("calib_smoother(datafile='ccs_diffuse.csv', kalman_algo=4);", "only the datafile, first_obs, nobs and kalman_algo = 3 options"),
                                   ("calib_smoother(datafile='ccs_diffuse.csv', diffuse_filter, filtered_vars);", "only the datafile, first_obs, nobs and kalman_algo = 3 options"))
            context, msg = l45c_run("unsupported", vcat(unit, command))
            @test context === nothing && occursin(message, msg)
        end
    end
end
