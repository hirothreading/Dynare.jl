# Parity test: what test_occbin_filter_options.jl left out, against MATLAB Dynare 7.2: calib_smoother with OccBin
# constraints, diffuse_filter and kalman_algo; the forecast option of estimation with the diffuse filter and OccBin; the
# error codes of the objectives where the rank condition fails; failed realtime passes of the OccBin smoother with
# diffuse periods. Fixtures, criteria and how to regenerate them: README.md here, "Leftovers".
using Dynare
using CSV
using Dynare.Printf: @printf   # Printf is not a test dependency
using Test

const OFL_DIR = @__DIR__
const OFL_NKM = joinpath(@__DIR__, "..", "occbin_nkm")
const OFL_TOL = 1e-9
const OFL_INPUTS = [joinpath(OFL_NKM, "NKM_common.inc"), joinpath(OFL_NKM, "nkm_data.csv"),
                    joinpath(OFL_NKM, "full_7.2", "NKM_mh_mode_saved.mat"), joinpath(OFL_DIR, "nkm_rw.inc"),
                    joinpath(OFL_DIR, "nkm_rw_linear.inc"), joinpath(OFL_DIR, "unit_forward.inc"),
                    (joinpath(OFL_DIR, "occopt_rw_$d.csv") for d in ("full", "late", "start", "gap"))...]

# Runs that stop in MATLAB on a bug of Dynare (README.md, "Leftovers"): Dynare.jl runs (@test_broken). Not a parity
# test but a consistency check: its smoothed variables and shocks, which don't depend on smoother_redux, against those of
# MATLAB's run without the option
const OFL_MATLAB_STOPS = Dict("rt_draw_63_redux" => "rt_draw_63")

ofl_fixture(file; kw...) = CSV.File(joinpath(OFL_DIR, file); comment = "#", stringtype = String, missingstring = "", kw...)
ofl_gap(j, m) = abs(j - m) / max(1, abs(m))
ofl_clean(s) = strip(replace(replace(String(s), '"' => '\''), r"\s+" => " "))

# name => lines of each '=== name | description' section
function ofl_cases(file)
    cases = Pair{String, Vector{String}}[]
    for l in eachline(joinpath(OFL_DIR, file))
        if startswith(l, "===")
            push!(cases, strip(split(l[4:end], "|")[1]) => String[])
        elseif !startswith(l, "#") && !isempty(strip(l))
            push!(cases[end].second, l)
        end
    end
    return cases
end

# runs `lines` as a .mod file in a temporary folder with the input files: (context or nothing, error message)
function ofl_run(name, lines)
    mktempdir() do tmp
        foreach(f -> cp(f, joinpath(tmp, basename(f))), OFL_INPUTS)
        write(joinpath(tmp, name * ".mod"), join(lines, "\n") * "\n")
        redirect_stdout(devnull) do
            try
                cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp), ""
            catch e
                nothing, String(ofl_clean(sprint(showerror, e)))
            end
        end
    end
end

# runs a case and compares it with the fixtures: the largest gap
function ofl_check_case(name, lines, fx, fr, fs, ff)
    D = Dynare
    vars = collect(propertynames(fx))[5:end]
    ints(x) = parse.(Int, split(string(x)))
    text(q) = coalesce(only(r.text for r in fs if r.case == name && r.quantity == q), "")
    context, msg = ofl_run("l_" * name, lines)
    stops = haskey(OFL_MATLAB_STOPS, name)
    if stops
        @test_broken (context === nothing ? "error" : "ok") == text("status")
        name = OFL_MATLAB_STOPS[name]
    else
        @test (context === nothing ? "error" : "ok") == text("status")
    end
    if context === nothing
        println("  $name: MATLAB: $(first(text("message"), 200)); Julia: $(first(msg, 200))")
        return 0.0
    end
    results = context.results.model_results[1]
    o = results.occbin.smoother
    for r in fs
        r.case == name || continue
        r.quantity in ("error_flag", "warning_flag") && !ismissing(r.value) &&
            @test getproperty(o, Symbol(r.quantity)) == r.value
        # MATLAB's options_ after the run
        r.quantity == "options_lik_init" && @test context.work.likelihood.lik_init == r.value
    end
    for q in ("regime_history", "realtime_regime_history")
        rs = sort([r for r in fr if r.case == name && r.quantity == q], by = r -> r.period)
        isempty(rs) && continue
        hist = getproperty(o, Symbol(q))
        @test [(ints(r.regime), ints(r.start)) for r in rs] == [(Int.(h.regime[1]), Int.(h.regimestart[1])) for h in hist]
    end
    gaps = Dict{String, Float64}()
    rows = [r for r in fx if r.case == name && (!stops || r.quantity == "smoothed")]
    s = results.estimation.smoother
    if isempty(rows)
        @test s === nothing         # MATLAB stored no smoother results
    else
        endo, exo = String.(s.endogenous_names), String.(s.exogenous_names)
        for r in rows, v in vars
            x = getproperty(r, v)
            ismissing(x) && continue
            i = findfirst(==(String(v)), endo)
            jl = if r.quantity == "smoothed"
                i === nothing ? s.smoothed_shocks[r.period, findfirst(==(String(v)), exo)] : s.smoothed_variables[r.period, i]
            elseif r.quantity == "updated"
                s.updated_variables[r.period, i]
            else
                s.filtered_variables_k_step_ahead[findfirst(==(r.step), s.filter_step_ahead), i, r.period]
            end
            gaps[r.quantity] = max(get(gaps, r.quantity, 0.0), ofl_gap(jl, x))
        end
        @test haskey(gaps, "smoothed")
    end
    rows = [r for r in ff if r.case == name]
    if !isempty(rows)
        f = D.forecast_results(context)
        @test Set(r.variable for r in rows) == Set(keys(f.Mean))
        for field in unique(r.field for r in rows)
            d = getproperty(f, Symbol(field))
            @test length(d) == length(unique(r.variable for r in rows if r.field == field))
            gaps[field] = maximum(ofl_gap(d[r.variable][r.h], r.value) for r in rows if r.field == field)
        end
    end
    isempty(gaps) && return 0.0
    println("  $name$(stops ? " (smoother_redux; MATLAB without)" : ""): ", join(["$q $(round(g, sigdigits = 2))" for (q, g) in sort!(collect(gaps))], ", "))
    for (q, g) in gaps
        @test g <= OFL_TOL
    end
    return maximum(values(gaps))
end

@testset "OccBin with the diffuse filter, leftovers (MATLAB Dynare 7.2)" begin
    D = Dynare
    @testset "calib_smoother and forecast" begin
        fx = ofl_fixture("fixtures_leftovers.csv")
        fr = ofl_fixture("fixtures_leftovers_regimes.csv")
        fs = ofl_fixture("fixtures_leftovers_status.csv"; types = Dict(:value => Float64))
        ff = ofl_fixture("fixtures_leftovers_forecast.csv"; types = Dict(:value => Float64))
        maxgap = 0.0
        for (name, lines) in ofl_cases("cases_leftovers.txt")
            @testset "$name" begin
                maxgap = max(maxgap, ofl_check_case(name, lines, fx, fr, fs, ff))
            end
        end
        @printf("  largest gap %.2e\n", maxgap)
    end

    @testset "error codes" begin
        fx = ofl_fixture("fixtures_leftovers_codes.csv"; types = Dict(:value => Float64))
        inputs = Dict("rw" => "nkm_rw.inc", "rwlin" => "nkm_rw_linear.inc", "forward" => "unit_forward.inc")
        setup = Dict("pkf" => "occbin_setup(likelihood_piecewise_kalman_filter);",
                     "ivf" => "occbin_setup(likelihood_inversion_filter);", "linear" => "")
        rows = Dict{NTuple{4, String}, Dict{String, Float64}}()
        for r in fx
            r.quantity == "param" || (get!(Dict{String, Float64}, rows, (r.model, r.filter, string(r.lik_init), r.point))[r.quantity] = r.value)
        end
        for (model, filter) in (("rw", "pkf"), ("rw", "ivf"), ("rwlin", "linear"), ("forward", "linear"))
            context, msg = ofl_run("codes_$(model)_$filter", ["@#include \"$(inputs[model])\""; setup[filter]])
            @test context isa D.Context
            isempty(context.work.occbin.constraints) || D.set_occbin_likelihood_trap!(context, false)
            varobs = context.work.observed_variables
            names = D.get_parameter_names(context.work.estimated_parameters)
            Y = D.get_transposed_data!(context, joinpath(OFL_DIR, "occopt_rw_full.csv"), D.EstimationOptions().data, varobs,
                                       D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
            for k in sort!([k for k in keys(rows) if k[1] == model && k[2] == filter])
                context.work.likelihood = D.check_likelihood_options(D.LikelihoodOptions(lik_init = parse(Int, k[3])))
                objective = D.newrat_objective(context, Y, varobs)
                θ = [only(r.value for r in fx if r.quantity == "param" && r.model == model && r.point == k[4] && r.name == n) for n in names]
                m = rows[k]
                fval, code, penalty, _ = objective(θ)
                g = isfinite(m["fval"]) ? ofl_gap(fval, m["fval"]) : (fval == m["fval"] ? 0.0 : Inf)
                ok = code == m["info1"] && ofl_gap(penalty, m["info4"]) <= OFL_TOL && g <= OFL_TOL
                ok || @printf("  %s: MATLAB info %d, %.17g, fval %.14g; Julia info %d, %.17g, fval %.14g\n", join(k, " "), m["info1"],
                              m["info4"], m["fval"], code, penalty, fval)
                if model == "forward" && k[3] == "1"
                    # MATLAB solves the model: its unit root counts as unstable. Dynare.jl's solver, whose criterion is
                    # 1 + 1e-6, doesn't (README.md, "Leftovers"): 50, not the failed rank condition 5
                    @test_broken code == m["info1"]
                    @test code == 50
                    continue
                end
                @test code == m["info1"]
                @test ofl_gap(penalty, m["info4"]) <= OFL_TOL
                @test g <= OFL_TOL
            end
        end
    end
end
