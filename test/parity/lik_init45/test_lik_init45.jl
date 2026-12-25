# Parity test: lik_init = 4 (the Riccati equation of the Kalman filter) and 5 (Harvey_scale_factor on the unit roots) in the
# linear likelihood, the OccBin likelihoods and the smoothers against MATLAB Dynare 7.2. What the reference is for
# lik_init = 4 (Dynare's mex file does not load on the machine of the fixtures), the cases and how to regenerate the
# fixtures: README.md here.
using Dynare
using Dynare.LinearAlgebra
using Dynare.Printf: @printf   # Printf is not a test dependency
using Test

include(joinpath(@__DIR__, "..", "measured_noise.jl"))

const L45_DIR = @__DIR__
const L45_PARITY = joinpath(L45_DIR, "..")
const L45_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)
const L45_INPUTS = [[joinpath(L45_DIR, f) for f in ("l45_unit.inc", "l45_sw.inc")];
                    [joinpath(L45_PARITY, "likelihood_filters", f) for f in ("tr_common.inc", "data.csv", "tr_data_missing.csv")];
                    [joinpath(L45_PARITY, "sw2007", f) for f in ("sw2007_common.inc", "usmodel_data.csv", "usmodel_mode.mat")];
                    [joinpath(L45_PARITY, "covariance_checks", f) for f in ("ccs_diffuse.csv", "ccs_diffuse_missing.csv")];
                    [joinpath(L45_PARITY, "occbin_nkm", f) for f in ("NKM_common.inc", "nkm_data.csv", joinpath("full_7.2", "NKM_mh_mode_saved.mat"))];
                    joinpath(L45_PARITY, "occbin_ivf", "nkm_data_missing_ivf.csv");
                    [joinpath(L45_PARITY, "occbin_filter_options", f) for f in ("nkm_rw.inc", "occopt_rw_full.csv", "occopt_rw_late.csv", "occopt_rw_start.csv")]]

# {(part, case, quantity) => text} and {(part, case, object) => values}
function l45_info()
    d = Dict{NTuple{3, String}, String}()
    for l in eachline(joinpath(L45_DIR, "fixtures_info.csv"))
        (startswith(l, "#") || startswith(l, "part,case")) && continue
        f = split(l, ','; limit = 4)
        d[(String(f[1]), String(f[2]), String(f[3]))] = strip(f[4], '"')
    end
    return d
end
function l45_values()
    d = Dict{NTuple{3, String}, Vector{Float64}}()
    for l in eachline(joinpath(L45_DIR, "fixtures_values.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        d[(String(f[1]), String(f[2]), String(f[3]))] = parse.(Float64, f[4:end])
    end
    return d
end

# [(fields of the header, lines)] of each '=== name | field | ...' section
function l45_cases(file)
    cases = Tuple{Vector{String}, Vector{String}}[]
    for l in eachline(joinpath(L45_DIR, file))
        if startswith(l, "===")
            push!(cases, (String.(strip.(split(l[4:end], "|"))), String[]))
        elseif !startswith(l, "#") && !isempty(strip(l))
            push!(cases[end][2], l)
        end
    end
    return cases
end

# runs `lines` as a .mod file in a temporary folder with the input files: (context or nothing, error message)
function l45_run(name, lines)
    mktempdir() do tmp
        foreach(f -> cp(f, joinpath(tmp, basename(f))), L45_INPUTS)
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

l45_gap(j, m) = (isnan(j) && isnan(m)) ? 0.0 : j == m ? 0.0 : abs(j - m) / max(1, abs(m))
l45_maxgap(j, m) = length(j) == length(m) ? maximum(l45_gap.(j, m); init = 0.0) : Inf

# the observations of the estimation (variable x period), stored as the estimation command does (row numbers of the file)
function l45_data!(context, file, first_obs, nobs = typemax(Int))
    D = Dynare
    varobs = context.work.observed_variables
    table = D.read_datafile(only(f for f in L45_INPUTS if basename(f) == file), varobs)
    rows = first_obs:min(size(table, 1), first_obs + min(nobs, size(table, 1)) - 1)
    names = D.column_labels(table)
    data = Matrix(table)
    Y = Matrix{Union{Missing, Float64}}(undef, length(varobs), length(rows))
    for (i, v) in enumerate(varobs), (k, r) in enumerate(rows)
        x = data[r, findfirst(==(Symbol(v)), names)]
        Y[i, k] = (ismissing(x) || isnan(x)) ? missing : Float64(x)
    end
    context.work.data = D.AxisArrayTable(Matrix(transpose(Y)), D.row_labels(table)[rows], Symbol.(varobs))
    return Y
end

# the settings of make_fixtures.m: kalman_algo, lik_init, presample, use_univariate_filters_if_singularity_is_detected, and
# whether the Riccati equation is solved
function l45_setting!(context, name, mex_loads)
    base = split(name, '_')
    ka = "ka2" in base ? 2 : 0
    li = base[1] == "default" ? 1 : parse(Int, base[1][4])
    context.work.likelihood = Dynare.check_likelihood_options(
        Dynare.LikelihoodOptions(kalman_algo = ka, lik_init = li, presample = "pre4" in base ? 4 : 0,
                                 use_univariate_filters_if_singularity_is_detected = !("nouni" in base)))
    # 'lik4': Dynare as installed, whose likelihood switches to lik_init = 1 where the mex file doesn't load
    Dynare.set_riccati_solver!(context, base[1] == "lik4s" || mex_loads)
    return nothing
end

# The variances of the OccBin smoother with lik_init = 5 on the model with a unit root are ill conditioned: the initial variance
# of ylev and zrw is 10, for states with standard deviations near 0.005 (as lik_init = 2 in ../occbin_filter_options). Every
# case with that setting is listed, with MATLAB's movement (rows `variance_move`): the measured-noise criterion
l45_ill_conditioned_variances(name) = startswith(name, "rw") && occursin("_pkf_5", name)

# Known difference (README.md, "Where the Riccati equation has no usable solution"): Smets and Wouters (2007) without
# measurement errors, lik_init = 4. The pencil of the Riccati equation has eigenvalues on the unit circle, which rounding
# puts inside or outside: Dynare's mex file then finds a solution or switches to lik_init = 1, from one parameter vector to
# the next (and from one perturbed run to the next: rows `switch_noise`). Dynare.jl always switches. Where MATLAB's base
# run found a solution: @test_broken
l45_unit_circle(part, name, setting) = part == "a" && name == "sw" && startswith(setting, "lik4") && !startswith(setting, "lik4s")

const L45_INFO = l45_info()
const L45_VALUES = l45_values()

# minus the log posterior and the terms of the likelihood, as newrat_objective returns them (code -1: a failure)
function l45_posterior(context, Y, varobs)
    problem = Dynare.DSGELogPosteriorDensity(context, Y, varobs)
    return function (θ)
        lp = problem(θ)
        return isfinite(lp) ? (-lp, 0, 0.0, [NaN; problem.ssws.lik]) : (Inf, -1, 0.0, Float64[])
    end
end

# compares the objective of `context` with MATLAB's at every point of a case and setting; returns the largest gap
function l45_check_objective(context, part, name, setting, file, Y, points, θs)
    D = Dynare
    data = splitext(file)[1]
    varobs = context.work.observed_variables
    last_error = Ref{Any}(nothing)
    # newrat's objective doesn't take missing observations yet: there the log posterior and the terms of the likelihood
    # (info codes and penalties are then not compared)
    codes = part == "b" || !any(ismissing, Y)
    objective = codes ? D.newrat_objective(context, Y, varobs; last_error = last_error) : l45_posterior(context, Y, varobs)
    maxgap = 0.0
    for point in points
        tag = "$setting/$data/$point"
        last_error[] = nothing
        fval, code, penalty, lik = objective(θs[point])
        if haskey(L45_INFO, (part, name, "error:$tag"))
            # MATLAB stops in the Kalman filter (a matrix of the wrong size)
            @test !isfinite(fval) && last_error[] isa ErrorException && occursin("lik_init = 5", last_error[].msg)
            continue
        end
        m = L45_VALUES[(part, name, "objective:$tag")]
        g = isfinite(m[3]) ? l45_gap(fval, m[3]) : (fval == m[3] ? 0.0 : Inf)
        noise = get(L45_VALUES, (part, name, "nan_noise:$tag"), nothing)
        if noise !== nothing && m[1] == 45 && noise[1] > 0 && code == 0
            # an observed variable has a variance of zero up to rounding, whose sign makes the result NaN (info 45) or not:
            # MATLAB gives a value too in some of its runs with the parameters moved by 1e-13 (README.md, "Zero variances")
            @test measured_noise_nan_check("$name $tag", fval, noise...).ok
            continue
        elseif l45_unit_circle(part, name, setting) && L45_INFO[(part, name, "switched_to_1:$tag")] == "0"
            flips = get(L45_VALUES, (part, name, "switch_noise:$tag"), [NaN])[1]
            @printf("  %s %s: MATLAB's solver finds a solution, fval %.10g (it switches to lik_init = 1 in %g of 4 perturbed runs); Dynare.jl switches, fval %.10g: @test_broken\n",
                    name, tag, m[3], flips, fval)
            @test code == m[1]
            @test_broken g <= L45_TOL
            continue
        end
        move = get(L45_VALUES, (part, name, "move:$tag"), nothing)
        if move !== nothing && code == 0
            # the piecewise Kalman filter from the solution of the Riccati equation: measured-noise criterion (README.md)
            @test code == m[1]
            @test measured_noise_check("$name $tag", fval, m[3], only(move)).ok
            @test l45_gap(-D.DSGELogPosteriorDensity(context, Y, varobs)(θs[point]), fval) <= L45_TOL
            @test measured_noise_check("$name $tag terms", lik[2:end], L45_VALUES[(part, name, "dlik:$tag")],
                                       L45_VALUES[(part, name, "dlik_move:$tag")]).ok
            continue
        end
        ok = code == m[1] && l45_gap(penalty, m[2]) <= L45_TOL && g <= L45_TOL
        ok || @printf("  %s %s: MATLAB info %d, %.17g, fval %.14g; Julia info %d, %.17g, fval %.14g; gap %.1e\n", name, tag, m[1], m[2],
                      m[3], code, penalty, fval, g)
        @test code == m[1]
        @test l45_gap(penalty, m[2]) <= L45_TOL
        @test g <= L45_TOL
        isfinite(g) && (maxgap = max(maxgap, g))
        # the posterior density (the MCMC's)
        lp = D.DSGELogPosteriorDensity(context, Y, varobs)(θs[point])
        @test m[1] == 0 ? l45_gap(-lp, m[3]) <= L45_TOL : !isfinite(lp)
        # minus the log density of each period
        dlik = get(L45_VALUES, (part, name, "dlik:$tag"), Float64[])
        if !isempty(dlik)
            gd = l45_maxgap(lik[2:end], dlik)
            gd <= L45_TOL || @printf("  %s %s: terms of the periods, gap %.1e\n", name, tag, gd)
            @test gd <= L45_TOL
            maxgap = max(maxgap, gd)
        end
    end
    return maxgap
end

# the initial variance of the likelihood at the point of the last evaluation, against MATLAB's Pstar
function l45_check_variance(context, part, name, setting, file, T, R, Q, Z, H, ids)
    tag = "$setting/$(splitext(file)[1])/prior_mean"
    haskey(L45_INFO, (part, name, "states:$tag")) || return NaN
    states = split(L45_INFO[(part, name, "states:$tag")], ';')
    P = Dynare.likelihood_initial_variance(context, T, R, Q, Z, H, ids)
    names = Dynare.get_endogenous(context.symboltable)[ids]
    p = [findfirst(==(s), names) for s in states]
    # MATLAB's order of the state vector
    @test names[Dynare.matlab_state_order(context, ids)] == states
    M = reduce(vcat, transpose(L45_VALUES[(part, name, "Pstar:$tag:$s")]) for s in states)
    g = l45_maxgap(vec(P[p, p]), vec(M))
    g <= L45_TOL || @printf("  %s %s: initial variance, gap %.1e\n", name, tag, g)
    @test g <= L45_TOL
    return g
end

function l45_points(context, part, name)
    mnames = split(L45_INFO[(part, name, "parameters")], ';')
    jnames = Dynare.matlab_parameter_name.(Dynare.get_parameter_names(context.work.estimated_parameters))
    order = [findfirst(==(n), mnames) for n in jnames]
    points = sort!([k[3][7:end] for k in keys(L45_VALUES) if k[1] == part && k[2] == name && startswith(k[3], "point:")])
    return points, Dict(p => L45_VALUES[(part, name, "point:$p")][order] for p in points)
end

@testset verbose = true "lik_init = 4 and 5 (MATLAB Dynare 7.2)" begin
    D = Dynare
    mex_loads = L45_INFO[("mex", "mex", "loads")] == "1"

    @testset "the Riccati solver" begin
        # against the equation itself: singular T, correlated state and measurement noise absent, H zero or not
        T = [0.9 0.2 0.0; 0.0 1.0 0.0; 0.3 0.0 0.0]
        QQ = [1.0 0.2 0.1; 0.2 0.5 0.0; 0.1 0.0 0.3]
        Z = [1.0 0.0 0.0; 0.0 1.0 1.0]
        for H in (zeros(2, 2), [0.3 0.1; 0.1 0.2])
            P = D.kalman_steady_state(T, QQ, Z, H)
            K = T * P * Z' / (Z * P * Z' + H)
            @test norm(T * P * T' - K * (Z * P * Z' + H) * K' + QQ - P) <= 1e-13
            @test maximum(abs, eigvals(T - K * Z)) < 1
            @test issymmetric(P) && isposdef(P)
        end
        # no stabilizing solution: an unobserved unit root; the difference of a stationary variable
        @test_throws D.RiccatiError D.kalman_steady_state([1.0 0.0; 0.0 0.5], [1.0 0.0; 0.0 1.0], [0.0 1.0], zeros(1, 1))
        @test_throws D.RiccatiError D.kalman_steady_state([0.5 0.0; -0.5 0.0], [1.0 1.0; 1.0 1.0], [0.0 1.0], zeros(1, 1))
    end

    @testset "part a: the linear likelihood" begin
        for (header, lines) in l45_cases("cases_likelihood.txt")
            name, file, first_obs, settings = header
            @testset "$name" begin
                context, msg = l45_run("a_" * name, lines)
                @test context isa D.Context
                context isa D.Context || (println("  ", msg); continue)
                Y = l45_data!(context, file, parse(Int, first_obs))
                points, θs = l45_points(context, "a", name)
                gaps = String[]
                for setting in split(settings)
                    l45_setting!(context, setting, mex_loads)
                    g = l45_check_objective(context, "a", name, setting, file, Y, points, θs)
                    ssws = D.SSWs(context, Y, context.work.observed_variables)
                    gv = try
                        D.loglikelihood(θs["prior_mean"], context, Y, ssws)
                        l45_check_variance(context, "a", name, setting, file, ssws.T, ssws.R, ssws.Q, ssws.Z, ssws.H, ssws.state_ids)
                    catch e
                        e isa ErrorException || rethrow()
                        NaN
                    end
                    push!(gaps, "$setting $(round(g, sigdigits = 2))" * (isnan(gv) ? "" : " (Pstar $(round(gv, sigdigits = 2)))"))
                end
                println("  $name: ", join(gaps, "; "))
            end
        end
    end

    @testset "part b: the OccBin likelihoods" begin
        setups = Dict("pkf" => "likelihood_piecewise_kalman_filter", "ivf" => "likelihood_inversion_filter")
        me = ["shocks;", "var pi; stderr 0.001;", "var ylev; stderr 0.002;", "end;"]
        for (model, inc, extra, filters) in (("nkm", "NKM_common.inc", String[], ("pkf", "ivf")), ("nkmmissing", "NKM_common.inc", String[], ("pkf",)),
                                             ("rw", "nkm_rw.inc", String[], ("pkf", "ivf")), ("rwme", "nkm_rw.inc", me, ("pkf",))), filter in filters
            name = "$(model)_$filter"
            @testset "$name" begin
                context, msg = l45_run("b_" * name, ["@#include \"$inc\""; extra; "occbin_setup($(setups[filter]));"])
                @test context isa D.Context
                context isa D.Context || (println("  ", msg); continue)
                D.set_occbin_likelihood_trap!(context, false)     # stock Dynare 7.2 (PORTING_STATUS.md, "Local patches")
                points, θs = l45_points(context, "b", name)
                gaps = String[]
                tags = unique([Tuple(split(split(k[3], ':')[2], '/')[1:2]) for k in keys(L45_VALUES) if k[1] == "b" && k[2] == name && startswith(k[3], "objective:")])
                @test !isempty(tags)
                for (setting, data) in sort!(tags)
                    file = data * ".csv"
                    Y = l45_data!(context, file, 1, 120)
                    l45_setting!(context, setting, mex_loads)
                    g = l45_check_objective(context, "b", name, setting, file, Y, points, θs)
                    gv = NaN
                    if filter == "pkf"
                        D.set_estimated_parameters!(context, θs["prior_mean"])
                        m = D.OccbinPKFModel(context)
                        gv = l45_check_variance(context, "b", name, setting, file, m.T0, m.R0, m.Q, m.Z, m.H, m.rv)
                    end
                    push!(gaps, "$setting $data $(round(g, sigdigits = 2))" * (isnan(gv) ? "" : " (Pstar $(round(gv, sigdigits = 2)))"))
                end
                println("  $name: ", join(gaps, "; "))
            end
        end
    end

    # NKM with lik_init 4 and 5: MATLAB's values are in the fixtures of ../occbin_filter_options (which its test skips)
    @testset "part b: lik4 and lik5 of ../occbin_filter_options" begin
        rows = [split(l, ',') for l in eachline(joinpath(L45_PARITY, "occbin_filter_options", "fixtures_likelihood.csv")) if !startswith(l, "#")]
        param = Dict((r[5], r[7]) => parse(Float64, r[8]) for r in rows if r[6] == "param")
        value = Dict(Tuple(r[1:6]) => parse(Float64, r[8]) for r in rows if r[4] in ("lik4", "lik5") && r[6] in ("info1", "info4", "fval"))
        maxgap = 0.0
        @test !isempty(value)
        for (filter, setup) in ("pkf" => "likelihood_piecewise_kalman_filter", "ivf" => "likelihood_inversion_filter")
            context, _ = l45_run("o_" * filter, ["@#include \"NKM_common.inc\"", "occbin_setup($setup);"])
            D.set_occbin_likelihood_trap!(context, false)
            Y = l45_data!(context, "nkm_data.csv", 1, 120)
            names = D.get_parameter_names(context.work.estimated_parameters)
            objective = D.newrat_objective(context, Y, context.work.observed_variables)
            for (setting, point) in unique([(k[4], k[5]) for k in keys(value) if k[1] == "nkm" && k[2] == filter])
                # (that mex file didn't load either: same package, same machine)
                l45_setting!(context, setting, false)
                fval, code, penalty, _ = objective([param[(point, n)] for n in names])
                m(q) = value[("nkm", filter, "full", setting, point, q)]
                g = isfinite(m("fval")) ? l45_gap(fval, m("fval")) : (fval == m("fval") ? 0.0 : Inf)
                (code == m("info1") && g <= L45_TOL) || println("  $filter $setting $point: MATLAB $(m("info1")) $(m("fval")), Julia $code $fval")
                @test code == m("info1")
                @test l45_gap(penalty, m("info4")) <= L45_TOL
                @test g <= L45_TOL
                maxgap = max(maxgap, g)
            end
        end
        println("  largest gap $(round(maxgap, sigdigits = 2))")
    end

    @testset "part c: the smoothers" begin
        for (header, lines) in l45_cases("cases_smoother.txt")
            name, kind = header
            @testset "$name" begin
                text(q) = L45_INFO[("c", name, q)]
                context, msg = l45_run("c_" * name, lines)
                if kind == "mex" && text("status") == "error" && occursin("MEX", text("message"))
                    # Dynare as installed can't call its solver: the smoother has no fallback. Dynare.jl solves the equation, and
                    # stops as MATLAB when that is switched off
                    if context !== nothing
                        D.set_riccati_solver!(context, false)
                        occbin = !isempty(context.work.occbin.constraints)
                        varobs = context.work.observed_variables
                        Y = Matrix(transpose(Matrix{Union{Missing, Float64}}(Matrix(context.work.data))))
                        smoother() = occbin ? D.occbin_dsge_smoother(context, Y, varobs) : D.dsge_smoother(context, Y, varobs)
                        @test_throws "the Riccati equation can't be solved" smoother()
                    else
                        # no solution at all (Smets and Wouters (2007) without measurement errors)
                        @test occursin("the Riccati equation can't be solved", msg)
                    end
                    continue
                end
                @test (context === nothing ? "error" : "ok") == text("status")
                if context === nothing
                    text("status") == "error" || println("  $name: ", first(msg, 400))
                    text("status") == "error" && println("  $name: MATLAB: ", text("message"), " | Julia: ", first(msg, 250))
                    continue
                end
                results = context.results.model_results[1]
                s = results.estimation.smoother
                endo, exo, obs = String.(s.endogenous_names), String.(s.exogenous_names), String.(s.observed_names)
                gaps = Dict{String, Float64}()
                noisy = NTuple{3, Vector{Float64}}[]     # Julia, MATLAB, MATLAB's movement
                for ((part, c, object), m) in L45_VALUES
                    (part == "c" && c == name) || continue
                    q, v = String.(split(object, ':'))
                    q == "variance_move" && continue
                    i = findfirst(==(v), endo)
                    jl = if q == "SmoothedVariables"
                        s.smoothed_variables[:, i]
                    elseif q == "UpdatedVariables"
                        s.updated_variables[:, i]
                    elseif q == "SmoothedShocks"
                        s.smoothed_shocks[:, findfirst(==(v), exo)]
                    elseif q == "SmoothedMeasurementErrors"
                        s.smoothed_measurement_errors[:, findfirst(==(v), obs)]
                    elseif q == "variance"
                        s.state_uncertainty[i, i, :]
                    else
                        s.filtered_variables_k_step_ahead[end, i, :]
                    end
                    if q == "variance" && l45_ill_conditioned_variances(name)
                        push!(noisy, (jl, m, L45_VALUES[("c", name, "variance_move:$v")]))
                        continue
                    end
                    gaps[q] = max(get(gaps, q, 0.0), l45_maxgap(jl, m))
                end
                @test !isempty(gaps)
                println("  $name: ", join(["$q $(round(g, sigdigits = 2))" for (q, g) in sort!(collect(gaps))], ", "))
                for (q, g) in gaps
                    @test g <= L45_TOL
                end
                if l45_ill_conditioned_variances(name)
                    @test !isempty(noisy)
                    c = measured_noise_check("$name variances", (reduce(vcat, getindex.(noisy, k)) for k in 1:3)...)
                    @test c.listable
                    @test c.ok
                end
                if haskey(L45_INFO, ("c", name, "regimes"))
                    h = results.occbin.smoother.regime_history
                    @test text("regimes") == join([join(Int.(r.regime[1]), " ") * "/" * join(Int.(r.regimestart[1]), " ") for r in h], ";")
                end
            end
        end
    end
end
