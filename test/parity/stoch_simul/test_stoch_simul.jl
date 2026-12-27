# Parity of stoch_simul at order 1, 2 and 3 with MATLAB Dynare 7.2.
# Fixtures, cases and how they were made: README.md of this folder (make_fixtures.m, run in MATLAB
# Dynare 7.2 on the arm64 Mac mini). Expected values are read from the fixture CSVs only.
# Tolerance: |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|) for deterministic objects.

using Dynare
using CSV
import Dynare.JSON   # JSON and Random are not test dependencies
using LinearAlgebra
import Dynare.Random
using Dynare.Printf: @printf   # Printf is not a test dependency
using Test
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # PP_72, PP_JULIA_SYNTAX

const SS_DIR = @__DIR__
const SS_TOL = 1e-9
const SS_FULL_MODELS = ("example1", "example2", "caldara2012")
# models with decision-rule fixtures only (stage 1; added 2026-12-21, see README.md): fs2000 (variables
# that are static, purely forward, both, a lead of 2, and a state that only a static equation uses) and
# Smets and Wouters (2007) (linear: MATLAB goes back to order 1 at order 2); cubic (a Hessian that
# is zero at the steady state but not structurally: MATLAB solves at orders 2 and 3) and linear (a
# linear model written with `model;`: MATLAB goes back to order 1) for the zero-Hessian fallback
# (PYDYNARE_TRIAGE.md #960)
const SS_DR_MODELS = ("fs2000", "sw2007", "cubic", "linear")

# status of a case in MATLAB (<model>/cases.csv, written by make_fixtures.m)
ss_case_status(model, case) = only(r.status for r in CSV.File(joinpath(SS_DIR, model, "cases.csv"); comment = "#",
                                                             stringtype = String) if r.case == case)

ss_gap(julia, matlab) = abs(julia - matlab) / max(1.0, abs(matlab))
ss_int(x) = x isa Integer ? Int(x) : parse(Int, x)

ss_fixture(model, kind) = CSV.File(joinpath(SS_DIR, "fixtures_$(model)_$(kind).csv"); comment = "#",
                                   stringtype = String, silencewarnings = true)

# runs <model>/<case>.mod (with common.inc) in a temporary folder
function ss_run(model, case)
    tmp = mktempdir()
    cp(joinpath(SS_DIR, model, "common.inc"), joinpath(tmp, "common.inc"))
    cp(joinpath(SS_DIR, model, "$(case).mod"), joinpath(tmp, "$(case).mod"))
    return cd(() -> dynare(joinpath(tmp, "$(case).mod"), "stoponerror"), tmp)
end

# the stoch_simul statement of the JSON of a model that has run
function ss_statement(context)
    j = JSON.parsefile(joinpath(context.modfileinfo.modfilepath, "model", "json", "modfile.json"))
    return only(s for s in j["statements"] if s["statementName"] == "stoch_simul")
end

ss_error_message(f) = try
    f()
    nothing
catch e
    sprint(showerror, e)
end

# the values of a fixture row in columns c1, c2, ... (missing = padding)
ss_row_values(r) = [getproperty(r, Symbol("c$k")) for k in 1:100 if hasproperty(r, Symbol("c$k")) &&
                    !ismissing(getproperty(r, Symbol("c$k")))]

# largest gap between a Julia array (rows = decision-rule order) and the fixture rows of field f
function ss_dr_gap(dr, fx, case, f)
    rows = [r for r in fx if r.case == case && r.field == f]
    isempty(rows) && return nothing
    A = getfield(dr, Symbol(f))
    g = 0.0
    for r in rows
        v = ss_row_values(r)
        a = A isa AbstractVector ? [A[r.i]] : A[r.i, :]
        length(a) == length(v) || return Inf
        g = max(g, maximum(ss_gap.(a, v)))
    end
    return g
end

# a decision rule built from MATLAB's arrays of a fixture case (decision-rule order), to test the
# code that uses a decision rule independently of the solver
function ss_matlab_dr(context, model, case)
    fx = ss_fixture(model, "dr")
    dr = deepcopy(context.results.model_results[1].stoch_simul.dr)
    for f in ("ghx", "ghu", "ghxx", "ghxu", "ghuu", "ghs2", "ghxxx", "ghxxu", "ghxuu", "ghuuu", "ghxss", "ghuss")
        rows = sort([r for r in fx if r.case == case && r.field == f], by = r -> r.i)
        isempty(rows) && continue
        M = reduce(vcat, [permutedims(ss_row_values(r)) for r in rows])
        setfield!(dr, Symbol(f), f == "ghs2" ? vec(M) : Matrix{Float64}(M))
    end
    dr.order = case == "o3" ? 3 : case == "o1" ? 1 : 2
    return dr
end


# the Julia value of a moments fixture row (quantity, index, row variable) for column variable v
function ss_moment_value(mom, r, v)
    names = mom.var_list
    j = findfirst(==(v), names)
    q = r.quantity
    q == "mean" && return mom.mean[j]
    q == "mean_correction" && return mom.mean_correction[j]
    q == "skewness" && return mom.skewness[j]
    q == "kurtosis" && return mom.kurtosis[j]
    i = findfirst(==(r.name), names)
    q == "var" && return mom.var[i, j]
    q == "contemporaneous_correlation" && return mom.contemporaneous_correlation[i, j]
    q == "autocorr" && return mom.autocorr[ss_int(r.index)][i, j]
    error("unexpected quantity $q")
end

# largest gap over the rows of a moments fixture (case, quantity); NaN = NaN counts as equal
function ss_moments_gap(mom, fx, case, quantity)
    rows = [r for r in fx if r.case == case && r.quantity == quantity]
    isempty(rows) && return nothing
    g = 0.0
    for r in rows, v in mom.var_list
        m = getproperty(r, Symbol(v))
        ismissing(m) && continue
        j = ss_moment_value(mom, r, v)
        g = max(g, (isnan(m) && isnan(j)) ? 0.0 : (isnan(m) || isnan(j)) ? Inf : ss_gap(j, m))
    end
    return g
end

function ss_decomp_gap(mom, fx, case, quantity, exo)
    rows = [r for r in fx if r.case == case && r.quantity == quantity]
    isempty(rows) && return nothing
    g = 0.0
    hs = mom.conditional_variance_decomposition_horizons
    for r in rows, (k, x) in enumerate(exo)
        m = getproperty(r, Symbol(x))
        i = findfirst(==(r.name), mom.var_list)
        j = quantity == "variance_decomposition" ? mom.variance_decomposition[i, k] :
            mom.conditional_variance_decomposition[i, findfirst(==(ss_int(r.index)), hs), k]
        g = max(g, (isnan(m) && isnan(j)) ? 0.0 : ss_gap(j, m))
    end
    return g
end

# MATLAB's oo_ fields present after a case (fixtures_<m>_fields.csv) against Dynare.jl's results
function ss_fields_check(results, model, case, periods)
    ff = ss_fixture(model, "fields")
    mom = periods > 0 ? results.stoch_simul.simulated_moments : results.stoch_simul.theoretical_moments
    ok = true
    for r in ff
        r.case == case || continue
        f = r.field
        sym = Symbol(f)
        hasfield(typeof(mom), sym) || continue
        present = !isempty(getfield(mom, sym))
        if present != (r.present == 1)
            println("  field $f of $case: Julia $(present), MATLAB $(r.present == 1)")
            ok = false
        end
    end
    return ok
end

# the IRFs of a case: largest gap between results.irfs and the fixture
function ss_irf_gap(context, fx, case; shocks = nothing)
    results = context.results.model_results[1]
    rows = [r for r in fx if r.case == case]
    vars = [String(c) for c in propertynames(first(rows)) if !(c in (:case, :shock, :period))]
    exo = String.(Dynare.get_exogenous(context.symboltable))
    exo_long = String.(Dynare.get_exogenous_longname(context.symboltable))
    key(s) = Symbol(allunique(exo_long) ? exo_long[findfirst(==(s), exo)] : s)
    g = 0.0
    for r in rows, v in vars
        t = results.irfs[key(r.shock)]
        cols = collect(Dynare.AxisArrayTables.Tables.columnnames(t))
        g = max(g, ss_gap(Matrix(t)[ss_int(r.period), findfirst(==(Symbol(v)), cols)], getproperty(r, Symbol(v))))
    end
    # the shocks of the fixture and nothing else (with irf_shocks)
    shocks_m = sort(unique([r.shock for r in rows]))
    return g, shocks_m
end

# the JSON stoch_simul statement of a case file (the preprocessor only)
function ss_case_statement(model, case)
    tmp = mktempdir()
    cp(joinpath(SS_DIR, model, "common.inc"), joinpath(tmp, "common.inc"))
    cp(joinpath(SS_DIR, model, "$(case).mod"), joinpath(tmp, "$(case).mod"))
    redirect_stdout(devnull) do
        Dynare.dynare_preprocess(joinpath(tmp, "$(case).mod"), Any[])
    end
    j = JSON.parsefile(joinpath(tmp, case, "model", "json", "modfile.json"))
    return only(s for s in j["statements"] if s["statementName"] == "stoch_simul")
end

# rows of a CSV fixture as a matrix of the columns after the first `skip` ones
ss_matrix(rows, skip) = reduce(vcat, [permutedims([Float64(r[k]) for k in (skip + 1):length(r)]) for r in rows])

ss_shocks(model) = ss_matrix(collect(CSV.File(joinpath(SS_DIR, "shocks_$(model).csv"); comment = "#")), 1)

# (order, pruning, MATLAB decision-rule case) of the simult_ fixture tags
const SS_SIMULT_TAGS = (("o1", 1, false, "o1"), ("o2", 2, false, "o2"), ("o2p", 2, true, "o2"),
                        ("o3", 3, false, "o3"), ("o3p", 3, true, "o3"))

@testset "stoch_simul parity (MATLAB Dynare 7.2)" begin
    D = Dynare

    # --------------------------------------------------------------------------------------------
    @testset "stage 1: steady state and decision rules" begin
        for model in (SS_FULL_MODELS..., SS_DR_MODELS...)
            @testset "$model" begin
                fm = ss_fixture(model, "model")
                q(name) = [r for r in fm if r.quantity == name]
                fx = ss_fixture(model, "dr")
                for (case, modcase) in (("o1", "a_o1"), ("o2", "a_o2"), ("o2k", "d_o2_kord"), ("o3", "a_o3"))
                    order = case == "o3" ? 3 : case == "o1" ? 1 : 2
                    if model in SS_DR_MODELS && ss_case_status(model, modcase) != "ok"
                        # MATLAB failed on this case (sw2007, a linear model with three unused NaN
                        # parameters: k_order_pert refuses at order 3 and with k_order_solver):
                        # nothing to compare with
                        println("  $model $modcase: MATLAB ", ss_case_status(model, modcase), "; not compared")
                        continue
                    end
                    # MATLAB solves at order 1 when the Hessian is zero (no ghxx in the fixture)
                    order > 1 && !any(r.case == case && r.field == "ghxx" for r in fx) && (order = 1)
                    # orders 2 and 3 need the forks of QuasiTriangular and KOrderPerturbations pinned in
                    # Project.toml [sources]: an error here means the environment holds other versions
                    context = ss_run(model, modcase)
                    m = context.models[1]
                    results = context.results.model_results[1]
                    dr = results.stoch_simul.dr
                    endo = String.(D.get_endogenous(context.symboltable))
                    exo = String.(D.get_exogenous(context.symboltable))
                    eidx = Dict(n => i for (i, n) in enumerate(endo))
                    if case == "o1"
                        @testset "parameters, shocks, steady state, ordering" begin
                            pnames = String.(D.get_parameter(context.symboltable))
                            pval(r) = context.work.params[findfirst(==(r.name), pnames)]
                            gp = maximum(ss_gap(pval(r), r.value) for r in q("param") if !isnan(r.value))
                            @printf("  %-12s %-28s gap %.1e\n", model, "parameters", gp)
                            @test gp <= SS_TOL
                            # parameters that the .mod file never sets (sw2007: ccs, cinvs, crdpi): NaN, as
                            # in MATLAB (Dynare.jl left them uninitialised until 2026-12-21)
                            unset = [r for r in q("param") if isnan(r.value)]
                            isempty(unset) || @test all(isnan(pval(r)) for r in unset)
                            xidx = Dict(n => i for (i, n) in enumerate(exo))
                            gs = maximum(ss_gap(m.Sigma_e[xidx[r.name], xidx[r.name2]], r.value) for r in q("Sigma_e"))
                            @test gs <= SS_TOL
                            gy = maximum(ss_gap(results.trends.endogenous_steady_state[eidx[r.name]], r.value)
                                         for r in q("steady_state"))
                            @printf("  %-12s %-28s gap %.1e\n", model, "steady state", gy)
                            @test gy <= SS_TOL
                            @test dr.order_var == [Int(r.value) for r in sort(q("order_var"), by = r -> ss_int(r.index))]
                            @test dr.state_var == [Int(r.value) for r in sort(q("state_var"), by = r -> ss_int(r.index))]
                            cnt = Dict(r.name => Int(r.value) for r in q("count"))
                            @test (dr.nstatic, dr.npred, dr.nboth, dr.nfwrd, dr.nspred) ==
                                  (cnt["nstatic"], cnt["npred"], cnt["nboth"], cnt["nfwrd"], cnt["nspred"])
                            @test dr.ys == results.trends.endogenous_steady_state
                        end
                    end
                    @testset "decision rule $case" begin
                        @test dr.order == order
                        fields = order == 1 ? ("ghx", "ghu", "g_1") :
                            order == 2 ? ("ghx", "ghu", "ghxx", "ghxu", "ghuu", "ghs2", "g_0", "g_1", "g_2") :
                            ("ghx", "ghu", "ghxx", "ghxu", "ghuu", "ghs2", "ghxxx", "ghxxu", "ghxuu", "ghuuu",
                             "ghxss", "ghuss", "g_0", "g_1", "g_2", "g_3")
                        for f in fields
                            g = ss_dr_gap(dr, fx, case, f)
                            g === nothing && continue   # not in the fixture for this case
                            @printf("  %-12s %-4s %-23s gap %.1e\n", model, case, f, g)
                            @test g !== nothing && g <= SS_TOL
                        end
                    end
                end
            end
        end
    end

    # --------------------------------------------------------------------------------------------
    @testset "zero-Hessian fallback and what follows it (fallback/, fixtures_fallback.csv)" begin
        # MATLAB goes back to order 1 when the preprocessor finds the Hessian structurally zero
        # (M_.hessian_eq_zero), restores options_.order at the end of stoch_simul, and a forecast
        # then stops in simult_ (stage 1 compares the decision rules of the models cubic and linear)
        fb = Dict(r.run => r for r in CSV.File(joinpath(SS_DIR, "fixtures_fallback.csv"); comment = "#", stringtype = String))
        for (run, r) in sort(collect(fb), by = first)
            @testset "$run" begin
                tmp = mktempdir()
                for f in readdir(joinpath(SS_DIR, "fallback"))
                    cp(joinpath(SS_DIR, "fallback", f), joinpath(tmp, f))
                end
                cp(joinpath(SS_DIR, "linear", "common.inc"), joinpath(tmp, "common.inc"))
                cp(joinpath(SS_DIR, "sw2007", "common.inc"), joinpath(tmp, "sw2007_ss.inc"))
                context = nothing
                msg = ss_error_message(() -> (context = cd(() -> dynare(joinpath(tmp, "$run.mod"), "stoponerror"), tmp)))
                println("  $run: MATLAB ", r.status, ismissing(r.message) ? "" : " ($(r.message))", "; Dynare.jl ",
                        msg === nothing ? "ok" : "error ($(first(msg, 300)))")
                @test (msg === nothing) == (r.status == "ok")
                msg === nothing || continue
                ss = context.results.model_results[1].stoch_simul
                # MATLAB's oo_.dr after the run: no second-order field after the fallback
                @test ss.dr.order == (occursin("ghxx", r.dr_fields) ? 2 : 1)
                @test ss.options_order == r.order_after
                if run == "linear_o2_sim"
                    # the IRFs of the simulation run (at order 1 after the fallback: deterministic)
                    exo = String.(D.get_exogenous(context.symboltable))
                    irfs = context.results.model_results[1].irfs
                    shock_key = Dict(zip(exo, Symbol.(D.get_exogenous_longname(context.symboltable))))
                    fi = collect(CSV.File(joinpath(SS_DIR, "fixtures_fallback_irf.csv"); comment = "#", stringtype = String))
                    g = 0.0
                    for x in fi
                        e = only(y for y in exo if endswith(x.name, "_" * y))
                        g = max(g, ss_gap(irfs[shock_key[e]][x.index, Symbol(x.name[1:end-length(e)-1])], x.value))
                    end
                    @printf("  %-20s IRFs (%d values) gap %.1e\n", run, length(fi), g)
                    @test !isempty(fi) && g <= SS_TOL
                end
            end
        end
        # the messages: a purely backward model at order 2 (MATLAB's message), a forecast after the
        # fallback (MATLAB stops in simult_ on a missing field; Dynare.jl says why)
        for (run, what) in (("cubic_backward_o2", fb["cubic_backward_o2"].message),
                            ("linear_o2_forecast", "stoch_simul solved the model at order 1"),
                            ("linear_o3_forecast", "stoch_simul solved the model at order 1"),
                            ("sw2007_o2_forecast", "stoch_simul solved the model at order 1"))
            tmp = mktempdir()
            for f in readdir(joinpath(SS_DIR, "fallback"))
                cp(joinpath(SS_DIR, "fallback", f), joinpath(tmp, f))
            end
            cp(joinpath(SS_DIR, "linear", "common.inc"), joinpath(tmp, "common.inc"))
            cp(joinpath(SS_DIR, "sw2007", "common.inc"), joinpath(tmp, "sw2007_ss.inc"))
            msg = ss_error_message(() -> cd(() -> dynare(joinpath(tmp, "$run.mod"), "stoponerror"), tmp))
            @test msg !== nothing && occursin(what, msg)
        end
    end

    # --------------------------------------------------------------------------------------------
    @testset "stage 2: options and order-1 outputs" begin
        @testset "options" begin
            # every key of the 7.2 manual is read; unknown keys and unported options raise an error
            @test D.StochSimulOptions(Dict{String, Any}("ar" => 8, "order" => 1)).nar == 8
            @test D.StochSimulOptions(Dict{String, Any}("noprint" => false)).display
            @test !D.StochSimulOptions(Dict{String, Any}("noprint" => true)).display
            @test D.StochSimulOptions(Dict{String, Any}("irf_shocks" => Dict("symbol_list" => ["e"]))).irf_shocks == ["e"]
            @test D.StochSimulOptions(Dict{String, Any}("conditional_variance_decomposition" => [1, 4])).conditional_variance_decomposition == [1, 4]
            @test D.StochSimulOptions(Dict{String, Any}("qz_criterium" => 1.0001)).LRE_options.generalized_schur.criterium == 1.0001
            @test D.StochSimulOptions(Dict{String, Any}(); symbol_list = ["y", "c"]).var_list == ["y", "c"]
            for (k, v, what) in (("nar", 3, "is unknown"), ("qz_zero_threshold", 1e-5, "not supported"),
                                 ("dr_logarithmic_reduction", true, "not supported"),
                                 ("aim_solver", true, "not available"), ("TeX", true, "not supported"),
                                 ("partial_information", true, "not supported"),
                                 ("simul_replic", 2, "not supported"), ("solve_algo", 2, "not supported"))
                msg = ss_error_message(() -> D.StochSimulOptions(Dict{String, Any}(k => v)))
                @test msg !== nothing && occursin(what, msg)
            end
        end
        for model in SS_FULL_MODELS
            @testset "$model" begin
                fm = ss_fixture(model, "moments")
                fd = ss_fixture(model, "decomp")
                fi = ss_fixture(model, "irf")
                fx = ss_fixture(model, "dr")
                exo = nothing
                for case in ("a_o1", "d_o1_ar8", "d_o1_nomoments", "d_o1_nodecomp_nocorr")
                    context = ss_run(model, case)
                    results = context.results.model_results[1]
                    mom = results.stoch_simul.theoretical_moments
                    exo = String.(D.get_exogenous(context.symboltable))
                    @test ss_fields_check(results, model, case, 0)
                    mcase = case == "d_o1_nodecomp_nocorr" ? "a_o1" : case   # the same numbers as a_o1 (README)
                    case == "d_o1_nomoments" && continue
                    for q in ("mean", "var", "autocorr", "contemporaneous_correlation")
                        # contemporaneous_correlation is an option of a_o1 only
                        q == "contemporaneous_correlation" && case != "a_o1" && continue
                        g = ss_moments_gap(mom, fm, mcase, q)
                        g === nothing && continue
                        @printf("  %-12s %-21s %-27s gap %.1e\n", model, case, q, g)
                        @test g <= SS_TOL
                    end
                    case == "d_o1_ar8" && @test length(mom.autocorr) == 8
                    case == "d_o1_nodecomp_nocorr" && continue
                    for q in ("variance_decomposition", "conditional_variance_decomposition")
                        g = ss_decomp_gap(mom, fd, case, q, exo)
                        g === nothing && continue
                        @printf("  %-12s %-21s %-27s gap %.1e\n", model, case, q, g)
                        @test g <= SS_TOL
                    end
                end
                @testset "IRFs at order 1" begin
                    for case in ("c_o1", "c_o1_rel", "c_o1_shocks")
                        context = ss_run(model, case)
                        g, shocks_m = ss_irf_gap(context, fi, case)
                        @printf("  %-12s %-21s %-27s gap %.1e\n", model, case, "irfs", g)
                        @test g <= SS_TOL
                        @test length(context.results.model_results[1].irfs) == length(shocks_m)
                    end
                end
                @testset "dr = cycle_reduction" begin
                    context = ss_run(model, "d_o1_cr")
                    dr = context.results.model_results[1].stoch_simul.dr
                    for f in ("ghx", "ghu")
                        g = ss_dr_gap(dr, fx, "o1", f)
                        @printf("  %-12s %-21s %-27s gap %.1e\n", model, "d_o1_cr", f, g)
                        @test g <= SS_TOL
                    end
                end
                @testset "options that raise an error" begin
                    msg = ss_error_message(() -> ss_run(model, "d_o1_lr"))
                    @test msg !== nothing && occursin("logarithmic_reduction is not supported yet", msg)
                    # dr = aim (d_o1_aim.mod): the pinned preprocessor (jll 7.0) rejects it with a
                    # syntax error, which dynare() prints without raising (Known discrepancies);
                    # the option aim_solver raises an error (testset "options"). The 7.2
                    # preprocessor (DYNARE_PREPROCESSOR) accepts it: Dynare.jl's error
                    if PP_72
                        msg = ss_error_message(() -> ss_run(model, "d_o1_aim"))
                        @test msg !== nothing && occursin("dr = aim is not available in Dynare.jl", msg)
                    end
                end
                @testset "variables after the command (symbol_list): the same numbers for a subset" begin
                    context = ss_run(model, "a_o1")
                    full = context.results.model_results[1].stoch_simul.theoretical_moments
                    st = ss_statement(context)
                    names = full.var_list[[3, 1]]
                    st["symbol_list"] = names
                    st["options"]["irf"] = 5
                    D.stoch_simul!(context, st)
                    sub = context.results.model_results[1].stoch_simul.theoretical_moments
                    @test sub.var_list == names
                    @test sub.var == full.var[[3, 1], [3, 1]]
                    @test sub.mean == full.mean[[3, 1]]
                    @test all(isapprox(a, b[[3, 1], [3, 1]], rtol = 1e-12) for (a, b) in zip(sub.autocorr, full.autocorr))
                    @test sub.variance_decomposition ≈ full.variance_decomposition[[3, 1], :] rtol = 1e-12
                    irfs = context.results.model_results[1].irfs
                    @test all(size(t) == (5, 2) for t in values(irfs))
                end
            end
        end
    end

    # --------------------------------------------------------------------------------------------
    @testset "stage 3: simulations" begin
        for model in SS_FULL_MODELS
            @testset "$model" begin
                context = ss_run(model, "b2_o1")
                results = context.results.model_results[1]
                n = context.models[1].endogenous_nbr
                ys = results.trends.endogenous_steady_state
                ex = ss_shocks(model)
                fs = collect(ss_fixture(model, "simult"))
                @testset "simult_ with MATLAB's shocks" begin
                    # Dynare.jl's own decision rules at orders 2 and 3 (compared with MATLAB's in stage 1)
                    julia_dr = Dict{Int, Any}(1 => results.stoch_simul.dr)
                    for (o, c) in ((2, "a_o2"), (3, "a_o3"))
                        julia_dr[o] = ss_run(model, c).results.model_results[1].stoch_simul.dr
                    end
                    for (tag, order, pruning, drcase) in SS_SIMULT_TAGS
                        # MATLAB's decision rule and Dynare.jl's own
                        drs = [("MATLAB dr", ss_matlab_dr(context, model, drcase))]
                        haskey(julia_dr, order) && push!(drs, ("Julia dr", julia_dr[order]))
                        for (label, dr) in drs, start in ("", "_y0")
                            rows = sort([r for r in fs if r.case == "simult_$(tag)$(start)"], by = r -> r.period)
                            expected = ss_matrix(rows, 2)
                            y0 = start == "" ? ys : ys .+ 0.01*cos.(1:n)
                            @test maximum(abs.(expected[1, :] .- y0)) <= 1e-12
                            Y = Dynare.simult_(y0, dr, ex; order = order, pruning = pruning)
                            g = maximum(ss_gap.(Y', expected))
                            @printf("  %-12s simult_%-7s %-10s gap %.1e\n", model, tag * start, label, g)
                            @test g <= SS_TOL
                        end
                    end
                end
                @testset "stoch_simul(periods = 100, drop = 30) with MATLAB's shocks" begin
                    fp = collect(ss_fixture(model, "stoch_simul_paths"))
                    fm = ss_fixture(model, "moments")
                    fd = ss_fixture(model, "decomp")
                    exo = String.(Dynare.get_exogenous(context.symboltable))
                    nx = length(exo)
                    for (case, drcase) in (("b2_o1", nothing), ("b2_o1", "o1"), ("b2_o2", "o2"),
                                           ("b2_o2p", "o2"), ("b2_o3", "o3"), ("b2_o3p", "o3"))
                        rows = sort([r for r in fp if r.case == case], by = r -> r.period)
                        P = ss_matrix(rows, 2)
                        X = P[:, 1:nx]
                        st = ss_case_statement(model, case)
                        options = Dynare.StochSimulOptions(st["options"])
                        dr = drcase === nothing ? nothing : ss_matlab_dr(context, model, drcase)
                        Dynare.stoch_simul_core!(context, Dynare.DynamicWs(context), options;
                                                 exo_simul = X, decision_rule = dr)
                        ss = results.stoch_simul
                        label = drcase === nothing ? "Julia dr" : "MATLAB dr"
                        @test ss.exo_simul == X
                        g = maximum(ss_gap.(ss.endo_simul', P[:, nx + 1:end]))
                        @printf("  %-12s %-7s %-9s %-27s gap %.1e\n", model, case, label, "endo_simul", g)
                        @test g <= SS_TOL
                        # the table of results.simulations: the initial value and the paths
                        @test Matrix(results.simulations[end].data)[2:end, :] == ss.endo_simul'
                        mom = ss.simulated_moments
                        @test ss_fields_check(results, model, case, 100)
                        for q in ("mean", "var", "skewness", "kurtosis", "autocorr", "contemporaneous_correlation")
                            g = ss_moments_gap(mom, fm, case, q)
                            @printf("  %-12s %-7s %-9s %-27s gap %.1e\n", model, case, label, q, g)
                            @test g !== nothing && g <= SS_TOL
                        end
                        g = ss_decomp_gap(mom, fd, case, "variance_decomposition", exo)
                        @printf("  %-12s %-7s %-9s %-27s gap %.1e\n", model, case, label, "variance_decomposition", g)
                        @test g !== nothing && g <= SS_TOL
                    end
                end
                @testset "Dynare.jl's own draws (smoke test)" begin
                    st = ss_case_statement(model, "b2_o1")
                    Dynare.stoch_simul!(context, st)
                    ss = results.stoch_simul
                    @test size(ss.exo_simul) == (100, length(Dynare.get_exogenous(context.symboltable)))
                    @test all(isfinite, ss.endo_simul)
                    @test size(ss.endo_simul) == (n, 100)
                end
            end
        end
    end

    # Stage 4 of the stoch_simul parity tests: theoretical moments at order 2 and 3 (MATLAB Dynare 7.2).
    # Uses the helpers of test/parity/stoch_simul/test_stoch_simul.jl (ss_run, ss_matlab_dr, ...).
    # The Julia solver cannot compute order-2/3 decision rules yet, so MATLAB's decision rules
    # (fixtures_<model>_dr.csv, cases o2 and o3) are fed through stoch_simul_core!(...; decision_rule).
    # a_o2: order 2 without pruning (theoretical_moments); a_o2p, a_o3p: pruned state space
    # (pruned_theoretical_moments, ported from disp_th_moments_pruned_state_space.m and
    # +pruned_SS/pruned_state_space_system.m); a_o3: MATLAB stores no theoretical moments.
    @testset "stage 4: theoretical moments at order 2 and 3" begin
        D = Dynare
        @testset "commutation matrix (MATLAB's commutation.m)" begin
            for (n, m) in ((1, 1), (2, 3), (3, 2), (4, 4), (2, 9))
                K = D.pruned_commutation(n, m)
                # MATLAB: reshape(kron(vec(eye(n)), eye(m)), n*m, n*m)
                @test Matrix(K) == reshape(kron(vec(Matrix{Float64}(LinearAlgebra.I, n, n)), Matrix{Float64}(LinearAlgebra.I, m, m)), n*m, n*m)
                X = reshape(collect(1.0:(n*m)), n, m)
                @test K*vec(X) == vec(permutedims(X))
            end
        end
        for model in SS_FULL_MODELS
            @testset "$model" begin
                context = ss_run(model, "a_o1")
                results = context.results.model_results[1]
                fm = ss_fixture(model, "moments")
                fd = ss_fixture(model, "decomp")
                exo = String.(D.get_exogenous(context.symboltable))
                for (case, drcase) in (("a_o2", "o2"), ("a_o2p", "o2"), ("a_o3p", "o3"), ("a_o3", "o3"))
                    st = ss_case_statement(model, case)
                    options = D.StochSimulOptions(st["options"])
                    dr = ss_matlab_dr(context, model, drcase)
                    D.stoch_simul_core!(context, D.DynamicWs(context), options; decision_rule = dr)
                    ss = results.stoch_simul
                    mom = ss.theoretical_moments
                    @test ss.order == dr.order
                    @test ss_fields_check(results, model, case, 0)
                    if case == "a_o3"
                        # order 3 without pruning: MATLAB stores no theoretical moments
                        @test isempty(mom.mean) && isempty(mom.var) && isempty(mom.autocorr) &&
                              isempty(mom.contemporaneous_correlation) && isempty(mom.variance_decomposition) &&
                              isempty(mom.conditional_variance_decomposition)
                        continue
                    end
                    quantities = ("mean", "var", "autocorr", "contemporaneous_correlation")
                    case == "a_o2" && (quantities = (quantities..., "mean_correction"))
                    for q in quantities
                        g = ss_moments_gap(mom, fm, case, q)
                        @printf("  %-12s %-7s %-9s %-36s gap %.1e\n", model, case, "MATLAB dr", q,
                                g === nothing ? NaN : g)   # NaN: no fixture rows
                        @test g !== nothing && g <= SS_TOL
                    end
                    @test length(mom.autocorr) == options.nar
                    case == "a_o2" || @test isempty(mom.mean_correction)
                    @test isempty(mom.skewness) && isempty(mom.kurtosis)
                    if case == "a_o3p"
                        # MATLAB: decompositions only at order 2 (disp_th_moments_pruned_state_space.m)
                        @test isempty(mom.variance_decomposition)
                        @test isempty(mom.conditional_variance_decomposition)
                    else
                        for q in ("variance_decomposition", "conditional_variance_decomposition")
                            g = ss_decomp_gap(mom, fd, case, q, exo)
                            @printf("  %-12s %-7s %-9s %-36s gap %.1e\n", model, case, "MATLAB dr", q,
                                    g === nothing ? NaN : g)   # NaN: no fixture rows
                            @test g !== nothing && g <= SS_TOL
                        end
                        @test mom.conditional_variance_decomposition_horizons == [1, 4, 20]
                    end
                end
            end
        end
    end

    # --------------------------------------------------------------------------------------------
    @testset "stage 5: IRFs at order 2 and 3" begin
        for model in SS_FULL_MODELS
            @testset "$model" begin
                context = ss_run(model, "a_o1")
                results = context.results.model_results[1]
                exo = String.(D.get_exogenous(context.symboltable))
                nx = length(exo)
                Σ = context.models[1].Sigma_e
                cs = D.lower_cholesky_covariance(Σ)
                fi = ss_fixture(model, "irf")
                fe = collect(ss_fixture(model, "irf_e1"))
                fdraws = collect(ss_fixture(model, "irf_draws"))
                # MATLAB's draws of irf.m (the same in every case, stored for c_o2): shock i, replication j
                draws = Dict{Tuple{Int, Int}, Matrix{Float64}}()
                for (i, x) in enumerate(exo), j in 1:20
                    rows = sort([r for r in fdraws if r.case == "c_o2" && r.shock == x && r.replic == j], by = r -> r.period)
                    draws[(i, j)] = ss_matrix(rows, 4)
                end
                @testset "replay of MATLAB's draws" begin
                    for (case, drcase) in (("c_o2", "o2"), ("c_o2p", "o2"), ("c_o3", "o3"), ("c_o3p", "o3"),
                                           ("c_o2_rel", "o2"), ("c_o2_shocks", "o2"), ("c_o3p_rel", "o3"))
                        st = ss_case_statement(model, case)
                        options = D.StochSimulOptions(st["options"])
                        dr = ss_matlab_dr(context, model, drcase)
                        # the shock vector e1 of irf.m
                        for r in fe
                            r.case == case || continue
                            i = findfirst(==(r.shock), exo)
                            e1 = options.relative_irf ? cs[:, i] ./ cs[i, i] ./ 100 : cs[:, i]
                            @test maximum(ss_gap.(e1, [getproperty(r, Symbol(x)) for x in exo])) <= SS_TOL
                            @test (r.long, r.drop, r.replic, r.iorder) == (options.irf, options.drop, options.replic, dr.order)
                        end
                        empty!(results.irfs)
                        D.stoch_simul_core!(context, D.DynamicWs(context), options; decision_rule = dr,
                                            irf_draws = (i, j) -> draws[(i, j)])
                        g, shocks_m = ss_irf_gap(context, fi, case)
                        @printf("  %-12s %-12s %-9s %-24s gap %.1e\n", model, case, "MATLAB dr", "irfs (replayed draws)", g)
                        @test g <= SS_TOL
                        @test length(results.irfs) == length(shocks_m)
                    end
                end
                @testset "Dynare.jl's own draws against MATLAB's (statistical)" begin
                    # test: |mean_julia - mean_matlab| <= 4 sqrt(se_matlab^2 + se_julia^2) at every
                    # point (variable, period, shock), with 1000 replications on each side (MATLAB:
                    # c_stat_*, replic = 1000, drop = 100, irf = 30), Julia's draws from a fixed seed.
                    # Points whose response doesn't depend on the draws (e.g. a linear exogenous
                    # process) have a Monte Carlo standard error of rounding size on both sides: the
                    # denominator gets a floor of 1e-10 max(1, |mean|), far below the tolerance of
                    # the deterministic comparisons (1e-9)
                    fst = collect(ss_fixture(model, "irf_stat"))
                    Random.seed!(20261221)
                    for (case, drcase, pruning) in (("c_stat_o2", "o2", false), ("c_stat_o2p", "o2", true),
                                                    ("c_stat_o3", "o3", false), ("c_stat_o3p", "o3", true))
                        dr = ss_matlab_dr(context, model, drcase)
                        worst = 0.0
                        worst_point = ()
                        npoints = 0
                        nfail = 0
                        for (i, x) in enumerate(exo)
                            cs[i, i] > 5e-7 || continue
                            R = 1000
                            Ys = [D.irf(dr, cs[:, i], 30, 100, 1, dr.order, pruning; Σ = Σ) for _ in 1:R]
                            mj = sum(Ys) ./ R
                            sej = sqrt.(sum(y -> (y .- mj).^2, Ys) ./ (R - 1) ./ R)
                            for r in fst
                                (r.case == case && r.shock == x && r.quantity == "mean") || continue
                                rse = only(q for q in fst if q.case == case && q.shock == x &&
                                           q.quantity == "se" && q.period == r.period)
                                for (k, v) in enumerate(String.(D.get_endogenous(context.symboltable))[1:context.models[1].original_endogenous_nbr])
                                    m = getproperty(r, Symbol(v))
                                    se = getproperty(rse, Symbol(v))
                                    t = abs(mj[k, r.period] - m) / sqrt(se^2 + sej[k, r.period]^2 + (1e-10*max(1, abs(m)))^2)
                                    npoints += 1
                                    if t > worst
                                        worst = t
                                        worst_point = (x, v, r.period, mj[k, r.period], m, se, sej[k, r.period])
                                    end
                                    t > 4 && (nfail += 1)
                                end
                            end
                        end
                        @printf("  %-12s %-12s %d points, largest |difference|/se %.2f, above 4: %d\n", model, case, npoints, worst, nfail)
                        println("    worst point (shock, variable, period, Julia, MATLAB, se MATLAB, se Julia): ", worst_point)
                        @test npoints > 0 && nfail == 0
                    end
                end
                @testset "stoch_simul with Dynare.jl's own draws (default replic = 50)" begin
                    st = ss_case_statement(model, "c_default_o2p")
                    options = D.StochSimulOptions(st["options"])
                    @test options.replic == 50 && options.drop == 100 && options.irf == 30
                    D.stoch_simul_core!(context, D.DynamicWs(context), options; decision_rule = ss_matlab_dr(context, model, "o2"))
                    @test all(size(t) == (30, context.models[1].original_endogenous_nbr) for t in values(results.irfs))
                    @test all(all(isfinite, Matrix(t)) for t in values(results.irfs))
                end
            end
        end
    end

    # --------------------------------------------------------------------------------------------
    @testset "stage 6: remaining numeric options" begin
        @testset "loglinear (rbc_loglinear)" begin
            model = "rbc_loglinear"
            fm = ss_fixture(model, "moments")
            fd = ss_fixture(model, "decomp")
            fi = ss_fixture(model, "irf")
            for case in ("a_o1", "a_o1_loglinear")
                context = ss_run(model, case)
                results = context.results.model_results[1]
                mom = results.stoch_simul.theoretical_moments
                exo = String.(D.get_exogenous(context.symboltable))
                if case == "a_o1_loglinear"
                    @test results.stoch_simul.dr.ys ≈ log.(results.trends.endogenous_steady_state) rtol = 1e-15
                end
                for q in ("mean", "var", "autocorr", "contemporaneous_correlation")
                    g = ss_moments_gap(mom, fm, case, q)
                    @printf("  %-12s %-21s %-27s gap %.1e\n", model, case, q, g)
                    @test g !== nothing && g <= SS_TOL
                end
                for q in ("variance_decomposition", "conditional_variance_decomposition")
                    g = ss_decomp_gap(mom, fd, case, q, exo)
                    @printf("  %-12s %-21s %-27s gap %.1e\n", model, case, q, g)
                    @test g !== nothing && g <= SS_TOL
                end
            end
            for case in ("c_o1", "c_o1_loglinear")
                context = ss_run(model, case)
                g, _ = ss_irf_gap(context, fi, case)
                @printf("  %-12s %-21s %-27s gap %.1e\n", model, case, "irfs", g)
                @test g <= SS_TOL
            end
            # simulation: fixtures_rbc_loglinear_stoch_simul_paths.csv holds no rows (MATLAB's shocks of
            # b2_o1_loglinear were not recorded), so its simulated moments can't be replayed: smoke test
            context = ss_run(model, "b2_o1_loglinear")
            results = context.results.model_results[1]
            ss = results.stoch_simul
            @test size(ss.endo_simul, 2) == 100 && all(isfinite, ss.endo_simul)
            # the simulation is in logs, around log(ys), from log(ys)
            @test maximum(abs.(sum(ss.endo_simul, dims = 2)/100 .- ss.dr.ys)) < 0.1
            @test Matrix(results.simulations[end].data)[1, :] == ss.dr.ys
            @test !isempty(ss.simulated_moments.mean)
            # MATLAB: only at order 1
            dr2 = deepcopy(ss.dr)
            dr2.order = 2
            dr2.ys = results.trends.endogenous_steady_state
            msg = ss_error_message(() -> D.loglinear_decision_rule!(dr2, context.models[1]))
            @test msg !== nothing && occursin("only works at order 1", msg)
        end
        for model in SS_FULL_MODELS
            @testset "$model: filters and spectral density" begin
                fm = ss_fixture(model, "moments")
                fd = ss_fixture(model, "decomp")
                for case in ("d_o1_hp", "d_o1_bp")
                    context = ss_run(model, case)
                    results = context.results.model_results[1]
                    mom = results.stoch_simul.theoretical_moments
                    exo = String.(D.get_exogenous(context.symboltable))
                    for q in ("mean", "var", "autocorr")
                        g = ss_moments_gap(mom, fm, case, q)
                        @printf("  %-12s %-21s %-27s gap %.1e\n", model, case, q, g)
                        @test g !== nothing && g <= SS_TOL
                    end
                    g = ss_decomp_gap(mom, fd, case, "variance_decomposition", exo)
                    @printf("  %-12s %-21s %-27s gap %.1e\n", model, case, "variance_decomposition", g)
                    @test g !== nothing && g <= SS_TOL
                end
                # simulated moments of filtered series, with MATLAB's shocks (the same draws in every
                # case, README: exo_simul of b2_o1)
                context = ss_run(model, "b2_o1")
                results = context.results.model_results[1]
                exo = String.(D.get_exogenous(context.symboltable))
                nx = length(exo)
                rows = sort([r for r in ss_fixture(model, "stoch_simul_paths") if r.case == "b2_o1"], by = r -> r.period)
                X = ss_matrix(rows, 2)[:, 1:nx]
                for (case, drcase) in (("d_b2_o1_hp", nothing), ("d_b2_o1_ohp", nothing), ("d_b2_o1_bp", nothing),
                                       ("d_b2_o2p_hp", "o2"))
                    options = D.StochSimulOptions(ss_case_statement(model, case)["options"])
                    dr = drcase === nothing ? nothing : ss_matlab_dr(context, model, drcase)
                    D.stoch_simul_core!(context, D.DynamicWs(context), options; exo_simul = X, decision_rule = dr)
                    mom = results.stoch_simul.simulated_moments
                    for q in ("mean", "var", "skewness", "kurtosis", "autocorr")
                        g = ss_moments_gap(mom, fm, case, q)
                        @printf("  %-12s %-21s %-27s gap %.1e\n", model, case, q, g)
                        if Sys.ARCH == :x86_64 && (model, case, q) == ("caldara2012", "d_b2_o1_hp", "kurtosis")
                            # Broken on x86_64, as measured (2013 Mac Pro, Julia 1.13.2, 2026-12-20): the
                            # gap is 1.5e-9 there and 5.4e-10 on the Apple M4, where MATLAB wrote the
                            # fixtures. The kurtosis of the HP-filtered simulation is the least well
                            # determined number of this stage (skewness 6.9e-10, variance 5.8e-14 on
                            # x86_64); rounding that differs between the two machines is the suspected
                            # cause, not verified. The bound below keeps a real difference visible.
                            @test_broken g <= SS_TOL
                            @test g !== nothing && g <= 1e-8
                        else
                            @test g !== nothing && g <= SS_TOL
                        end
                    end
                    g = ss_decomp_gap(mom, fd, case, "variance_decomposition", exo)
                    @printf("  %-12s %-21s %-27s gap %.1e\n", model, case, "variance_decomposition", g)
                    @test g !== nothing && g <= SS_TOL
                end
                # spectral density (d_o1_sd: grid of 64 points)
                context = ss_run(model, "d_o1_sd")
                ss = context.results.model_results[1].stoch_simul
                fsd = collect(ss_fixture(model, "spectral_density"))
                vars = [String(c) for c in propertynames(first(fsd)) if c != :freq]
                @test length(ss.spectral_density_freqs) == length(fsd) == 64
                gf = maximum(ss_gap(ss.spectral_density_freqs[k], r.freq) for (k, r) in enumerate(fsd))
                names = ss.theoretical_moments.var_list
                gd = maximum(ss_gap(ss.spectral_density[findfirst(==(v), names), k], getproperty(r, Symbol(v)))
                             for (k, r) in enumerate(fsd) for v in vars)
                @printf("  %-12s %-21s %-27s gap %.1e\n", model, "d_o1_sd", "spectral density", max(gf, gd))
                @test gf <= SS_TOL && gd <= SS_TOL
            end
        end
    end
    @testset "stage 7: dr = cycle_reduction (make_fixtures_cr.m)" begin
        # fixtures_cr.csv (status and message of each case) and fixtures_cr_dr.csv (the decision
        # rules of the cases that run), written by make_fixtures_cr.m (README.md, "Cycle reduction").
        # Cases that MATLAB rejects: the same error message (its text, `,` written `;` in the CSV);
        # cases that run: ghx, ghu (and the order-2 arrays) within SS_TOL.
        fcr = CSV.File(joinpath(SS_DIR, "fixtures_cr.csv"); comment = "#", stringtype = String)
        fdr = collect(CSV.File(joinpath(SS_DIR, "fixtures_cr_dr.csv"); comment = "#", stringtype = String,
                               silencewarnings = true))
        for r in fcr
            context = nothing
            msg = ss_error_message(() -> (context = ss_run(r.model, r.case)))
            if r.status == "error"
                expected = replace(r.message, ";" => ",")
                ok = msg !== nothing && occursin(expected, msg)
                ok || println("  $(r.model) $(r.case): MATLAB \"$expected\", Dynare.jl \"$(something(msg, "no error"))\"")
                @test ok
                continue
            end
            @test msg === nothing
            msg === nothing || (println("  $(r.model) $(r.case): ", first(msg, 300)); continue)
            dr = context.results.model_results[1].stoch_simul.dr
            rows = [x for x in fdr if x.model == r.model && x.case == r.case]
            @test !isempty(rows)
            for f in unique(x.field for x in rows)
                g = ss_dr_gap(dr, rows, r.case, f)
                @printf("  %-12s %-21s %-27s gap %.1e\n", r.model, r.case, f, g)
                @test g !== nothing && g <= SS_TOL
            end
        end
    end
end
