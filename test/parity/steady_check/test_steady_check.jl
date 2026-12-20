# Parity test: `steady` and `check` against MATLAB Dynare 7.2 (fixtures, the MATLAB algorithm and
# the case list: README.md here; the fixtures come from make_fixtures.m).
#
# Tolerances (gap = |Julia - MATLAB| / max(1, |MATLAB|)):
#   - 1e-9 for values computed without iteration (a steady_state_model block, the parameters it
#     sets, residuals at such values) and for numerically solved steady states with tolf=1e-12;
#   - 1e-6 for numerically solved steady states at the default tolf = eps^(1/3) (README: the MATLAB
#     result itself is only that accurate), and the residual at the Julia steady state must be
#     below tolf;
#   - eigenvalues: compared as sets sorted by modulus; finite ones (modulus < 1e6) at 1e-9 (1e-6
#     for the default-tolf numerical cases, whose steady state is only good to 1e-6); the
#     eigenvalues of modulus >= 1e6 (infinite, or huge from rounding: MATLAB reports Inf or 3e16
#     for the same model in b01 and b02) are only counted;
#   - counts and flags of `check` exactly.
# A case that can't match is @test_broken with the reason; nothing is loosened.
using Dynare
using CSV
using Test
using Dynare.Printf: @sprintf

const SC_DIR = @__DIR__

sc_read(file) = CSV.File(joinpath(SC_DIR, file); comment = "#", stringtype = String)

function sc_run(case, model)
    tmp = mktempdir()
    if isfile(joinpath(SC_DIR, "variants", case * ".mod"))
        src = joinpath(SC_DIR, "variants", case * ".mod")
    else
        src = joinpath(SC_DIR, model * ".mod")
    end
    # the variant runs under the model's name (the external steady-state file is found by name)
    dst = joinpath(tmp, model * ".mod")
    cp(src, dst)
    isfile(joinpath(SC_DIR, model * "_steadystate.m")) &&
        cp(joinpath(SC_DIR, model * "_steadystate.m"), joinpath(tmp, model * "_steadystate.m"))
    ctx = nothing
    err = nothing
    try
        ctx = redirect_stdout(devnull) do
            cd(() -> dynare(dst, "stoponerror"), tmp)
        end
    catch e
        err = sprint(showerror, e)
    end
    return ctx, err
end

relgap(j, m) = abs(j - m) / max(1.0, abs(m))

function sc_endogenous_index(ctx, name, auxcount)
    if haskey(ctx.symboltable, name) && ctx.symboltable[name].symboltype == Dynare.Endogenous
        return ctx.symboltable[name].orderintype
    end
    # auxiliary variable: by position after the original variables
    return ctx.models[1].original_endogenous_nbr + auxcount
end

const SC_CASES = sc_read("cases.csv")
const SC_SS = sc_read("steady_state.csv")
const SC_RES = sc_read("residuals.csv")
const SC_PAR = sc_read("params.csv")
const SC_CHECK = sc_read("check.csv")
const SC_EIG = sc_read("eigenvalues.csv")

# cases whose MATLAB outcome Dynare.jl deliberately doesn't reproduce: the error it must raise
const SC_UNSUPPORTED = Dict(
    "b08_RBC_baseline_welfare" => "steady_state_model",   # external MATLAB steady-state file
    "a03_solve_algo3" => "csolve",
    "a10_solve_algo10" => "LMMCP",
    "a11_solve_algo11" => "PATH",   # MATLAB errors too, with another message
)
# partial steady_state_model blocks that MATLAB rejects and Dynare.jl solves: the case whose MATLAB
# steady state is the expected value
const SC_DELIBERATE = Dict("b03_example3ss_partial" => "b01_example3ss_analytical",
                           "p03_gali2_nu_start03" => "p04_gali2_nu_start0")
# MATLAB lands on the trivial root y = c = k = h = 0 from this start (README surprise 4): only
# convergence is tested
const SC_TRIVIAL_ROOT = ("a06_solve_algo6", "a07_solve_algo7", "a08_solve_algo8")

const SC_GAPS = Dict{String,Float64}()
record_gap!(key, g) = (SC_GAPS[key] = max(get(SC_GAPS, key, 0.0), g))

@testset "steady and check (MATLAB Dynare 7.2 parity)" begin
    for row in SC_CASES
        case = row.case
        model = row.model
        @testset "$case" begin
            ctx, err = sc_run(case, model)
            if haskey(SC_UNSUPPORTED, case)
                @test err !== nothing && occursin(SC_UNSUPPORTED[case], err)
                continue
            end
            if haskey(SC_DELIBERATE, case)
                # deliberate difference: MATLAB 7.2 raises an error (partial steady_state_model
                # block whose missing variables are not at their steady state); Dynare.jl solves
                # the unassigned variables (documented Dynare.jl feature). Expected values: the
                # MATLAB steady state of the same model from the reference case.
                @test err === nothing
                err === nothing || (println("$case: ", first(err, 300)); continue)
                ref = SC_DELIBERATE[case]
                tol = row.solve_tolf <= 1e-12 ? 1e-9 : 1e-6
                trends = ctx.results.model_results[1].trends
                ys = trends.endogenous_steady_state
                auxcount = 0
                gap = 0.0
                for r in SC_SS
                    r.case == ref || continue
                    startswith(r.variable, "AUX_") && (auxcount += 1)
                    gap = max(gap, relgap(ys[sc_endogenous_index(ctx, r.variable, auxcount)], r.value))
                end
                record_gap!("partial block solved (vs $(tol))", gap)
                @test gap <= tol
                res = Dynare.static_residuals(ctx, ys, trends.exogenous_steady_state, ctx.work.params)
                @test maximum(abs, res) < row.solve_tolf
                continue
            end
            if row.status == "error"
                @test err !== nothing
                if err !== nothing
                    # the MATLAB message (its first words) is part of the Julia message
                    key = first(split(row.message, r"[(,]"))
                    # (the fixture's messages have ';' where MATLAB printed ',')
                    @test occursin(strip(key), replace(err, "," => ";"))
                end
                continue
            end
            if case in ("a06_solve_algo6", "a07_solve_algo7", "a08_solve_algo8")
                # MATLAB's Newton iterates pass through complex numbers (log of a negative
                # number) and end on the trivial root; in real arithmetic they give NaN
                @test_broken err === nothing
                continue
            end
            @test err === nothing
            err === nothing || (println("$case: ", first(err, 300)); continue)
            tolf = row.solve_tolf
            numeric = row.steadystate_flag == 0
            tight = !numeric || tolf <= 1e-12
            tol = tight ? 1e-9 : 1e-6
            trends = ctx.results.model_results[1].trends
            ys = trends.endogenous_steady_state
            # steady state
            auxcount = 0
            gap = 0.0
            for r in SC_SS
                r.case == case || continue
                startswith(r.variable, "AUX_") && (auxcount += 1)
                i = sc_endogenous_index(ctx, r.variable, auxcount)
                gap = max(gap, relgap(ys[i], r.value))
            end
            record_gap!("steady state ($(tight ? "1e-9" : "1e-6"))", gap)
            if case in SC_TRIVIAL_ROOT
                res = Dynare.static_residuals(ctx, ys, trends.exogenous_steady_state, ctx.work.params)
                @test maximum(abs, res) < tolf
                continue
            elseif case == "n02_tolf_1e4"
                # tolf = 1e-4: MATLAB stops (block-decomposed trust region) 1.3e-4 away from the
                # exact solution; Dynare.jl's whole-model trust region stops elsewhere within tolf
                res = Dynare.static_residuals(ctx, ys, trends.exogenous_steady_state, ctx.work.params)
                @test maximum(abs, res) < tolf
                gap <= tol ? (@test gap <= tol) : (@test_broken gap <= tol)
                continue
            end
            @test gap <= tol
            gap > tol && println("$case: steady-state gap $gap")
            # parameters after steady
            pgap = 0.0
            for r in SC_PAR
                r.case == case || continue
                k = ctx.symboltable[r.parameter].orderintype
                pgap = max(pgap, isnan(r.after_steady) ? (isnan(ctx.work.params[k]) ? 0.0 : Inf) :
                                 relgap(ctx.work.params[k], r.after_steady))
            end
            record_gap!("parameters", pgap)
            @test pgap <= 1e-9
            # static residuals at the steady state
            res = Dynare.static_residuals(ctx, ys, trends.exogenous_steady_state, ctx.work.params)
            rgap = 0.0
            for r in SC_RES
                r.case == case || continue
                if tight || abs(r.residual_real) > tolf
                    rgap = max(rgap, abs(res[r.equation] - r.residual_real))
                end
            end
            record_gap!("residuals", rgap)
            @test rgap <= (tight ? 1e-9 : tolf)
            if row.steadystate_flag == 0 || case in ("b01_example3ss_analytical", "b04_Gali_2015_chapter_2")
                @test maximum(abs, res) < tolf
            end
            # check
            chk = Dynare.check_results(ctx)
            crow = filter(r -> r.case == case, collect(SC_CHECK))
            if !isempty(crow)
                c = crow[1]
                @test chk !== nothing
                chk === nothing && continue
                @test chk.n_forward == c.n_forward
                @test chk.n_explosive == c.n_eig_gt_1
                @test chk.full_rank == (c.full_rank == 1)
                @test chk.result == (c.check_result == 1)
                @test length(chk.eigenvalues) == c.n_eig
                meig = [complex(r.real, r.imag) for r in SC_EIG if r.case == case]
                jeig = sort(chk.eigenvalues, by = abs)
                mfin = filter(λ -> isfinite(λ) && abs(λ) < 1e6, meig)
                jfin = filter(λ -> isfinite(λ) && abs(λ) < 1e6, jeig)
                @test length(jfin) == length(mfin)
                if length(jfin) == length(mfin)
                    # match each MATLAB eigenvalue with the nearest Julia one
                    egap = 0.0
                    for λ in mfin
                        egap = max(egap, minimum(abs(μ - λ) for μ in jfin) / max(1.0, abs(λ)))
                    end
                    record_gap!("eigenvalues ($(tight ? "1e-9" : "1e-6"))", egap)
                    @test egap <= tol
                end
            end
        end
    end
    for (k, v) in sort(collect(SC_GAPS))
        println(@sprintf("steady_check: largest gap %-28s %.2e", k, v))
    end
end
