# Parity test: perfect foresight (`perfect_foresight_setup`, `perfect_foresight_solver`, `simul`)
# against MATLAB Dynare 7.2 (fixtures, MATLAB's algorithm and the case list: README.md here).
#
# Tolerances (README, absolute):
#   - paths with the default tolf = 1e-5: 3e-4 (MATLAB's Newton stops at a residual of about 5e-6,
#     so its path is only that accurate);
#   - the tight cases (t_*: tolf = 1e-10) and g01, g03: 1e-8;
#   - the initial guess and paths of perfect_foresight_setup (setup_endo.csv, setup_exo.csv) and
#     the steady states of terminal.csv: 1e-12 when they come from a steady_state_model block or the
#     fixture's numbers, 1e-6 when they come from a numerically solved steady state;
#   - status and homotopy completion share exactly; Newton iteration counts exactly where
#     Dynare.jl runs MATLAB's algorithm (`sim1.m`, `sim1_lbj.m` without homotopy); the largest
#     residual (`oo_.deterministic_simulation.error`) at 1e-8 absolute (the accuracy of the tight
#     paths) where the iteration counts agree; homotopy iteration counts exactly;
#   - lmmcp (l01, o52, x21): Dynare.jl runs MATLAB's LMMCP solver since 2026-12-27 (src/perfectforesight/lmmcp.jl):
#     paths and the largest residual at 1e-9 (relative above 1). Before, they needed PATHSolver: skipped without it, and
#     o52 and g04 were beyond its free licence (`@test_broken`). g04 now stops earlier, in its first, Newton solve.
# Cases that can't match are @test_broken with the reason.
using Dynare
using CSV
using Test
using Dynare.Printf: @sprintf
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # PP_72, PP_JULIA_SYNTAX
const PF_LMMCP = ("o52_lmmcp_no_mcp_model", "l01_lmmcp_tiny")
# g04 (Stock_SIR_2020): its first Newton solve passes through NaN and fails on arm64 only (see the case below)
const PF_G04_BROKEN = Sys.ARCH != :x86_64

const PF_DIR = @__DIR__

pf_read(file) = CSV.File(joinpath(PF_DIR, file); comment = "#", stringtype = String)

function pf_run(case, model)
    tmp = mktempdir()
    dst = joinpath(tmp, model * ".mod")
    cp(joinpath(PF_DIR, "variants", case * ".mod"), dst)
    cp(joinpath(PF_DIR, "variants", "pf_s01_path.csv"), joinpath(tmp, "pf_s01_path.csv"))
    ctx = nothing
    err = nothing
    try
        ctx = redirect_stdout(devnull) do
            cd(() -> dynare(dst, "stoponerror"), tmp)
        end
    catch e
        err = sprint(showerror, e)
    end
    # dynare() returns [] when the preprocessor fails
    err === nothing && !(ctx isa Dynare.Context) && (err = "preprocessing failed")
    return ctx, err
end

const PF_CASES = pf_read("cases.csv")
const PF_PATHS = pf_read("paths.csv")
const PF_SETUP_ENDO = pf_read("setup_endo.csv")
const PF_SETUP_EXO = pf_read("setup_exo.csv")
const PF_TERMINAL = pf_read("terminal.csv")
const PF_PFWEE_TERMINAL = pf_read("pfwee_terminal_info.csv")
const PF_PFWEE_SHOCKS = pf_read("pfwee_shocks_info.csv")

function pf_index(ctx, name, counter)
    if haskey(ctx.symboltable, name) && ctx.symboltable[name].symboltype == Dynare.Endogenous
        return ctx.symboltable[name].orderintype
    end
    return ctx.models[1].original_endogenous_nbr + counter
end

# MATLAB's path of a case: Dict(variable => vector over columns), in file order
function pf_matlab_path(case)
    d = Dict{String,Vector{Float64}}()
    order = String[]
    for r in PF_PATHS
        r.case == case || continue
        if !haskey(d, r.variable)
            d[r.variable] = Float64[]
            push!(order, r.variable)
        end
        push!(d[r.variable], r.value)
    end
    return d, order
end

function pf_path_gap(ctx, res, case; relative = false)
    d, order = pf_matlab_path(case)
    gap = 0.0
    aux = 0
    for v in order
        startswith(v, "AUX_") && (aux += 1)
        i = pf_index(ctx, v, aux)
        scale = relative ? max.(1, abs.(d[v])) : 1
        gap = max(gap, maximum(abs.(res.endo_simul[i, :] .- d[v]) ./ scale))
    end
    return gap
end

# the options of these cases are rejected by the pinned preprocessor (DynarePreprocessor_jll
# 7.0.0, older than the 7.2 one): MATLAB 7.2 accepts them
const PF_PREPROCESSOR_70 = ("s07_endval_steady_nocheck", "o31_allow_nonfinite", "o40_ssa2_first_iter_lu",
                            "o41_ssa2_block_diagonal_lu", "o41b_ssa2_bdlu_maxlu300", "o42_ssa2_incomplete_lu",
                            "o43_ssa3_first_iter_lu", "o44_ssa3_bdlu_nperiods10")
# stack_solve_algo 2 and 3 (GMRES, BiCGStab): not supported by Dynare.jl, must raise an error
# and solve_algo=3 (csolve) with stack_solve_algo=7
const PF_UNSUPPORTED = ("o12_ssa2", "o13_ssa3", "o45_ssa2_iter_options", "o25_ssa7_sa3")
# stack_solve_algo 9 and 10 (PARDISO): MATLAB couldn't load PARDISO on the fixture machine;
# Dynare.jl solves the Newton step with a direct sparse solver, as stack_solve_algo 0
const PF_PARDISO = ("o19_ssa9", "o20_ssa10")
const PF_NOT_PORTED = ()
const PF_EXO = pf_read("exo.csv")

const PF_GAPS = Dict{String,Float64}()
pf_record!(k, g) = (PF_GAPS[k] = max(get(PF_GAPS, k, 0.0), g))

@testset "perfect foresight (MATLAB Dynare 7.2 parity)" begin
    s01_path, _ = pf_matlab_path("s01_temp_shocks")
    for row in PF_CASES
        case = row.case
        @testset "$case" begin
            if case in PF_NOT_PORTED
                @test_broken false   # stage 6 of the port: not done
                continue
            end
            ctx, err = pf_run(case, row.model)
            if row.group == "x"
                @test err === nothing
                err === nothing || continue
                # replay MATLAB's shocks (exo.csv: row 1 the steady state, then one row per period)
                nper = Int(row.endo_simul_columns) - 1
                shocks = zeros(nper, ctx.models[1].exogenous_nbr)
                for r in PF_EXO
                    (r.case == case && r.row > 1) || continue
                    shocks[r.row-1, ctx.symboltable[r.exogenous].orderintype] = r.value
                end
                # x02: stochastic extended path, order 1 (8 periods, solver_periods = 40, 5 nodes per shock)
                stochastic = case == "x02_extended_path_order1"
                ep = redirect_stdout(devnull) do
                    Dynare.extended_path_simulation!(ctx, periods = nper, solver_periods = stochastic ? 40 : 60,
                                                     order = stochastic ? 1 : 0, shocks = shocks)
                end
                d, order = pf_matlab_path(case)
                # the columns MATLAB computed (NaN after a failure)
                gap = maximum(maximum(abs(ep.endo_simul[ctx.symboltable[v].orderintype, c] - d[v][c])
                                      for c in eachindex(d[v]) if isfinite(d[v][c])) for v in order)
                pf_record!(stochastic ? "extended path order 1, x02 (3e-4)" : "extended path (3e-4)", gap)
                # x01-x03 (pf_rbc.mod, A = 0 in every simulated period, README surprise 10 and "Phase 4
                # cases"): MATLAB's Newton/trust-region steps reach h < 0, where h^(1-alpha) is complex
                # but multiplied by A = 0, so MATLAB's residuals stay real (the MEX file
                # perfect_foresight_problem keeps a value whose imaginary part is zero and turns a
                # complex one into NaN; ep_problem_1.m's complex values make trust_region.m reject the
                # step as NaN would). Dynare.jl evaluates the model in MATLAB's complex arithmetic when
                # a real evaluation raises a DomainError (since 2026-12-22): the paths match MATLAB's
                # to rounding (they were `@test_broken` with a gap of 0.37 before).
                gap <= 3e-4 || println("$case: path gap $gap")
                @test gap <= 3e-4
                if row.det_sim_status == 1
                    @test ep.status
                else
                    # MATLAB fails in period 12 (README surprise 10)
                    @test !ep.status
                end
                continue
            end
            if case in PF_PREPROCESSOR_70
                if !PP_72
                    @test err == "preprocessing failed"
                    @test_broken err === nothing   # the 7.0 preprocessor rejects an option of 7.2
                    continue
                elseif startswith(case, "o4")
                    # with the 7.2 preprocessor (DYNARE_PREPROCESSOR) stack_solve_algo = 2 or 3 and
                    # their preconditioner options reach Dynare.jl, which raises its error for them
                    @test err !== nothing && occursin("stack_solve_algo", err) && occursin("not supported", err)
                    continue
                end
                # s07 and o31 with the 7.2 preprocessor: the checks below
            end
            if case in PF_UNSUPPORTED
                @test err !== nothing && (occursin("not supported", err) || occursin("not available", err))
                continue
            end
            if row.run_status == "error" && !(case in PF_PARDISO)
                @test err !== nothing
                if err !== nothing && case != "s17_solver_without_setup"
                    key = strip(first(split(row.message, r"[(,;:]"; limit = 2)))
                    @test occursin(key, err)
                end
                continue
            end
            @test err === nothing
            err === nothing || (println("$case: ", first(err, 400)); continue)
            res = Dynare.deterministic_simulation(ctx)
            @test res !== nothing
            res === nothing && continue
            if case in PF_PARDISO
                # compare with the stack_solve_algo=0 path (o00 = s01)
                gap = maximum(abs.(res.endo_simul[1, :] .- s01_path["y"]))
                pf_record!("PARDISO cases vs s01 (1e-10)", gap)
                @test res.status
                @test gap <= 1e-10
                continue
            end
            if case == "g04_Stock_SIR_2020" && PF_G04_BROKEN
                # the first solver command (Newton, no bounds) gives the second (lmmcp) its starting point. MATLAB's Newton
                # overflows (residuals 1e10, 1e85, Inf, then NaN from iteration 10 to 20) and recovers. On arm64 Dynare.jl's
                # residuals are the same up to iteration 10; at 11 its LU factorization fails on the NaN in the Jacobian,
                # the step is 0 from there on and the solve ends without a solution, so lmmcp starts from another point
                # and fails (README.md, "The LMMCP solver"). On x86_64 (Julia 1.13 and 1.10) the solve goes through, as
                # MATLAB's, and the case is compared like the others.
                @test_broken res.status
                continue
            end
            @test res.status == (row.det_sim_status == 1)
            tight = startswith(case, "t_") || case in ("g01_Ramsey_Cass_Koopmans", "g03_Solow_nonstationary")
            tol = tight ? 1e-8 : 3e-4
            jdiff = 0.0
            if row.paths_stored == 1 && row.det_sim_status == 1
                gap = pf_path_gap(ctx, res, case)
                if case == "g04_Stock_SIR_2020"
                    # x86_64 only (on arm64 the case stops above): the simulation succeeds as MATLAB's, with the same status
                    # and counts, but the path is 3.6e-4 from MATLAB's (Julia 1.13 and 1.10), above the 3e-4 of this class:
                    # the two Newton solves pass through NaN at other points, so lmmcp starts from another point
                    println("$case: path gap $gap")
                    @test_broken gap <= tol
                else
                    pf_record!("path " * (tight ? "(1e-8)" : "(3e-4)"), gap)
                    @test gap <= tol
                    gap > tol && println("$case: path gap $gap")
                end
            elseif row.det_sim_status == 1 && !isnan(row.max_abs_diff_vs_s01)
                # MATLAB's largest difference from s01 against Julia's
                for (v, p) in s01_path
                    i = ctx.symboltable[v].orderintype
                    jdiff = max(jdiff, maximum(abs.(res.endo_simul[i, :] .- p)))
                end
                gap = abs(jdiff - row.max_abs_diff_vs_s01)
                pf_record!("difference from s01 (3e-4)", gap)
                @test gap <= 3e-4
            end
            # Newton iterations and error where Dynare.jl runs MATLAB's sim1 without homotopy
            if !ismissing(res.iterations) && !isnan(row.solver_iterations) && row.homotopy_iterations == 1
                @test res.iterations == row.solver_iterations
                if res.iterations == row.solver_iterations && row.det_sim_status == 1
                    egap = abs(res.error - row.det_sim_error)
                    pf_record!("error, same iterations (absolute)", egap)
                    @test egap <= 1e-8
                end
            end
            if case in PF_LMMCP
                # the same solver as MATLAB's: the path (relative above 1) and oo_.deterministic_simulation.error, the
                # largest residual with the residuals of the variables at a bound set to 0
                @test row.det_sim_status == 1
                egap = abs(res.error - row.det_sim_error) / max(1, abs(row.det_sim_error))
                # o52: the path isn't stored, only its largest difference from s01 (jdiff above)
                pgap = row.paths_stored == 1 ? pf_path_gap(ctx, res, case; relative = true) : abs(jdiff - row.max_abs_diff_vs_s01)
                pf_record!("lmmcp path (1e-9)", pgap)
                pf_record!("lmmcp error (1e-9)", egap)
                @test pgap <= 1e-9
                @test egap <= 1e-9
            end
            if !isnan(row.homotopy_iterations)
                @test res.homotopy_completion_share == row.homotopy_completion_share
                d = res.homotopy_iterations - Int(row.homotopy_iterations)
                pf_record!("homotopy iterations (difference)", abs(d))
                # t_s04, t_g01 (tolf = 1e-10): MATLAB's direct solve stalls (lin_solve.m returns a
                # zero step once norm(residual) < sqrt(eps), above tolf) and it needs 20 and 3
                # homotopy iterations; Dynare.jl does the same since the port of that shortcut
                @test d == 0
            end
            if row.group == "e"
                # oo_.pfwee.terminal_info and shocks_info (exact: they are built from the blocks)
                pfwee = ctx.workspaces[:pfwee]
                g = 0.0
                for r in PF_PFWEE_TERMINAL
                    r.case == case || continue
                    j = ctx.symboltable[r.exogenous].orderintype
                    g = max(g, abs(pfwee.terminal_info[j, r.info_period] - r.terminal_value))
                end
                for r in PF_PFWEE_SHOCKS
                    r.case == case || continue
                    j = ctx.symboltable[r.exogenous].orderintype
                    g = max(g, abs(pfwee.shocks_info[j, r.real_period, r.info_period] - r.value))
                end
                pf_record!("pfwee shocks_info and terminal_info", g)
                @test g <= 1e-12
                continue
            end
            # setup
            setup = ctx.workspaces[:perfect_foresight_setup]
            stol = row.group == "g" ? 1e-6 : 1e-12
            aux = 0
            for r in PF_SETUP_ENDO
                r.case == case || continue
                startswith(r.variable, "AUX_") && (aux += 1)
                i = pf_index(ctx, r.variable, aux)
                e = setup.endo_simul
                g = max(abs(e[i, 1] - r.first_column), abs(e[i, 2] - r.second_column), abs(e[i, end] - r.last_column))
                pf_record!("setup endo_simul", g / max(1, abs(r.last_column)))
                @test g <= stol * max(1, abs(r.last_column))
            end
            for r in PF_SETUP_EXO
                r.case == case || continue
                j = ctx.symboltable[r.exogenous].orderintype
                g = abs(setup.exo_simul[r.row, j] - r.value)
                pf_record!("setup exo_simul", g)
                @test g <= 1e-12 * max(1, abs(r.value))
            end
            # steady states
            aux = 0
            for r in PF_TERMINAL
                r.case == case || continue
                startswith(r.variable, "AUX_") && (aux += 1)
                i = pf_index(ctx, r.variable, aux)
                ttol = row.group == "g" ? 1e-6 : 1e-9
                g = abs(res.steady_state[i] - r.steady_state) / max(1, abs(r.steady_state))
                pf_record!("terminal steady state", g)
                @test g <= ttol
                if !isnan(r.initial_steady_state)
                    g0 = abs(setup.initial_steady_state[i] - r.initial_steady_state) / max(1, abs(r.initial_steady_state))
                    pf_record!("initial steady state", g0)
                    @test g0 <= 1e-9
                else
                    @test isempty(setup.initial_steady_state)
                end
            end
        end
    end
    for (k, v) in sort(collect(PF_GAPS))
        println(@sprintf("perfect_foresight: largest gap %-40s %.2e", k, v))
    end
end

#
# Phase 4 cases (make_fixtures_p4.m, README "Phase 4 cases"): stochastic extended path, options of
# extended_path and of perfect_foresight_with_expectation_errors_*.
#
# Tolerances:
#   - extended path: the paths of the periods MATLAB computed, |Julia - MATLAB| <= 1e-9*max(1,|MATLAB|)
#     where Dynare.jl runs the same iterations (trust region; LMMCP for x21); the solver-limited class of this
#     file (3e-4 absolute) for the cases on pf_rbc.mod (x02, x27: a degenerate solution with A = 0, see
#     README); the status (and the period of a failure) exactly;
#   - expectation errors: oo_.pfwee exactly (NaN where MATLAB has NaN); paths 3e-4 (default tolf) or
#     1e-8 (tolf = 1e-10: e09, e15).
const PF4_CASES = pf_read("cases_p4.csv")
const PF4_PATHS = pf_read("paths_p4.csv")
const PF4_EXO = pf_read("exo_p4.csv")
const PF4_PFWEE_TERMINAL = pf_read("pfwee_terminal_info_p4.csv")
const PF4_PFWEE_SHOCKS = pf_read("pfwee_shocks_info_p4.csv")
const PF4_SIGMA = pf_read("sigma_e_p4.csv")
# the extended_path options of every x case as the 7.2 preprocessor writes them (ep_options_p4.json)
const PF4_EP72 = Dynare.JSON.parsefile(joinpath(PF_DIR, "ep_options_p4.json"))["cases"]
const PF4_GAPS = Dict{String,Float64}()
pf4_record!(k, g) = (PF4_GAPS[k] = max(get(PF4_GAPS, k, 0.0), g))

# strip_ep: without the extended_path statement (for the options the 7.0 preprocessor rejects)
function pf4_run(case; strip_ep = false)
    tmp = mktempdir()
    dst = joinpath(tmp, case * ".mod")
    text = read(joinpath(PF_DIR, "variants", case * ".mod"), String)
    strip_ep && (text = replace(text, r"^extended_path\(.*\);\s*$"m => ""))
    write(dst, text)
    cp(joinpath(PF_DIR, "variants", "pfwee_e05.csv"), joinpath(tmp, "pfwee_e05.csv"))
    ctx = nothing
    err = nothing
    try
        ctx = redirect_stdout(devnull) do
            cd(() -> dynare(dst, "stoponerror"), tmp)
        end
    catch e
        err = sprint(showerror, e)
    end
    err === nothing && !(ctx isa Dynare.Context) && (err = "preprocessing failed")
    return ctx, err, tmp
end

function pf4_matlab_path(case)
    d = Dict{String,Vector{Float64}}()
    for r in PF4_PATHS
        r.case == case || continue
        push!(get!(d, r.variable, Float64[]), r.value)
    end
    return d
end

# the options of the extended_path statement of the case's .mod (the preprocessor's JSON)
function pf4_ep_options(tmp, case)
    file = joinpath(tmp, case, "model", "json", "modfile.json")
    for s in Dynare.JSON.parsefile(file)["statements"]
        s["statementName"] == "extended_path" && return Dynare.extended_path_options(s["options"])
    end
    error("no extended_path statement")
end

# expected failures: (Julia error message key) for the cases MATLAB rejects
const PF4_ERRORS = Dict("x25_ep_order1_nodes4" => "preprocessing failed",
                        "e08_constant_length_last_period" => "constant_simulation_length and last_simulation_period",
                        "e12_dates_without_first_period" => "specified using a date but neither first_simulation_period")
# the solver-limited class (3e-4): x27, order 1 on
# pf_rbc.mod (degenerate paths with A = 0 and h = 0 in every period, README surprise 10 and "Phase 4
# cases": at h < 0, h^(1-alpha) times A = 0 stays real in MATLAB, while Julia's ^ throws a
# DomainError and the trust region rejects the step; gap measured 5.7e-7 absolute)
const PF4_EP_LOOSE = ("x27_ep_order1_pf_rbc",)
const PF4_TIGHT = ("e09_tight", "e15_tight_dates_constant")

function pf4_ep_check(ctx, case, row, o)
    d = pf4_matlab_path(case)
    # M_.Sigma_e (x16: a corr statement in the shocks block)
    sg = 0.0
    for r in PF4_SIGMA
        r.case == case || continue
        sg = max(sg, abs(ctx.models[1].Sigma_e[ctx.symboltable[r.exogenous1].orderintype,
                                                ctx.symboltable[r.exogenous2].orderintype] - r.value))
    end
    pf4_record!("Sigma_e", sg)
    @test sg <= 1e-15
    nx = ctx.models[1].exogenous_nbr
    shocks = zeros(o.periods, nx)
    for r in PF4_EXO
        (r.case == case && r.row > 1) || continue
        shocks[r.row-1, ctx.symboltable[r.exogenous].orderintype] = r.value
    end
    t0 = time()
    ep = redirect_stdout(devnull) do
        Dynare.extended_path_simulation!(ctx, o; shocks = shocks)
    end
    secs = time() - t0
    loose = case in PF4_EP_LOOSE
    gap = 0.0
    for (v, mp) in d
        i = ctx.symboltable[v].orderintype
        for c in eachindex(mp)
            isfinite(mp[c]) || continue
            g = abs(ep.endo_simul[i, c] - mp[c])
            gap = max(gap, loose ? g : g / max(1, abs(mp[c])))
        end
    end
    # the first column MATLAB could not compute
    v1 = first(keys(d))
    mlast = findfirst(c -> !isfinite(d[v1][c]), eachindex(d[v1]))
    i1 = ctx.symboltable[v1].orderintype
    jlast = findfirst(c -> !isfinite(ep.endo_simul[i1, c]), axes(ep.endo_simul, 2))
    pf4_record!(loose ? "extended path (3e-4, absolute)" : "extended path (1e-9, relative)", gap)
    println(@sprintf("%-36s MATLAB %5.1f s, Julia %5.1f s (first call, compilation included), gap %.2e", case, row.seconds, secs, gap))
    @test gap <= (loose ? 3e-4 : 1e-9)
    @test ep.status == (row.status == 1)
    @test jlast == mlast
end

@testset "perfect foresight, phase 4 (MATLAB Dynare 7.2 parity)" begin
    for row in PF4_CASES
        case = row.case
        @testset "$case" begin
            if case in ("x22_ep_lmmcp_order1", "x28_ep_one_variable_order1") && row.run_status == "error"
                # MATLAB fails on a model with one endogenous variable at order >= 1 ("Dimensions of arrays
                # being concatenated are not consistent", README); Dynare.jl runs it (x22: lmmcp ignored at
                # order >= 1, as MATLAB does on ep_rbc.mod, case x30)
                ctx, err, tmp = pf4_run(case)
                @test err === nothing
                continue
            end
            ctx, err, tmp = pf4_run(case)
            if haskey(PF4_ERRORS, case)
                @test row.run_status == "error"
                @test err !== nothing && occursin(PF4_ERRORS[case], err)
                err === nothing || println("$case: ", first(err, 200))
                continue
            end
            if case == "e07_endval_steady_nocheck" && err == "preprocessing failed"
                # the 7.0 preprocessor (DynarePreprocessor_jll) rejects endval_steady_nocheck; 7.2 accepts it
                @test_broken err === nothing
                continue
            end
            if row.group == "x" && err == "preprocessing failed"
                # an option of the 7.2 extended_path command that the pinned 7.0 preprocessor rejects
                # (README, "Phase 4 cases"): the algorithm is tested with the 7.2 options
                @test_broken err === nothing
                ctx, err, tmp = pf4_run(case; strip_ep = true)
                @test err === nothing
                err === nothing || continue
                o = Dynare.extended_path_options(PF4_EP72[case])
                pf4_ep_check(ctx, case, row, o)
                continue
            end
            @test err === nothing
            err === nothing || (println("$case: ", first(err, 600)); continue)
            d = pf4_matlab_path(case)
            if row.group == "x"
                o = Dynare.extended_path_options(PF4_EP72[case])
                o70 = pf4_ep_options(tmp, case)
                # the 7.0 preprocessor's JSON gives the same options as the 7.2 one
                @test all(getfield(o70, f) == getfield(o, f) for f in fieldnames(Dynare.ExtendedPathOptions))
                pf4_ep_check(ctx, case, row, o)
                continue
            end
            # expectation errors
            res = Dynare.deterministic_simulation(ctx)
            @test res.status == (row.status == 1)
            tight = case in PF4_TIGHT
            gap = 0.0
            for (v, mp) in d
                i = ctx.symboltable[v].orderintype
                @test size(res.endo_simul, 2) == length(mp)
                size(res.endo_simul, 2) == length(mp) || continue
                gap = max(gap, maximum(abs.(res.endo_simul[i, :] .- mp)))
            end
            pf4_record!(tight ? "pfwee path (1e-8)" : "pfwee path (3e-4)", gap)
            @test gap <= (tight ? 1e-8 : 3e-4)
            pfwee = ctx.workspaces[:pfwee]
            g = 0.0
            same_nan = true
            for r in PF4_PFWEE_TERMINAL
                r.case == case || continue
                v = pfwee.terminal_info[ctx.symboltable[r.exogenous].orderintype, r.info_period]
                isnan(r.terminal_value) ? (same_nan &= isnan(v)) : (g = max(g, abs(v - r.terminal_value)))
            end
            for r in PF4_PFWEE_SHOCKS
                r.case == case || continue
                v = pfwee.shocks_info[ctx.symboltable[r.exogenous].orderintype, r.real_period, r.info_period]
                isnan(r.value) ? (same_nan &= isnan(v)) : (g = max(g, abs(v - r.value)))
            end
            pf4_record!("pfwee shocks_info and terminal_info", g)
            @test g <= 1e-12
            @test same_nan
            if !isnan(row.homotopy_completion_share)
                @test res.homotopy_completion_share == row.homotopy_completion_share
            end
        end
    end
    for (k, v) in sort(collect(PF4_GAPS))
        println(@sprintf("perfect_foresight phase 4: largest gap %-40s %.2e", k, v))
    end
end

#
# initval_file cases (make_fixtures_ivf.m, README "initval_file cases"): initval_file followed by
# perfect_foresight_setup and perfect_foresight_solver on pf_rbc.mod, with the data files
# variants/ivf_data*.csv written by the script.
#
# Tolerances:
#   - oo_.endo_simul and oo_.exo_simul after perfect_foresight_setup (setup_ivf.csv): every column,
#     1e-12*max(1,|MATLAB|) (the file's numbers; no computation but the auxiliary variables);
#   - the number of periods (options_.periods) exactly; the status exactly; Newton iterations
#     exactly, and then the largest residual at 1e-8 absolute (as the main cases);
#   - the paths after the solver: 3e-4 (default tolf = 1e-5, the class of the main cases);
#   - MATLAB's errors: Dynare.jl's message contains MATLAB's (`,` is `;` in the CSV).
const PFV_CASES = pf_read("cases_ivf.csv")
const PFV_SETUP = pf_read("setup_ivf.csv")
const PFV_PATHS = pf_read("paths_ivf.csv")
const PFV_GAPS = Dict{String,Float64}()
pfv_record!(k, g) = (PFV_GAPS[k] = max(get(PFV_GAPS, k, 0.0), g))

function pfv_run(case)
    tmp = mktempdir()
    cp(joinpath(PF_DIR, "variants", case * ".mod"), joinpath(tmp, case * ".mod"))
    for f in ("ivf_data.csv", "ivf_data_dates.csv", "ivf_data_missing.csv")
        cp(joinpath(PF_DIR, "variants", f), joinpath(tmp, f))
    end
    ctx = nothing
    err = nothing
    try
        ctx = redirect_stdout(devnull) do
            cd(() -> dynare(joinpath(tmp, case * ".mod"), "stoponerror"), tmp)
        end
    catch e
        err = sprint(showerror, e)
    end
    err === nothing && !(ctx isa Dynare.Context) && (err = "preprocessing failed")
    return ctx, err
end

@testset "perfect foresight: initval_file (MATLAB Dynare 7.2 parity)" begin
    for row in PFV_CASES
        case = row.case
        @testset "$case" begin
            ctx, err = pfv_run(case)
            if row.run_status == "error"
                expected = replace(row.message, ";" => ",")
                ok = err !== nothing && occursin(expected, err)
                ok || println("$case: MATLAB \"$expected\", Dynare.jl \"$(something(err, "no error"))\"")
                @test ok
                continue
            end
            @test err === nothing
            err === nothing || (println("$case: ", first(err, 400)); continue)
            setup = ctx.workspaces[:perfect_foresight_setup]
            @test setup.periods == row.periods
            g = 0.0
            n = 0
            for r in PFV_SETUP
                r.case == case || continue
                n += 1
                if r.kind == "endo"
                    v = setup.endo_simul[ctx.symboltable[r.variable].orderintype, r.column]
                else
                    v = setup.exo_simul[r.column, ctx.symboltable[r.variable].orderintype]
                end
                g = max(g, abs(v - r.value) / max(1, abs(r.value)))
            end
            pfv_record!("setup endo_simul and exo_simul (1e-12)", g)
            @test n == (ctx.models[1].endogenous_nbr + ctx.models[1].exogenous_nbr) * Int(row.endo_simul_columns)
            @test g <= 1e-12
            res = Dynare.deterministic_simulation(ctx)
            @test res.status == (row.det_sim_status == 1)
            @test size(res.endo_simul, 2) == row.endo_simul_columns
            gap = 0.0
            for r in PFV_PATHS
                r.case == case || continue
                gap = max(gap, abs(res.endo_simul[ctx.symboltable[r.variable].orderintype, r.column] - r.value))
            end
            pfv_record!("path (3e-4)", gap)
            @test gap <= 3e-4
            @test res.iterations == row.solver_iterations
            if res.iterations == row.solver_iterations
                egap = abs(res.error - row.det_sim_error)
                pfv_record!("error, same iterations (absolute)", egap)
                @test egap <= 1e-8
            end
            @test res.homotopy_iterations == row.homotopy_iterations
        end
    end
    for (k, v) in sort(collect(PFV_GAPS))
        println(@sprintf("perfect_foresight initval_file: largest gap %-40s %.2e", k, v))
    end
end
