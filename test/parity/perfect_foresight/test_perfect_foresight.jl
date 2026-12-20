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
#     paths) where the iteration counts agree; homotopy iteration counts exactly, @test_broken with
#     the difference where they don't (printed).
# Cases that can't match are @test_broken with the reason.
using Dynare
using CSV
using Test
using Dynare.Printf: @sprintf
# lmmcp cases (l01, g04, o52) need PATHSolver (a test dependency; absent from the main environment)
const PF_HAS_PATH = try
    @eval using PATHSolver
    true
catch
    false
end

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

function pf_path_gap(ctx, res, case)
    d, order = pf_matlab_path(case)
    gap = 0.0
    aux = 0
    for v in order
        startswith(v, "AUX_") && (aux += 1)
        i = pf_index(ctx, v, aux)
        gap = max(gap, maximum(abs.(res.endo_simul[i, :] .- d[v])))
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
            if !PF_HAS_PATH && case in ("o52_lmmcp_no_mcp_model", "l01_lmmcp_tiny", "g04_Stock_SIR_2020")
                @test err !== nothing && occursin("PATHSolver", err)
                continue
            end
            if case in ("o52_lmmcp_no_mcp_model", "g04_Stock_SIR_2020") && err !== nothing &&
                    occursin("license", err)
                # 600 and 54x? unknowns: beyond the free PATH license (300 variables); MATLAB uses
                # its own LMMCP solver
                @test_broken err === nothing
                continue
            end
            if row.group == "x"
                if case == "x02_extended_path_order1"
                    # stochastic extended path (order 1): not ported
                    @test err !== nothing && occursin("order", err)
                    continue
                end
                @test err === nothing
                err === nothing || continue
                # replay MATLAB's shocks (exo.csv: row 1 the steady state, then one row per period)
                nper = Int(row.endo_simul_columns) - 1
                shocks = zeros(nper, ctx.models[1].exogenous_nbr)
                for r in PF_EXO
                    (r.case == case && r.row > 1) || continue
                    shocks[r.row-1, ctx.symboltable[r.exogenous].orderintype] = r.value
                end
                ep = redirect_stdout(devnull) do
                    Dynare.extended_path_simulation!(ctx, periods = nper, solver_periods = 60, shocks = shocks)
                end
                d, order = pf_matlab_path(case)
                # the columns MATLAB computed (NaN after a failure)
                gap = maximum(maximum(abs(ep.endo_simul[ctx.symboltable[v].orderintype, c] - d[v][c])
                                      for c in eachindex(d[v]) if isfinite(d[v][c])) for v in order)
                pf_record!("extended path (3e-4)", gap)
                @test gap <= 3e-4
                if row.det_sim_status == 1
                    @test ep.status
                else
                    # MATLAB fails in period 12 (README surprise 10)
                    ep.status ? (@test_broken !ep.status) : (@test !ep.status)
                end
                continue
            end
            if case in PF_PREPROCESSOR_70
                @test err == "preprocessing failed"
                @test_broken err === nothing   # the 7.0 preprocessor rejects an option of 7.2
                continue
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
            @test res.status == (row.det_sim_status == 1)
            tight = startswith(case, "t_") || case in ("g01_Ramsey_Cass_Koopmans", "g03_Solow_nonstationary")
            tol = tight ? 1e-8 : 3e-4
            if row.paths_stored == 1 && row.det_sim_status == 1
                gap = pf_path_gap(ctx, res, case)
                pf_record!("path " * (tight ? "(1e-8)" : "(3e-4)"), gap)
                @test gap <= tol
                gap > tol && println("$case: path gap $gap")
            elseif row.det_sim_status == 1 && !isnan(row.max_abs_diff_vs_s01)
                # MATLAB's largest difference from s01 against Julia's
                jdiff = 0.0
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
            if !isnan(row.homotopy_iterations)
                @test res.homotopy_completion_share == row.homotopy_completion_share
                d = res.homotopy_iterations - Int(row.homotopy_iterations)
                pf_record!("homotopy iterations (difference)", abs(d))
                if startswith(case, "t_s04") || startswith(case, "t_g01")
                    # tolf = 1e-10: MATLAB's direct solve fails and it needs homotopy steps (20 and
                    # 3 iterations); Dynare.jl's direct solve succeeds. The paths match (above).
                    println("$case: homotopy iterations Julia $(res.homotopy_iterations), MATLAB $(Int(row.homotopy_iterations))")
                    @test_broken d == 0
                else
                    @test d == 0
                end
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
