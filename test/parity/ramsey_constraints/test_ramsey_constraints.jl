# Parity test: ramsey_constraints (bounds on the variables of a Ramsey problem) with perfect foresight, against MATLAB Dynare
# 7.2 (stock files), and what the other commands do with the block. Cases: cases.csv; fixtures: fixtures.csv, info.csv,
# written by make_fixtures.m (run_matlab.sh). What each case is for: README.md. The .mod files run through dynare() in a
# temporary folder.
using Dynare
using Dynare.SparseArrays
using Dynare.Printf: @printf
using Test
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # PP_72

const RC_DIR = @__DIR__
const RC_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

rc_data_lines(file) = [l for l in eachline(joinpath(RC_DIR, file)) if !startswith(l, "# ") && !isempty(strip(l))]

const RC_CASE_LIST = [(String(f[1]), String(f[2]), String.(split(f[3]))) for f in (split(l, ',') for l in rc_data_lines("cases.csv")[2:end])]
const RC_CASES = Dict(c[1] => (modfile = c[2], defines = c[3]) for c in RC_CASE_LIST)
const RC_FX = Dict((String(f[1]), String(f[2]), String(f[3])) => parse.(Float64, f[4:end])
                   for f in (split(l, ',') for l in rc_data_lines("fixtures.csv")))
const RC_INFO = Dict((String(f[1]), String(f[2])) => String(f[3])
                     for f in (split(l, ','; limit = 3) for l in rc_data_lines("info.csv")))

rc_names(case, object) = sort!([k[3] for k in keys(RC_FX) if k[1] == case && k[2] == object])
rc_gap(x::Real, y::Real) = isequal(x, y) || x == y ? 0.0 : (g = abs(x - y)/max(1.0, abs(y)); isnan(g) ? Inf : g)
rc_gap(x, y) = length(x) == length(y) ? maximum(rc_gap(a, b) for (a, b) in zip(x, y); init = 0.0) : Inf

# runs a case in a temporary folder; returns the context or the exception ([] when the preprocessor fails)
function rc_run(case; modfile = RC_CASES[case].modfile, defines = RC_CASES[case].defines)
    return mktempdir() do tmp
        cp(joinpath(RC_DIR, modfile * ".mod"), joinpath(tmp, case * ".mod"))
        cd(tmp) do
            try
                redirect_stdout(() -> dynare(case * ".mod", defines..., "stoponerror"), devnull)
            catch e
                e
            end
        end
    end
end

# the bounds as the solver uses them, and the periods (1 to the number of periods) in which a variable is within 1e-6 of one
function rc_bounds_check(case, context, sim)
    st = context.symboltable
    m = context.models[1]
    lb, ub = Dynare.mcp_bounds(context)
    ok = true
    for (object, binds, bounds) in (("lower", "binds_low", lb), ("upper", "binds_high", ub))
        vars = rc_names(case, object)
        ok &= sort!([st[v].orderintype for v in vars]) == findall(isfinite, bounds)
        for v in vars
            i = st[v].orderintype
            ok &= rc_gap(bounds[i], RC_FX[(case, object, v)][1]) <= RC_TOL
            path = sim.endo_simul[i, m.maximum_lag+1:end-m.maximum_lead]
            ok &= findall(x -> abs(x - bounds[i]) <= 1e-6, path) == RC_FX[(case, binds, v)]
        end
    end
    return ok
end

# the largest gap of the simulated path with MATLAB's in the case `ref`
function rc_path_gap(ref, context)
    st = context.symboltable
    sim = Dynare.deterministic_simulation(context)
    vars = rc_names(ref, "endo_simul")
    @test length(vars) == size(sim.endo_simul, 1)
    return maximum(rc_gap(sim.endo_simul[st[v].orderintype, :], RC_FX[(ref, "endo_simul", v)]) for v in vars)
end

# failed simulations in which MATLAB's solver computes with complex numbers, where Dynare.jl's sees NaN (README.md): their
# paths and homotopy steps are the same, the residual of the last iterate isn't. zlb_empty (no solution): the residual of the
# last iterate is rounding (2^-25 in MATLAB), not compared
const RC_COMPLEX = ("growth_max", "growth_max_c")

function rc_check_simulation(case, context)
    st = context.symboltable
    sim = Dynare.deterministic_simulation(context)
    @test sim isa Dynare.DeterministicSimulationResults
    status = RC_INFO[(case, "status")] == "1"
    @test sim.status == status
    @test sim.homotopy_iterations == parse(Int, RC_INFO[(case, "homotopy_iterations")])
    @test sim.homotopy_completion_share == parse(Float64, RC_INFO[(case, "homotopy_completion_share")])
    @test Dynare.mcp_equations_reordering(context.models[1].mcps, context.models[1].endogenous_nbr) ==
          parse.(Int, split(RC_INFO[(case, "reordering")]))
    vars = rc_names(case, "endo_simul")
    gap = rc_path_gap(case, context)
    sgap = status ? maximum(rc_gap(sim.steady_state[st[v].orderintype], RC_FX[(case, "steady_state", v)][1]) for v in vars) : NaN
    matlab_error = RC_FX[(case, "error", "max")][1]
    @printf("  %-28s path %.2e, steady state %.2e, error %.2e (MATLAB %.2e), status %d\n", case, gap, sgap, sim.error, matlab_error, sim.status)
    @test gap <= RC_TOL
    @test rc_bounds_check(case, context, sim)
    status && @test sgap <= RC_TOL
    if case in RC_COMPLEX
        @test_broken rc_gap(sim.error, matlab_error) <= RC_TOL
    elseif case != "zlb_empty"
        @test rc_gap(sim.error, matlab_error) <= RC_TOL
    end
    endswith(case, "welfare") && @test !isempty(rc_names(case, "welfare"))
    for f in rc_names(case, "welfare")
        @test rc_gap(getproperty(context.results.model_results[1].planner_objective_value, Symbol(f)), RC_FX[(case, "welfare", f)][1]) <= RC_TOL
    end
end

function rc_check_decision_rules(case, context)
    st = context.symboltable
    m = context.models[1]
    lre = context.results.model_results[1].linearrationalexpectations
    ss = context.results.model_results[1].trends.endogenous_steady_state
    gap = maximum(rc_gap(ss[st[v].orderintype], RC_FX[(case, "dr_ys", v)][1]) for v in rc_names(case, "dr_ys"))
    column(s) = findfirst(==(st[String(s)].orderintype), m.i_bkwrd_b)
    for p in rc_names(case, "ghx")
        v, s = split(p, ':')
        gap = max(gap, rc_gap(lre.g1_1[st[String(v)].orderintype, column(s)], RC_FX[(case, "ghx", p)][1]))
    end
    for p in rc_names(case, "ghu")
        v, e = split(p, ':')
        gap = max(gap, rc_gap(lre.g1_2[st[String(v)].orderintype, st[String(e)].orderintype], RC_FX[(case, "ghu", p)][1]))
    end
    @printf("  %-28s decision rules %.2e\n", case, gap)
    @test !isempty(rc_names(case, "ghx"))
    @test gap <= RC_TOL
end

# where Dynare.jl raises an error (README.md): a part of its message. MATLAB fails too, with an error or with status 0
const RC_ERRORS = Dict(
    "zlb_path" => "PATHSolver",
    "zlb_linear_approximation" => "should not use the linear_approximation option",
    "zlb_terminal_period" => "endogenous_terminal_period is only available with stack_solve_algo option equal to 0",
    "zlb_complex_low" => "of i in a complementarity condition is not a real number",
    "zlb_complex_high" => "of i in a complementarity condition is not a real number")
const RC_HAS_PATH = Base.get_extension(Dynare, :PathSolver) !== nothing

@testset verbose = true "ramsey_constraints (MATLAB Dynare 7.2)" begin
    @testset "$case" for (case, _, _) in RC_CASE_LIST
        failed = RC_INFO[(case, "failed")] == "1"
        r = rc_run(case)
        if case == "zlb_path" && RC_HAS_PATH
            # PATHSolver is loaded (Pkg.test()): another solver, compared with MATLAB's lmmcp at its own tolerance (tolf = 1e-5)
            @test r isa Dynare.Context && Dynare.deterministic_simulation(r).status
            gap = rc_path_gap("zlb_lmmcp", r)
            @printf("  %-28s PATH against LMMCP %.2e\n", case, gap)
            @test gap <= 1e-5
        elseif case == "zlb_linear_no_bound"
            # MATLAB stops on an unset field ("lb"); Dynare.jl solves the problem
            @test failed && r isa Dynare.Context && Dynare.deterministic_simulation(r).status
            @test rc_path_gap("zlb_linear_no_bound_newton", r) <= RC_TOL
        elseif case == "forward"
            # Dynare.jl can't build a model without lags, whatever the command (assemble_lead_lag_incidence_2 doesn't exist)
            @test !failed
            @test_broken r isa Dynare.Context
        elseif haskey(RC_ERRORS, case)
            @test r isa Exception && occursin(RC_ERRORS[case], sprint(showerror, r))
            @test failed || RC_INFO[(case, "status")] == "0"
        elseif failed && RC_INFO[(case, "message")] == "Dynare: preprocessing failed"
            # dynare() returns [] when the preprocessor fails
            @test !(r isa Dynare.Context) && !(r isa Exception)
        elseif failed
            @test r isa Exception
        else
            @test r isa Dynare.Context
            r isa Dynare.Context || (println("  $case: ", first(sprint(showerror, r), 300)); continue)
            isempty(rc_names(case, "endo_simul")) ? rc_check_decision_rules(case, r) : rc_check_simulation(case, r)
        end
    end
    @testset "MATLAB's lines options_.stack_solve_algo and options_.solve_algo" begin
        context = rc_run("zlb_original")
        steady(options) = redirect_stdout(() -> Dynare.steady_!(context, Dict{String, Any}("options" => options)), devnull)
        @test_throws "give the option solve_algo to steady" steady(Dict{String, Any}())
        @test steady(Dict{String, Any}("solve_algo" => 4)) === nothing
        # the command's own option goes first
        options = Dynare.persistent_solver_options!(context, Dict{String, Any}("stack_solve_algo" => 0))
        @test options["stack_solve_algo"] == 0 && options["solve_algo"] == 10 && !haskey(options, "lmmcp.status")
    end
    @testset "lmmcp on small problems" begin
        # F(x) = A*x - b with A positive definite: the solution of the complementarity problem is unique
        A = [4.0 1 0; 1 3 -1; 0 -1 5]
        f(b) = (x, jacobian) -> (A*x - b, jacobian ? sparse(A) : nothing)
        complementary(r, lb, ub) = all(r.x[i] - lb[i] > 1e-7 && ub[i] - r.x[i] > 1e-7 ? abs(r.F[i]) <= 1e-7 :
                                       r.x[i] - lb[i] <= 1e-7 ? r.F[i] >= -1e-7 : r.F[i] <= 1e-7 for i in 1:3)
        for lb in ([-Inf, -Inf, -Inf], [0.0, -Inf, -1.0]), ub in ([Inf, Inf, Inf], [1.0, 0.5, Inf]), b in ([1.0, 2, 3], [-5.0, 9, -20], [9.0, -4, 1])
            r = Dynare.lmmcp(f(b), zeros(3), lb, ub)
            @test r.converged
            @test all(lb .- 1e-7 .<= r.x .<= ub .+ 1e-7) && complementary(r, lb, ub)
        end
        # no solution: x > 0 with F = -1
        r = Dynare.lmmcp((x, jacobian) -> ([-1.0], jacobian ? spzeros(1, 1) : nothing), [1.0], [0.0], [Inf])
        @test !r.converged
        # NaN residuals: a failure, not an endless loop
        r = Dynare.lmmcp((x, jacobian) -> ([NaN], jacobian ? sparse([NaN;;]) : nothing), [1.0], [0.0], [Inf])
        @test !r.converged
    end
    @testset "the order of the equations" begin
        conditions(pairs...) = [(e, v, ">", "0") for (e, v) in pairs]
        @test Dynare.mcp_equations_reordering(conditions(), 3) == [1, 2, 3]
        @test Dynare.mcp_equations_reordering(conditions(1 => 2, 2 => 1), 3) == [2, 1, 3]
        @test Dynare.mcp_equations_reordering(conditions(1 => 3, 3 => 2), 3) == [2, 3, 1]
        # two bounds on a variable: two entries (get_mcps!)
        @test Dynare.mcp_equations_reordering(conditions(1 => 2, 2 => 2), 3) == [2, 1, 3]
    end
end
