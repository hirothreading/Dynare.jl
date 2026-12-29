# Parity test: the options analytic_standard_errors and analytic_jacobian of method_of_moments(mom_method = GMM) at orders 2 and 3 against MATLAB Dynare 7.2 (order 3: with corrections, README.md).
# Order 1: ../mom_analytic.
# Fixtures, tolerances and how to regenerate them: README.md here. The data and the common parts of the models are those of ../gmm_smm.
using Dynare
using LinearAlgebra
using Dynare.Printf: @printf   # Printf is not a test dependency
using Test

include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # pp_last_error_message
include(joinpath(@__DIR__, "..", "measured_noise.jl"))        # the criterion for ill-conditioned points

const MA23_DIR = @__DIR__
const MA23_COMMON = joinpath(@__DIR__, "..", "gmm_smm")

ma23_lines(file) = filter(l -> !startswith(l, "#"), readlines(joinpath(MA23_DIR, file)))
ma23_rows(file) = [split(l, ',') for l in ma23_lines(file)[2:end]]
# fixtures_<case>.csv: quantity => values
function ma23_fixture(case)
    d = Dict{String, Vector{Float64}}()
    for r in ma23_rows("fixtures_$case.csv")
        push!(get!(d, String(r[1]), Float64[]), parse(Float64, r[4]))
    end
    return d
end
# points_<case>.csv: variant => point => quantity => values (the point "data": the moments of the data)
function ma23_points(case)
    d = Dict{String, Dict{String, Dict{String, Vector{Float64}}}}()
    for r in ma23_rows("points_$case.csv")
        v = get!(() -> valtype(d)(), d, String(r[2]))
        push!(get!(get!(() -> valtype(v)(), v, String(r[1])), String(r[3]), Float64[]), parse(Float64, r[5]))
    end
    return d
end
# noise.csv: (case, quantity) => how far MATLAB's own result moves when the parameters are nudged by 1e-13 (make_noise.m)
const MA23_NOISE = let d = Dict{Tuple{String, String}, Vector{Float64}}()
    for r in ma23_rows("noise.csv")
        push!(get!(d, (String(r[1]), String(r[2])), Float64[]), parse(Float64, r[4]))
    end
    d
end
# noise_behaviour.csv: (variation, quantity) => name of the parameter ("" for one number) => how far MATLAB's own result moves (make_behaviour_noise.m)
const MA23_BEHAVIOUR_NOISE = let d = Dict{Tuple{String, String}, Dict{String, Float64}}()
    for r in ma23_rows("noise_behaviour.csv")
        get!(() -> Dict{String, Float64}(), d, (String(r[1]), String(r[2])))[String(r[3])] = parse(Float64, r[4])
    end
    d
end
ma23_square(v) = (n = isqrt(length(v)); reshape(v, n, n))

# the plain rule of the parity tests
ma23_close(julia, matlab; tol = 1e-9) = length(julia) == length(matlab) &&
    all(isequal(a, b) || abs(a - b) <= tol*max(1, abs(b)) for (a, b) in zip(julia, matlab))
# the derivatives of the moments: relative to the largest one of the parameter (the column)
function ma23_jacobian_gap(julia, matlab)
    M = reshape(matlab, size(julia))
    return maximum(maximum(abs.(julia[:, k] - M[:, k]))/maximum(abs, M[:, k]) for k in axes(M, 2))
end
# the gradient: relative to 1 or the sum of the absolute values of its terms, which cancel at an optimum
function ma23_gradient_gap(julia, matlab, jacobian, p, difference)
    J = reshape(jacobian, length(difference), :)
    terms = abs.(J)'*abs.(2*p.options.weighting_matrix_scaling_factor*(p.weighting.Sw'*(p.weighting.Sw*difference)))
    return maximum(abs.(julia - matlab)./max.(1, terms))
end

quiet(f) = redirect_stdout(f, devnull)

# runs a .mod file (of this folder, or the text given) in a temporary folder; returns the context
function ma23_run(name, tmp; text = nothing, output = devnull)
    for file in readdir(MA23_COMMON)
        (endswith(file, ".inc") || file in ("ansch_data.mat", "rbc_data.mat", "sw_data.csv", "nkm_data.csv")) &&
            cp(joinpath(MA23_COMMON, file), joinpath(tmp, file); force = true)
    end
    cp(joinpath(MA23_DIR, "..", "particle_filters", "sw_growth.inc"), joinpath(tmp, "sw_growth.inc"); force = true)
    path = joinpath(tmp, "$name.mod")
    write(path, text === nothing ? read(joinpath(MA23_DIR, "$name.mod"), String) : text)
    context = redirect_stdout(output) do
        cd(() -> dynare(path, "stoponerror"), tmp)
    end
    # (the callers that expect a preprocessor error give the text)
    context isa Dynare.Context || text !== nothing || error(pp_last_error_message())
    return context
end

# the options of the command in the .mod file of a case that count for the objective and the derivatives
function ma23_options(case; prefilter = nothing)
    text = read(joinpath(MA23_DIR, "$case.mod"), String)
    command = text[findlast("method_of_moments(", text)[1]:end]
    d = Dict{String, Any}("mom.mom_method" => "GMM", "mode_compute" => 4, "mom.analytic_jacobian" => true, "mom.analytic_standard_errors" => true,
                          "datafile" => match(r"datafile = '([^']*)'", command)[1])
    for (name, key, T) in (("order", "order", Int), ("nobs", "nobs", Int), ("first_obs", "first_obs", Int), ("prefilter", "prefilter", Int),
                           ("bartlett_kernel_lag", "mom.bartlett_kernel_lag", Int), ("weighting_matrix_scaling_factor", "mom.weighting_matrix_scaling_factor", Float64))
        m = match(Regex("\\b$name = ([-0-9.e]+)"), command)
        m === nothing || (d[key] = parse(T, m[1]))
    end
    m = match(r"optim = \(([^)]*)\)", command)
    m === nothing || (d["optim_opt"] = String(m[1]))
    d["pruning"] = true
    prefilter === nothing || (d["prefilter"] = prefilter)
    return quiet(() -> Dynare.mom_options(d))
end

# the problem of the case with MATLAB's bounds and weighting matrix: its objective, and jacobian(x) -> (value, derivatives), in MATLAB's order
function ma23_problem(context, case, fx, mode; prefilter = nothing)
    D = Dynare
    options = ma23_options(case; prefilter = prefilter)
    ep = context.work.estimated_parameters
    data = cd(() -> quiet(() -> D.moments_data(context, options)), MA23_COMMON)
    names = String.(D.get_parameter_names(ep))
    penalty = any(p -> p isa D.NoPrior, ep.prior) ? nothing : quiet(() -> D.moments_penalty_from_priors(ep))
    results = D.MomentsResults(method = "GMM", names = names, data = data, penalty = penalty)
    perm = D.matlab_parameter_order(ep)
    iperm = invperm(perm)
    weighting = D.MomentWeighting(ma23_square(fx["Sw"]), only(fx["Woptflag"]) == 1)
    problem = D.moments_problem(context, results, options, weighting, fx["lb"][iperm], fx["ub"][iperm]; derivation_mode = mode)
    f = problem.values[1]
    g = D.moments_jacobian(y -> f(y[perm]), context, data, options; mode = mode)
    jacobian(x) = ((v, J) = g(x[iperm]); (v, J[:, perm]))
    return (; results, options, weighting, problem, f, jacobian, data, names = D.matlab_parameter_name.(names)[perm])
end

# The cases: whether there is a search, and whether the command has analytic_standard_errors (all the searches have analytic_jacobian). The steady state of the NKM sets the parameter chi: Dynare.jl takes
# finite differences of the steady state and of the derivatives of the model (mode -2), MATLAB stays in mode 0; both are compared with MATLAB's (README.md).
const MA23_CASES = (("ansch_stages2", true, true), ("ansch_prior2", true, false), ("sw_growth2", true, true), ("nkm_order2", false, true), ("rbc_order2", false, true),
                    ("ansch_stages3", true, true), ("nkm_order3", false, true), ("rbc_order3", false, true))
ma23_order(case) = parse(Int, last(case))
# The moments of the RBC model, which has one shock, are collinear up to 1e-7: the optimal weighting matrix of its J test is ill conditioned (as in ../gmm_smm)
const MA23_COLLINEAR = ("rbc_order2", "rbc_order3")

function ma23_check_estimates(context, case, fx, mode, suffix)
    D = Dynare
    p = ma23_problem(context, case, fx, mode)
    x = fx["mode"]
    v, J = p.jacobian(x)
    jgap = ma23_jacobian_gap(J, fx["jacobian$suffix"])
    @test jgap <= 1e-9
    @test ma23_close(p.data.data, fx["data_moments"])
    @test ma23_close(v.model_moments, fx["model_moments"])
    @test ma23_close([v.Q, v.fval], [fx["Q"]; fx["fval"]])
    g, bad = p.problem.gradient(x)
    @test !bad
    ggap = ma23_gradient_gap(g, fx["gradient$suffix"], fx["jacobian$suffix"], p, p.data.data - v.model_moments)
    @test ggap <= 1e-9
    # the standard errors, with the weighting matrix of the last stage and with the others
    errors(weighting) = quiet(() -> D.moments_standard_errors(p.f, x, v.model_moments, p.data, weighting, p.options, p.names; jacobian = J))
    std, covariance, _ = errors(p.weighting)
    sgap = maximum(abs.(std./fx[suffix == "" ? "std_direct" : "std$suffix"] .- 1))
    @test sgap <= 1e-8
    if suffix == ""
        @test maximum(abs.(covariance .- ma23_square(fx["covariance"]))./(fx["std_direct"]*fx["std_direct"]')) <= 1e-8
        for (kind, optimal) in (("identity", false), ("diagonal", false), ("optimal", true), ("file", false))
            s, _, _ = errors(D.MomentWeighting(ma23_square(fx["Sw_$kind"]), optimal))
            gap = maximum(abs.(s./fx["std_$kind"] .- 1))
            sgap = max(sgap, gap)
            @testset "$kind weighting matrix" begin
                @test gap <= 1e-8
            end
        end
        j = quiet(() -> D.moments_jtest(p.f, x, v, p.data, p.weighting, p.options))
        @test j.degrees_freedom == fx["J_test"][2]
        if case in MA23_COLLINEAR
            @test measured_noise_check("$case, J test", [j.j_stat, j.p_val], fx["J_test"][[1, 3]], MA23_NOISE[(case, "J_test")][[1, 3]]).ok
        else
            @test ma23_close([j.j_stat, j.p_val], fx["J_test"][[1, 3]])
        end
        # close to MATLAB's standard errors by finite differences: a check of the fixtures, not of Dynare.jl
        @test maximum(abs.(std./fx["std_numerical"] .- 1)) <= 1e-3
    end
    @printf("  %-13s mode %2d, at MATLAB's estimates: derivatives of the moments %.1e, gradient %.1e, standard errors %.1e\n", case, mode, jgap, ggap, sgap)
    return p
end

# the objective, the derivatives of the moments and the gradient at MATLAB's points, with and without prefilter
function ma23_check_points(context, case, fx, mode)
    for (variant, points) in sort(collect(ma23_points(case)); by = first)
        p = ma23_problem(context, case, fx, mode; prefilter = parse(Int, last(variant)))
        gaps = zeros(3)
        @testset "$variant" begin
            @test ma23_close(p.data.data, points["data"]["data_moments"])
            for (point, m) in sort(collect(points); by = first)
                point == "data" && continue
                v, J = p.jacobian(m["x"])
                g, bad = p.problem.gradient(m["x"])
                @testset "$point" begin
                    @test v.info1 == only(m["info1"])
                    @test bad == (only(m["info1"]) != 0)
                    @test ma23_close([v.fval], m["fval"])
                    if v.info1 != 0
                        # MATLAB's gradient has no value there
                        @test all(isnan, g) && all(isnan, m["gradient"])
                        continue
                    end
                    @test ma23_close(v.model_moments, m["moments"])
                    gap = [ma23_jacobian_gap(J, m["jacobian"]), ma23_gradient_gap(g, m["gradient"], m["jacobian"], p, p.data.data - v.model_moments), 0.0]
                    @test gap[1] <= 1e-9
                    @test gap[2] <= 1e-9
                    gaps = max.(gaps, gap)
                end
            end
        end
        @printf("  %-13s %s: derivatives of the moments %.1e, gradient %.1e\n", case, variant, gaps[1], gaps[2])
    end
end

# MATLAB's searches replayed: csminwel gets MATLAB's values and gradients in order and must ask for MATLAB's points. The stages of the estimation are told apart by the sum of
# the elements of Sw; each starts from MATLAB's first point. The first gradient of a stage comes with the first evaluation, every other one is an evaluation of its own.
#
# Ill conditioned, listed by their cause: every replay of csminwel (the updates of the inverse Hessian amplify rounding errors along a search, as in ../gmm_smm). Compared with
# the measured-noise criterion; the moves are those of MATLAB's own csminwel1.m on the same values and gradients (make_replay_noise.m). An entry that may not be listed keeps the plain rule.
function ma23_check_replay(context, case, fx, p)
    D = Dynare
    n = length(p.names)
    rows = [parse.(Float64, r) for r in ma23_rows("trace_$case.csv")]
    marks = [r[n+4] for r in rows]
    noise = Dict{Tuple{Int, Int}, Vector{Float64}}()          # (stage, evaluation) => moves
    for r in ma23_rows("noise_replays.csv")
        r[1] == case && push!(get!(noise, (parse(Int, r[2]), parse(Int, r[3])), Float64[]), parse(Float64, r[5]))
    end
    # csminwel's random perturbations come from the uniform numbers of the start of the run
    D.osr_state(context).rng = D.MatlabTwister(0)
    stages = unique(marks)
    for (stage, mark) in enumerate(stages)
        t = rows[findall(==(mark), marks)]
        points = [r[1:n] for r in t]
        stage == 1 && @test points[1] == fx["x0"]
        asked = Vector{Float64}[]
        take(x) = (push!(asked, copy(x)); t[min(length(asked), length(t))])
        value(r) = r[n+2] != 0 ? D.moments_failure(Int(r[n+2]), r[n+3]) : D.MomentsValue(r[n+1], 0, 0.0, NaN, Float64[])
        first_gradient = true
        gradient = function (x)
            r = first_gradient ? t[1] : take(x)
            first_gradient = false
            return r[n+5:end], r[n+2] != 0
        end
        problem = D.IRFMatchingProblem(p.problem.perm, p.problem.iperm, fx["lb"], fx["ub"], Function[x -> value(take(x))], gradient)
        res = D.irf_matching_optimize(context, problem, 4, points[1], p.options, p.names)
        @test length(asked) == length(t)
        stage_end = stage == length(stages) ? fx["mode"] : rows[findfirst(==(stages[stage+1]), marks)][1:n]
        moves = reduce(vcat, [noise[(stage, k)] for k in eachindex(t)])
        length(asked) == length(t) &&
            @test measured_noise_check("$case, replay, stage $stage", reduce(vcat, asked), reduce(vcat, points), moves).ok
        @test measured_noise_check("$case, replay, end of stage $stage", res.x, stage_end, noise[(stage, 0)]).ok
        stage == length(stages) && @test ma23_close([res.fval], fx["fval"])
    end
    println("  $case, replay: $(length(stages)) stages, $(length(rows)) evaluations")
end

# The end of Dynare.jl's own search and what follows from it: listed as ill conditioned, by its cause (csminwel stops when the improvement is small, and rounding
# errors grow along the search). Compared entry by entry with the measured-noise criterion. Not the two iterations of sw_growth2, which are not listed: the plain rule (no moves).
function ma23_check_end(case, fx, r, perm)
    for (quantity, julia) in (("mode", r.mode[perm]), ("fval", [r.fval]), ("std", r.std_at_mode[perm]), ("Q", [r.Q]), ("model_moments", r.model_moments),
                              ("J_test", [r.J_test.j_stat, r.J_test.degrees_freedom, r.J_test.p_val]))
        @testset "end of the search, $quantity" begin
            @test measured_noise_check("$case, end of the search, $quantity", julia, fx[quantity], get(MA23_NOISE, (case, quantity), zeros(length(julia)))).ok
        end
    end
end

# matlab_behaviour.txt: name | files | outcome: name => outcome
ma23_behaviour() = Dict(String(first(s)) => String(last(s)) for s in split.(ma23_lines("matlab_behaviour.txt"), " | "; limit = 3))
# the numbers of an outcome: mode or std, Dynare.jl's name of the parameter => value
function ma23_numbers(outcome, what)
    s = split(match(Regex("\\b$what = ([^;]*)"), outcome)[1])
    return Dict(String(s[k]) => parse(Float64, s[k+1]) for k in 1:2:length(s))
end
ma23_number(outcome, what) = parse(Float64, match(Regex("\\b$what = ([^; ]*)"), outcome)[1])

@testset "method_of_moments: analytic derivatives of the moments, orders 2 and 3 (MATLAB Dynare 7.2)" begin
    D = Dynare
    for (case, search, analytic) in MA23_CASES
        @testset "$case" begin
            mktempdir() do tmp
                fx = ma23_fixture(case)
                printed = joinpath(tmp, "printed.txt")
                context = open(io -> ma23_run(case, tmp; output = io), printed, "w")
                printed = read(printed, String)
                r = D.method_of_moments_results(context)
                perm = D.matlab_parameter_order(context.work.estimated_parameters)
                mode = startswith(case, "nkm") ? -2 : 0
                @testset "the command" begin
                    @test ma23_close(r.bounds[perm, 1], fx["lb"]) && ma23_close(r.bounds[perm, 2], fx["ub"])
                    @test occursin("- standard errors: $(analytic ? "analytic" : "numerical") derivatives", printed)
                    @test occursin("Computing standard errors using $(analytic ? "analytical" : "numerical") derivatives of moments", printed)
                    @test occursin("GMM at higher order only works with pruning, so we set pruning option to 1.", printed) == (case == "ansch_stages2")
                    @test occursin("mode_compute=4): csminwel (using analytical Jacobian)", printed) == search
                    @test occursin("'analytic_derivation_mode' reset to -2", printed) == (mode == -2)
                    # the table, with MATLAB's numbers
                    t = D.MomentsResults(method = r.method, names = r.names, data = D.MomentsData(r.data.moments, r.data.labels, r.data.duplicates,
                                         fx["data_moments"], r.data.m_data, r.data.nobs, r.data.columns), model_moments = fx["model_moments"])
                    @test split(rstrip(D.moments_comparison_table(t)), '\n') == split(rstrip(join(ma23_lines("table_$case.txt"), "\n")), '\n')
                    if !search
                        @test r.mode[perm] == fx["mode"]
                        @test maximum(abs.(r.std_at_mode[perm]./fx[mode == -2 ? "std_mode2" : "std"] .- 1)) <= 1e-8
                        @test ma23_jacobian_gap(r.jacobian[:, perm], fx[mode == -2 ? "jacobian_mode2" : "jacobian"]) <= 1e-9
                    end
                end
                search && ma23_check_end(case, fx, r, perm)
                p = ma23_check_estimates(context, case, fx, 0, "")
                mode == -2 && ma23_check_estimates(context, case, fx, -2, "_mode2")
                ma23_check_points(context, case, fx, 0)
                search && ma23_check_replay(context, case, fx, p)
            end
        end
    end

    # stock_<case>.csv: how far MATLAB's stock files are from the reference (README.md), and both from MATLAB's own finite differences: a check of the fixtures
    @testset "the corrections of the reference, $case" for (case, _, _) in MA23_CASES
        gaps = Dict{String, Vector{Float64}}()
        foreach(r -> push!(get!(gaps, r[1], Float64[]), parse(Float64, r[4])), ma23_rows("stock_$case.csv"))
        if ma23_order(case) == 3
            # (without varphip of the NKM, whose finite differences have the step 1e-7 of its value)
            kept = case == "nkm_order3" ? (2:8) : eachindex(gaps["jacobian_stock"])
            @test maximum(gaps["jacobian_finite_differences_stock"][kept]) > 1e-3
            @test maximum(gaps["jacobian_finite_differences"][kept]) < 1e-6
        elseif case == "nkm_order2"
            @test 1e-9 < maximum(gaps["jacobian_stock"]) < 1e-6
        else
            @test all(iszero, gaps["jacobian_stock"])
        end
    end

    @testset "variations of a small model" begin
        matlab = ma23_behaviour()
        nonlinear = "model; y = rho*y(-1)+e; c = a*exp(y)+0.3*c(-1)+0.2*(c(+1)+0.1*exp(y(+1)))+u+v+rho; x = 0.2*y; end;"
        linear = "model(linear); y = rho*y(-1)+e; c = a*(1+y)+0.3*c(-1)+0.2*(c(+1)+0.1*(1+y(+1)))+u+v+rho; x = 0.2*y; end;"
        head(steady; model = nonlinear) = """
        var y c x; varexo e u v; parameters rho a;
        rho = 0.9; a = 0.5;
        $model
        shocks; var e = 1; var u; stderr 2; var v; stderr 0.7; end;
        varobs y c;
        $steady
        """
        plain = "steady_state_model; y = 0; x = 0; c = (a+rho+0.02)/0.5; end;\n"
        sets_a = "steady_state_model; a = 0.6*rho; y = 0; x = 0; c = (a+rho+0.02)/0.5; end;\n"
        correlation = plain*"shocks; corr e, u = 0.3; end;\n"
        estimated = "estimated_params; rho, 0.8, 0, 0.99; stderr u, 1.5, 0, 10; end;\n"
        three = "estimated_params; rho, 0.8, 0, 0.99; stderr u, 1.5, 0, 10; corr e, v, 0.1, -1, 1; end;\n"
        shocks_only = "estimated_params; stderr u, 1.5, 0, 10; stderr e, 1, 0, 10; end;\n"
        # the searches: smaller variances of u and v, with which they end in the interior (README.md)
        small = plain*"shocks; var u; stderr 0.3; var v; stderr 0.2; end;\n"
        interior = "estimated_params; rho, 0.8, -0.95, 0.99; stderr e, 0.8, 0, 10; end;\n"
        moments = "matched_moments; y*y; c*c; y*c(-1); c; end;\n"
        gmm = "method_of_moments(mom_method = GMM, datafile = 'b_data.csv', mode_compute = 0, nograph);\n"
        option(s) = replace(gmm, "nograph" => "nograph, $s")
        searching(s) = replace(option("$s, order = 2, weighting_matrix = ['IDENTITY_MATRIX']"), "mode_compute = 0, " => "")
        analytic(order, more = "") = option("order = $order, $(more)analytic_standard_errors")
        mktempdir() do tmp
            cp(joinpath(MA23_DIR, "behaviour_data.csv"), joinpath(tmp, "b_data.csv"))
            run_text(steady, e, c; model = nonlinear) = ma23_run("b", tmp; text = head(steady; model = model)*e*moments*c)
            results(steady, e, c; model = nonlinear) = D.method_of_moments_results(run_text(steady, e, c; model = model))
            message(steady, e, c) = try
                run_text(steady, e, c) isa D.Context ? "no error" : pp_last_error_message()
            catch err
                sprint(showerror, err)
            end
            # MATLAB's name of a parameter in its results => the position in Dynare.jl's
            function numbers(r, values)
                names = replace.(r.names, "Std(" => "shocks_std.", "Corr(" => "shocks_corr.", ", " => "_", ")" => "")
                return Dict((occursin("shocks_", n) ? n : "parameters.$n") => v for (n, v) in zip(names, values))
            end
            same(a, b, tol) = keys(a) == keys(b) && all(abs(a[k] - b[k]) <= tol*abs(b[k]) for k in keys(a))
            # at a fixed point: the standard errors of MATLAB, or, where its analytic derivatives are wrong, those of its finite differences (se_tolx = 1e-5), to 1e-6
            for (name, steady, e, c, reference, tol) in (
                    ("analytic", plain, estimated, analytic(2), "analytic", 1e-8),
                    ("numerical", plain, estimated, option("order = 2"), "numerical", 1e-8),
                    ("analytic_pruning", plain, estimated, analytic(2, "pruning, "), "analytic_pruning", 1e-8),
                    ("analytic_jacobian_no_search", plain, estimated, option("order = 2, analytic_jacobian"), "analytic_jacobian_no_search", 1e-8),
                    ("k_order_solver", plain, estimated, analytic(2, "k_order_solver, "), "k_order_solver_verbosity", 1e-8),
                    ("only_shocks", plain, shocks_only, analytic(2), "only_shocks", 1e-8),
                    ("correlation", correlation, estimated, analytic(2), "correlation", 1e-8),
                    ("correlation_estimated", correlation, three, analytic(2), "correlation_estimated_numerical", 1e-6),
                    ("steady_state", sets_a, estimated, analytic(2), "steady_state_numerical", 1e-6),
                    ("order3", plain, estimated, analytic(3), "order3", 1e-8),
                    ("order3_correlation", correlation, estimated, analytic(3), "order3_correlation", 1e-8),
                    ("order3_correlation_estimated", correlation, three, analytic(3), "order3_correlation_estimated_numerical", 1e-6),
                    ("order3_steady_state", sets_a, estimated, analytic(3), "order3_steady_state_numerical", 1e-6))
                @testset "$name" begin
                    r = results(steady, e, c)
                    @test same(numbers(r, r.mode), ma23_numbers(matlab[reference], "mode"), 0.0)
                    a, b = numbers(r, r.std_at_mode), ma23_numbers(matlab[reference], "std")
                    @test same(a, b, tol)
                    @printf("  small model, %s: standard errors %.1e (tolerance %.0e)\n", name, maximum(abs(a[k]/b[k] - 1) for k in keys(b)), tol)
                    @test ma23_close([r.Q, r.J_test.j_stat], [ma23_number(matlab[reference], "Q"), ma23_number(matlab[reference], "J")])
                end
            end
            @testset "MATLAB's faults" begin
                std(name) = ma23_numbers(matlab[name], "std")
                for o in ("", "order3_")
                    # a calibrated correlation beside an estimated one; a parameter that is not estimated set by the steady state
                    @test !same(std("$(o)correlation_estimated"), std("$(o)correlation_estimated_numerical"), 0.01)
                    @test !same(std("$(o)steady_state"), std("$(o)steady_state_numerical"), 0.01)
                end
                # the derivatives at order 3: the stock formulas against finite differences, and the corrected ones
                @test !same(std("order3_verbosity"), std("order3_numerical"), 1e-4)
                @test same(std("order3"), std("order3_numerical"), 1e-6)
                @test occursin("dynatol", matlab["steady_state_estimated"])
                # stock Dynare 7.2 stops at order 3 and with k_order_solver
                @test occursin("verbosity", matlab["order3_stock"]) && occursin("verbosity", matlab["k_order_solver"])
                # an estimated parameter that the steady state changes: it has no effect, so that its column is zero and there are no standard errors
                r = results(sets_a, replace(estimated, "end;" => "a, 0.5, 0, 1; end;"), analytic(2))
                k = findfirst(==("a"), r.names)
                @test all(iszero, r.jacobian[:, k]) && !all(isfinite, r.std_at_mode)
            end
            @testset "a linear model" begin
                # MATLAB stops at orders 2 and 3; Dynare.jl gives the derivatives of order 1, as the objective its moments
                @test startswith(matlab["linear"], "error: ") && startswith(matlab["linear_order3"], "error: ")
                b = ma23_numbers(matlab["linear_order1"], "std")
                for o in 1:3
                    r = results(plain, estimated, analytic(o); model = linear)
                    @test same(numbers(r, r.std_at_mode), b, 1e-8)
                end
            end
            @testset "the searches" begin
                # the four combinations of the two options; the ends of the searches are listed as ill conditioned, by their cause, as those of the cases above
                for (name, s) in (("csminwel", ""), ("csminwel_analytic", ", analytic_jacobian, analytic_standard_errors"), ("csminwel_jacobian", ", analytic_jacobian"),
                                  ("csminwel_standard_errors", ", analytic_standard_errors"))
                    x = results(small, interior, searching("mode_compute = 4$s"))
                    for (quantity, julia) in (("mode", numbers(x, x.mode)), ("std", numbers(x, x.std_at_mode)), ("Q", Dict("" => x.Q)), ("J", Dict("" => x.J_test.j_stat)))
                        moves = MA23_BEHAVIOUR_NOISE[(name, quantity)]
                        reference_values = quantity in ("Q", "J") ? Dict("" => ma23_number(matlab[name], quantity)) : ma23_numbers(matlab[name], quantity)
                        ks = sort(collect(keys(moves)))
                        @testset "$name, $quantity" begin
                            @test keys(julia) == keys(reference_values) == keys(moves)
                            @test measured_noise_check("small model, $name, $quantity", [julia[k] for k in ks], [reference_values[k] for k in ks], [moves[k] for k in ks]).ok
                        end
                    end
                end
                # newrat doesn't use the gradient, in MATLAB neither: the same search
                @test split(matlab["newrat"], ';')[1:4] == split(matlab["newrat_analytic"], ';')[1:4]
                a, b = results(small, interior, searching("mode_compute = 5")), results(small, interior, searching("mode_compute = 5, analytic_jacobian"))
                @test a.mode == b.mode && a.fval == b.fval
            end
            @testset "errors" begin
                @test occursin("Perturbation orders higher than 3 are not implemented for GMM", matlab["order4"])
                @test occursin("Perturbation orders higher than 3 are not implemented for GMM", message(plain, estimated, analytic(4)))
                @test occursin("does not support measurement error", matlab["measurement_error"])
                @test occursin("does not support measurement error", message(plain, replace(estimated, "end;" => "stderr y, 0.1, 0, 1; end;"), analytic(2)))
                unit_root = "does not support unit roots at higher order"
                @test occursin(unit_root, matlab["unit_root"])
                @test occursin(unit_root, message(plain, replace(estimated, "rho, 0.8, 0, 0.99;" => "rho, 1, 0, 2;"), analytic(2, "qz_criterium = 1.000001, ")))
                # the preprocessor's error, in MATLAB too
                @test startswith(matlab["smm"], "error: Dynare: preprocessing failed")
                @test occursin("requires the GMM option", message(plain, estimated, replace(analytic(2), "GMM" => "SMM")))
            end
        end
    end
end
