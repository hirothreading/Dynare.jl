# Parity test: the options analytic_standard_errors and analytic_jacobian of method_of_moments(mom_method = GMM) at order 1 against MATLAB Dynare 7.2.
# Fixtures, tolerances and how to regenerate them: README.md here. The data and the common parts of the models are those of ../gmm_smm.
using Dynare
using LinearAlgebra
using Dynare.Printf: @printf   # Printf is not a test dependency
using Test

include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # pp_last_error_message
include(joinpath(@__DIR__, "..", "measured_noise.jl"))        # the criterion for ill-conditioned points

const MA_DIR = @__DIR__
const MA_COMMON = joinpath(@__DIR__, "..", "gmm_smm")

ma_lines(file) = filter(l -> !startswith(l, "#"), readlines(joinpath(MA_DIR, file)))
ma_rows(file) = [split(l, ',') for l in ma_lines(file)[2:end]]
# fixtures_<case>.csv: quantity => values
function ma_fixture(case)
    d = Dict{String, Vector{Float64}}()
    for r in ma_rows("fixtures_$case.csv")
        push!(get!(d, String(r[1]), Float64[]), parse(Float64, r[4]))
    end
    return d
end
# points_<case>.csv: variant => point => quantity => values (the point "data": the moments of the data)
function ma_points(case)
    d = Dict{String, Dict{String, Dict{String, Vector{Float64}}}}()
    for r in ma_rows("points_$case.csv")
        v = get!(() -> valtype(d)(), d, String(r[2]))
        push!(get!(get!(() -> valtype(v)(), v, String(r[1])), String(r[3]), Float64[]), parse(Float64, r[5]))
    end
    return d
end
# noise.csv: (case, quantity) => how far MATLAB's own result moves when the parameters are nudged by 1e-13 (make_noise.m)
const MA_NOISE = let d = Dict{Tuple{String, String}, Vector{Float64}}()
    for r in ma_rows("noise.csv")
        push!(get!(d, (String(r[1]), String(r[2])), Float64[]), parse(Float64, r[4]))
    end
    d
end
# noise_behaviour.csv: (variation, quantity) => name of the parameter ("" for one number) => how far MATLAB's own result moves (make_behaviour_noise.m)
const MA_BEHAVIOUR_NOISE = let d = Dict{Tuple{String, String}, Dict{String, Float64}}()
    for r in ma_rows("noise_behaviour.csv")
        get!(() -> Dict{String, Float64}(), d, (String(r[1]), String(r[2])))[String(r[3])] = parse(Float64, r[4])
    end
    d
end
ma_square(v) = (n = isqrt(length(v)); reshape(v, n, n))

# the plain rule of the parity tests
ma_close(julia, matlab; tol = 1e-9) = length(julia) == length(matlab) &&
    all(isequal(a, b) || abs(a - b) <= tol*max(1, abs(b)) for (a, b) in zip(julia, matlab))
# the derivatives of the moments: relative to the largest one of the parameter (the column)
function ma_jacobian_gap(julia, matlab)
    M = reshape(matlab, size(julia))
    return maximum(maximum(abs.(julia[:, k] - M[:, k]))/maximum(abs, M[:, k]) for k in axes(M, 2))
end
# the gradient: relative to 1 or the sum of the absolute values of its terms, which cancel at an optimum
function ma_gradient_gap(julia, matlab, jacobian, p, difference)
    J = reshape(jacobian, length(difference), :)
    terms = abs.(J)'*abs.(2*p.options.weighting_matrix_scaling_factor*(p.weighting.Sw'*(p.weighting.Sw*difference)))
    return maximum(abs.(julia - matlab)./max.(1, terms))
end

quiet(f) = redirect_stdout(f, devnull)

# runs a .mod file (of this folder, or the text given) in a temporary folder; returns the context
function ma_run(name, tmp; text = nothing, output = devnull)
    for file in readdir(MA_COMMON)
        (endswith(file, ".inc") || file in ("ansch_data.mat", "rbc_data.mat", "sw_data.csv", "nkm_data.csv")) &&
            cp(joinpath(MA_COMMON, file), joinpath(tmp, file); force = true)
    end
    cp(joinpath(MA_DIR, "..", "sw2007", "sw2007_common.inc"), joinpath(tmp, "sw2007_common.inc"); force = true)
    path = joinpath(tmp, "$name.mod")
    write(path, text === nothing ? read(joinpath(MA_DIR, "$name.mod"), String) : text)
    context = redirect_stdout(output) do
        cd(() -> dynare(path, "stoponerror"), tmp)
    end
    # (the callers that expect a preprocessor error give the text)
    context isa Dynare.Context || text !== nothing || error(pp_last_error_message())
    return context
end

# the options of the command in the .mod file of a case that count for the objective and the derivatives
function ma_options(case; prefilter = nothing)
    text = read(joinpath(MA_DIR, "$case.mod"), String)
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
    prefilter === nothing || (d["prefilter"] = prefilter)
    return quiet(() -> Dynare.mom_options(d))
end

# the problem of the case with MATLAB's bounds and weighting matrix: its objective, and jacobian(x) -> (value, derivatives), in MATLAB's order
function ma_problem(context, case, fx, mode; prefilter = nothing)
    D = Dynare
    options = ma_options(case; prefilter = prefilter)
    ep = context.work.estimated_parameters
    data = cd(() -> quiet(() -> D.moments_data(context, options)), MA_COMMON)
    names = String.(D.get_parameter_names(ep))
    penalty = any(p -> p isa D.NoPrior, ep.prior) ? nothing : quiet(() -> D.moments_penalty_from_priors(ep))
    results = D.MomentsResults(method = "GMM", names = names, data = data, penalty = penalty)
    perm = D.matlab_parameter_order(ep)
    iperm = invperm(perm)
    weighting = D.MomentWeighting(ma_square(fx["Sw"]), only(fx["Woptflag"]) == 1)
    problem = D.moments_problem(context, results, options, weighting, fx["lb"][iperm], fx["ub"][iperm]; derivation_mode = mode)
    f = problem.values[1]
    g = D.moments_jacobian(y -> f(y[perm]), context, data, options; mode = mode)
    jacobian(x) = ((v, J) = g(x[iperm]); (v, J[:, perm]))
    return (; results, options, weighting, problem, f, jacobian, data, names = D.matlab_parameter_name.(names)[perm])
end

# The cases: the optimizers of the search, and the mode of the derivatives. The steady state of nkm_gmm sets the parameter chi: Dynare.jl takes finite differences of the
# steady state and of the Jacobian of the model (mode -2), MATLAB stays in mode 0; both are compared with MATLAB's (README.md).
const MA_CASES = (("ansch_stages", true), ("ansch_prior", true), ("sw_gmm", true), ("nkm_gmm", false), ("rbc_gmm", false))
# The moments of rbc_gmm, a model with one shock, are collinear up to 1e-7: the optimal weighting matrix of its J test is ill conditioned (as in ../gmm_smm)
const MA_COLLINEAR = ("rbc_gmm",)

function ma_check_estimates(context, case, fx, mode, suffix)
    D = Dynare
    p = ma_problem(context, case, fx, mode)
    x = fx["mode"]
    v, J = p.jacobian(x)
    jgap = ma_jacobian_gap(J, fx["jacobian$suffix"])
    @test jgap <= 1e-9
    @test ma_close(p.data.data, fx["data_moments"])
    @test ma_close(v.model_moments, fx["model_moments"])
    @test ma_close([v.Q, v.fval], [fx["Q"]; fx["fval"]])
    g, bad = p.problem.gradient(x)
    @test !bad
    ggap = ma_gradient_gap(g, fx["gradient$suffix"], fx["jacobian$suffix"], p, p.data.data - v.model_moments)
    @test ggap <= 1e-9
    # the standard errors, with the weighting matrix of the last stage and with the others
    errors(weighting) = quiet(() -> D.moments_standard_errors(p.f, x, v.model_moments, p.data, weighting, p.options, p.names; jacobian = J))
    std, covariance, _ = errors(p.weighting)
    sgap = maximum(abs.(std./fx[suffix == "" ? "std" : "std$suffix"] .- 1))
    @test sgap <= 1e-8
    if suffix == ""
        @test maximum(abs.(covariance .- ma_square(fx["covariance"]))./(fx["std"]*fx["std"]')) <= 1e-8
        for (kind, optimal) in (("identity", false), ("diagonal", false), ("optimal", true), ("file", false))
            s, _, _ = errors(D.MomentWeighting(ma_square(fx["Sw_$kind"]), optimal))
            gap = maximum(abs.(s./fx["std_$kind"] .- 1))
            sgap = max(sgap, gap)
            @testset "$kind weighting matrix" begin
                @test gap <= 1e-8
            end
        end
        j = quiet(() -> D.moments_jtest(p.f, x, v, p.data, p.weighting, p.options))
        @test j.degrees_freedom == fx["J_test"][2]
        if case in MA_COLLINEAR
            @test measured_noise_check("$case, J test", [j.j_stat, j.p_val], fx["J_test"][[1, 3]], MA_NOISE[(case, "J_test")][[1, 3]]).ok
        else
            @test ma_close([j.j_stat, j.p_val], fx["J_test"][[1, 3]])
        end
        # close to MATLAB's standard errors by finite differences: a check of the fixtures, not of Dynare.jl
        @test maximum(abs.(std./fx["std_numerical"] .- 1)) <= 1e-3
    end
    @printf("  %-13s mode %2d, at MATLAB's estimates: derivatives of the moments %.1e, gradient %.1e, standard errors %.1e\n", case, mode, jgap, ggap, sgap)
    return p
end

# the objective, the derivatives of the moments and the gradient at MATLAB's points, with and without prefilter
function ma_check_points(context, case, fx, mode)
    for (variant, points) in sort(collect(ma_points(case)); by = first)
        p = ma_problem(context, case, fx, mode; prefilter = parse(Int, last(variant)))
        gaps = zeros(3)
        @testset "$variant" begin
            @test ma_close(p.data.data, points["data"]["data_moments"])
            for (point, m) in sort(collect(points); by = first)
                point == "data" && continue
                v, J = p.jacobian(m["x"])
                g, bad = p.problem.gradient(m["x"])
                @testset "$point" begin
                    @test v.info1 == only(m["info1"])
                    @test bad == (only(m["info1"]) != 0)
                    @test ma_close([v.fval], m["fval"])
                    if v.info1 != 0
                        # MATLAB's gradient has no value there
                        @test all(isnan, g) && all(isnan, m["gradient"])
                        continue
                    end
                    @test ma_close(v.model_moments, m["moments"])
                    gap = [ma_jacobian_gap(J, m["jacobian"]), ma_gradient_gap(g, m["gradient"], m["jacobian"], p, p.data.data - v.model_moments), 0.0]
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
function ma_check_replay(context, case, fx, p)
    D = Dynare
    n = length(p.names)
    rows = [parse.(Float64, r) for r in ma_rows("trace_$case.csv")]
    marks = [r[n+4] for r in rows]
    noise = Dict{Tuple{Int, Int}, Vector{Float64}}()          # (stage, evaluation) => moves
    for r in ma_rows("noise_replays.csv")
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
        stage == length(stages) && @test ma_close([res.fval], fx["fval"])
    end
    println("  $case, replay: $(length(stages)) stages, $(length(rows)) evaluations")
end

# The end of Dynare.jl's own search and what follows from it: listed as ill conditioned, by its cause (csminwel stops when the improvement is small, and rounding
# errors grow along the search). Compared entry by entry with the measured-noise criterion.
function ma_check_end(case, fx, r, perm)
    for (quantity, julia) in (("mode", r.mode[perm]), ("fval", [r.fval]), ("std", r.std_at_mode[perm]), ("Q", [r.Q]), ("model_moments", r.model_moments),
                              ("J_test", [r.J_test.j_stat, r.J_test.degrees_freedom, r.J_test.p_val]))
        @testset "end of the search, $quantity" begin
            @test measured_noise_check("$case, end of the search, $quantity", julia, fx[quantity], MA_NOISE[(case, quantity)]).ok
        end
    end
end

# matlab_behaviour.txt: name => outcome
ma_behaviour() = Dict(String.(split(l, " | "; limit = 2)) for l in ma_lines("matlab_behaviour.txt"))
# the numbers of an outcome: mode or std, Dynare.jl's name of the parameter => value
function ma_numbers(outcome, what)
    s = split(match(Regex("\\b$what = ([^;]*)"), outcome)[1])
    return Dict(String(s[k]) => parse(Float64, s[k+1]) for k in 1:2:length(s))
end
ma_number(outcome, what) = parse(Float64, match(Regex("\\b$what = ([^; ]*)"), outcome)[1])

@testset "method_of_moments: analytic derivatives of the moments (MATLAB Dynare 7.2)" begin
    D = Dynare
    for (case, search) in MA_CASES
        @testset "$case" begin
            mktempdir() do tmp
                fx = ma_fixture(case)
                printed = joinpath(tmp, "printed.txt")
                context = open(io -> ma_run(case, tmp; output = io), printed, "w")
                printed = read(printed, String)
                r = D.method_of_moments_results(context)
                perm = D.matlab_parameter_order(context.work.estimated_parameters)
                mode = case == "nkm_gmm" ? -2 : 0
                @testset "the command" begin
                    @test ma_close(r.bounds[perm, 1], fx["lb"]) && ma_close(r.bounds[perm, 2], fx["ub"])
                    @test occursin("- standard errors: analytic derivatives", printed)
                    @test occursin("Computing standard errors using analytical derivatives of moments", printed)
                    @test occursin("mode_compute=4): csminwel (using analytical Jacobian)", printed) == search
                    @test occursin("'analytic_derivation_mode' reset to -2", printed) == (mode == -2)
                    # the table, with MATLAB's numbers
                    t = D.MomentsResults(method = r.method, names = r.names, data = D.MomentsData(r.data.moments, r.data.labels, r.data.duplicates,
                                         fx["data_moments"], r.data.m_data, r.data.nobs, r.data.columns), model_moments = fx["model_moments"])
                    @test split(rstrip(D.moments_comparison_table(t)), '\n') == split(rstrip(join(ma_lines("table_$case.txt"), "\n")), '\n')
                    if !search
                        @test r.mode[perm] == fx["mode"]
                        @test maximum(abs.(r.std_at_mode[perm]./fx[mode == -2 ? "std_mode2" : "std"] .- 1)) <= 1e-8
                        @test ma_jacobian_gap(r.jacobian[:, perm], fx[mode == -2 ? "jacobian_mode2" : "jacobian"]) <= 1e-9
                    end
                end
                search && ma_check_end(case, fx, r, perm)
                p = ma_check_estimates(context, case, fx, 0, "")
                mode == -2 && ma_check_estimates(context, case, fx, -2, "_mode2")
                ma_check_points(context, case, fx, mode)
                search && ma_check_replay(context, case, fx, p)
            end
        end
    end

    @testset "variations of a small model" begin
        matlab = ma_behaviour()
        head(steady) = """
        var y c x; varexo e u v; parameters rho a;
        rho = 0.9; a = 0.5;
        model(linear); y = rho*y(-1)+e; c = a*y+0.3*c(-1)+u+v+a+rho; x = 0.2*y; end;
        shocks; var e = 1; var u; stderr 2; var v; stderr 0.7; end;
        varobs y c;
        $steady
        """
        plain = "steady_state_model; y = 0; x = 0; c = (a+rho)/(1-0.3); end;\n"
        sets_a = "steady_state_model; a = 0.6*rho; y = 0; x = 0; c = (a+rho)/(1-0.3); end;\n"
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
        searching(s) = replace(option("$s, weighting_matrix = ['IDENTITY_MATRIX']"), "mode_compute = 0, " => "")
        analytic = option("analytic_standard_errors")
        mktempdir() do tmp
            cp(joinpath(MA_DIR, "behaviour_data.csv"), joinpath(tmp, "b_data.csv"))
            run_text(steady, e, c) = ma_run("b", tmp; text = head(steady)*e*moments*c)
            results(steady, e, c) = D.method_of_moments_results(run_text(steady, e, c))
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
                    ("analytic", plain, estimated, analytic, "analytic", 1e-8),
                    ("numerical", plain, estimated, option("analytic_jacobian"), "analytic_jacobian_no_search", 1e-8),
                    ("only_shocks", plain, shocks_only, analytic, "only_shocks", 1e-8),
                    ("correlation", correlation, estimated, analytic, "correlation", 1e-8),
                    ("correlation_estimated", correlation, three, analytic, "correlation_estimated_numerical", 1e-6),
                    ("steady_state", sets_a, estimated, analytic, "steady_state_numerical", 1e-6))
                @testset "$name" begin
                    r = results(steady, e, c)
                    @test same(numbers(r, r.mode), ma_numbers(matlab[reference], "mode"), 0.0)
                    a, b = numbers(r, r.std_at_mode), ma_numbers(matlab[reference], "std")
                    @test same(a, b, tol)
                    @printf("  small model, %s: standard errors %.1e (tolerance %.0e)\n", name, maximum(abs(a[k]/b[k] - 1) for k in keys(b)), tol)
                    @test ma_close([r.Q, r.J_test.j_stat], [ma_number(matlab[reference], "Q"), ma_number(matlab[reference], "J")])
                end
            end
            @testset "MATLAB's faults" begin
                std(name) = ma_numbers(matlab[name], "std")
                # a calibrated correlation beside an estimated one; a parameter that is not estimated set by the steady state
                @test !same(std("correlation_estimated"), std("correlation_estimated_numerical"), 0.05)
                @test !same(std("steady_state"), std("steady_state_numerical"), 0.05)
                @test same(std("correlation"), std("correlation_numerical"), 1e-6)
                @test occursin("dynatol", matlab["steady_state_estimated"])
                # the derivatives of the moments are not in oo_.mom after the command
                @test occursin("model_moments_params_derivs = [0 0]", matlab["analytic"])
                r = results(plain, estimated, analytic)
                @test size(r.jacobian) == (4, 2)
                # an estimated parameter that the steady state changes: it has no effect, so that its column is zero and there are no standard errors
                r = results(sets_a, replace(estimated, "end;" => "a, 0.5, 0, 1; end;"), analytic)
                k = findfirst(==("a"), r.names)
                @test all(iszero, r.jacobian[:, k]) && !all(isfinite, r.std_at_mode)
            end
            @testset "the searches" begin
                reference = results(small, interior, searching("mode_compute = 4"))
                r = results(small, interior, searching("mode_compute = 4, analytic_jacobian, analytic_standard_errors"))
                # the ends of the two searches: listed as ill conditioned, by their cause, as those of the cases above
                for (name, x) in (("csminwel", reference), ("csminwel_analytic", r))
                    for (quantity, julia) in (("mode", numbers(x, x.mode)), ("std", numbers(x, x.std_at_mode)), ("Q", Dict("" => x.Q)), ("J", Dict("" => x.J_test.j_stat)))
                        moves = MA_BEHAVIOUR_NOISE[(name, quantity)]
                        reference_values = quantity in ("Q", "J") ? Dict("" => ma_number(matlab[name], quantity)) : ma_numbers(matlab[name], quantity)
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
                # SolvOpt uses it: MATLAB's minimum (the parity of the search: ../solvopt_gradient)
                r = results(small, interior, searching("mode_compute = 101, analytic_jacobian"))
                @test ma_close([r.Q], [ma_number(matlab["solvopt_analytic"], "Q")])
                @test only(only(r.stages).steps).exitflag == 1 && occursin("using analytical Jacobian", matlab["solvopt_analytic"])
                # one of two optimizers uses it
                r = results(small, interior, searching("mode_compute = 5, additional_optimizer_steps = [4], analytic_jacobian"))
                @test [s.optimizer for s in only(r.stages).steps] == [5, 4]
            end
            @testset "dirname" begin
                context = run_text(plain, estimated, replace(option("dirname = 'elsewhere', mode_check"), "nograph, " => ""))
                r = D.method_of_moments_results(context)
                @test startswith(matlab["dirname"], "runs in elsewhere")
                @test !isempty(r.files) && all(f -> isfile(f) && startswith(realpath(f), realpath(joinpath(tmp, "elsewhere", "graphs"))), r.files)
                @test basename(context.modfileinfo.modfilepath) == "b"
                # with IRF matching too
                irfs = "matched_irfs; var y; varexo e; periods 1, 2; values 1, 0.7; end;\n"
                command = "method_of_moments(mom_method = irf_matching, mode_compute = 0, cova_compute = 0, dirname = 'other');\n"
                context = ma_run("b", tmp; text = head(plain)*"estimated_params; rho, 0.8, 0, 0.99; end;\n"*irfs*command)
                r = D.method_of_moments_results(context)
                @test !isempty(r.files) && all(f -> isfile(f) && startswith(realpath(f), realpath(joinpath(tmp, "other", "graphs"))), r.files)
                @test any(f -> startswith(basename(f), "b_"), r.files)
            end
            @testset "errors" begin
                for name in ("analytic_standard_errors", "analytic_jacobian")
                    # orders 2 and 3: ../mom_analytic23
                    @test occursin("Perturbation orders higher than 3 are not implemented for GMM estimation", message(plain, estimated, option("order = 4, pruning, $name")))
                    # the preprocessor's error, in MATLAB too
                    @test occursin("requires the GMM option", message(plain, estimated, replace(option(name), "GMM" => "SMM")))
                    @test startswith(matlab[name == "analytic_jacobian" ? "smm_jacobian" : "smm"], "error: Dynare: preprocessing failed")
                end
                @test occursin("13 (lsqnonlin", message(small, interior, searching("mode_compute = 13, analytic_jacobian")))
                @test occursin("mode_compute = 1 (fmincon", message(small, interior, searching("mode_compute = 1, analytic_jacobian")))
                @test occursin("mode_compute = 3 (fminunc", message(small, interior, searching("mode_compute = 3, analytic_jacobian")))
            end
        end
    end
end
