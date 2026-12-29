# Parity test: method_of_moments(mom_method = GMM | SMM) and the block matched_moments against MATLAB Dynare 7.2.
# Fixtures, tolerances and how to regenerate them: README.md here.
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # pp_last_error_message
include(joinpath(@__DIR__, "..", "measured_noise.jl"))        # the criterion for ill-conditioned points

const GS_DIR = @__DIR__

gs_csv(file) = CSV.File(joinpath(GS_DIR, file); comment = "#", stringtype = String, types = Dict(:value => Float64, :name => String), validate = false)

# fixtures_<case>.csv as a dictionary: quantity => values
function gs_fixture(case)
    d = Dict{String, Vector{Float64}}()
    for r in gs_csv("fixtures_$case.csv")
        push!(get!(d, r.quantity, Float64[]), r.value)
    end
    return d
end
gs_square(v) = (n = isqrt(length(v)); reshape(v, n, n))

# points_<case>.csv: variant => point => quantity => values (the point "data": the moments of the data and the diagonal of the weighting matrix's factor)
function gs_points(case)
    d = Dict{String, Dict{String, Dict{String, Vector{Float64}}}}()
    for r in gs_csv("points_$case.csv")
        v = get!(() -> valtype(d)(), d, r.variant)
        push!(get!(get!(() -> valtype(v)(), v, r.point), r.quantity, Float64[]), r.value)
    end
    return d
end

# the plain rule of the parity tests (an infinite or missing value of MATLAB only matches the same value)
gs_close(julia, matlab; tol = 1e-9) = length(julia) == length(matlab) &&
    all(isequal(a, b) || (isfinite(a) && isfinite(b) && abs(a - b) <= tol * max(1, abs(b))) for (a, b) in zip(julia, matlab))
gs_gap(julia, matlab) = maximum(abs(a - b) / max(1, abs(b)) for (a, b) in zip(julia, matlab) if isfinite(b); init = 0.0)

# runs a .mod file (of this folder, or the text given) in a temporary folder; returns the context
function gs_run(name, tmp; text = nothing, output = devnull)
    for file in readdir(GS_DIR)
        (endswith(file, ".inc") || endswith(file, ".mat") || file in ("sw_data.csv", "nkm_data.csv", "rbc_missing.csv")) &&
            cp(joinpath(GS_DIR, file), joinpath(tmp, file); force = true)
    end
    cp(joinpath(GS_DIR, "..", "sw2007", "sw2007_common.inc"), joinpath(tmp, "sw2007_common.inc"); force = true)
    path = joinpath(tmp, "$name.mod")
    text === nothing ? cp(joinpath(GS_DIR, "$name.mod"), path; force = true) : write(path, text)
    context = redirect_stdout(output) do
        cd(() -> dynare(path, "stoponerror"), tmp)
    end
    # (the callers that expect a preprocessor error give the text)
    context isa Dynare.Context || text !== nothing || error(pp_last_error_message())
    return context
end

# the options of the method_of_moments command of a .mod file of this folder that count for the objective
function gs_options(case)
    text = read(joinpath(GS_DIR, "$case.mod"), String)
    command = text[findlast("method_of_moments(", text)[1]:end]
    number(name) = (m = match(Regex("\\b$name = ([-0-9.e]+)"), command); m === nothing ? nothing : parse(Float64, m[1]))
    d = Dict{String, Any}("mom.mom_method" => occursin("= SMM", command) ? "SMM" : "GMM", "mode_compute" => 0,
                          "datafile" => match(r"datafile = '([^']*)'", command)[1], "pruning" => occursin("pruning", command))
    for (name, key) in ("order" => "order", "nobs" => "nobs", "first_obs" => "first_obs", "prefilter" => "prefilter", "burnin" => "mom.burnin",
                        "simulation_multiple" => "mom.simulation_multiple", "seed" => "mom.seed", "bartlett_kernel_lag" => "mom.bartlett_kernel_lag")
        v = number(name)
        v === nothing || (d[key] = Int(v))
    end
    for (name, key) in ("se_tolx" => "mom.se_tolx", "weighting_matrix_scaling_factor" => "mom.weighting_matrix_scaling_factor")
        v = number(name)
        v === nothing || (d[key] = v)
    end
    occursin("bounded_shock_support", command) && (d["mom.bounded_shock_support"] = true)
    return d
end

# the label of a variant in make_fixtures.m => the changes of the options
const GS_VARIANTS = Dict{String, Any}(
    "plain" => (;), "order1" => (; order = 1), "order2" => (; order = 2), "order3" => (; order = 3), "order1_prefilter" => (; order = 1, prefilter = 1),
    "order2_prefilter" => (; order = 2, prefilter = 1), "order3_prefilter" => (; order = 3, prefilter = 1),
    "order1_identity" => (; order = 1, prefilter = 0), "order2_identity" => (; order = 2, prefilter = 0), "order3_identity" => (; order = 3, prefilter = 0),
    "order2_pruning" => (; order = 2), "order3_pruning" => (; order = 3), "order2_no_pruning" => (; order = 2, pruning = false),
    "order3_no_pruning" => (; order = 3, pruning = false), "order2_k_order_solver" => (; order = 2, k_order_solver = true),
    "prefilter" => (; order = 2, prefilter = 1), "hp_filter" => (; order = 2, hp_filter = 1600), "one_sided_hp_filter" => (; order = 2, one_sided_hp_filter = 1600),
    "bandpass" => (; order = 2, var"bandpass.indicator" = true, var"bandpass.passband" = [8, 20]))
gs_variant(v) = Dict{String, Any}(String(k) => x for (k, x) in pairs(GS_VARIANTS[v]))

function gs_shocks(context, case)
    read_matrix(f) = (t = gs_csv(f); reduce(hcat, [Float64.(getproperty(t, n)) for n in propertynames(t)]))
    structural = read_matrix("shocks_$(case)_structural.csv")
    options = Dynare.mom_options(gs_options(case))
    file = "shocks_$(case)_measurement.csv"
    measurement = isfile(joinpath(GS_DIR, file)) ? read_matrix(file) :
                  zeros(size(structural, 1) - options.burnin, length(context.work.observed_variables))
    return Dynare.SMMShocks(structural, measurement)
end

quiet(f) = redirect_stdout(f, devnull)

# the objective of MATLAB's fixtures: the results (the moments of the data), the options, the weighting in force and the problem
function gs_problem(context, case, fx; changes = Dict{String, Any}(), shocks = nothing)
    D = Dynare
    options = quiet(() -> D.mom_options(merge(gs_options(case), changes)))
    ep = context.work.estimated_parameters
    # a run leaves the estimates in the context: the starting values of the steady state don't matter for these models
    data = cd(() -> quiet(() -> D.moments_data(context, options)), GS_DIR)
    names = String.(D.get_parameter_names(ep))
    penalty = any(p -> p isa D.NoPrior, ep.prior) ? nothing : quiet(() -> D.moments_penalty_from_priors(ep))
    r = D.MomentsResults(method = options.method, names = names, data = data, penalty = penalty)
    shocks === nothing || (r.shocks = D.bounded_shocks(shocks, options.bounded_shock_support))
    perm = D.matlab_parameter_order(ep)
    lb, ub = fx["lb"][invperm(perm)], fx["ub"][invperm(perm)]
    n = length(data.data)
    weighting = D.MomentWeighting(Matrix{Float64}(I, n, n), false)
    return (; results = r, options, weighting, problem = D.moments_problem(context, r, options, weighting, lb, ub), names = D.matlab_parameter_name.(names)[perm])
end

# the objective at MATLAB's points
function gs_check_points(context, case, fx; shocks = nothing)
    D = Dynare
    for (variant, points) in sort(collect(gs_points(case)); by = first)
        p = gs_problem(context, case, fx; changes = gs_variant(variant), shocks = shocks)
        data, matlab = p.results.data, points["data"]
        @testset "$case, $variant, data" begin
            @test gs_close(data.data, matlab["data_moments"])
            W, _ = D.stage_weighting_matrix(endswith(variant, "_identity") ? "IDENTITY_MATRIX" : "DIAGONAL", 1, data, Float64[], p.options.bartlett_kernel_lag, "")
            p.weighting.Sw = D.weighting_cholesky(W, "")
            @test gs_close(diag(p.weighting.Sw), matlab["Sw"])
        end
        for (point, m) in sort(collect(points); by = first)
            point == "data" && continue
            v = p.problem.values[1](m["x"])
            @testset "$case, $variant, $point" begin
                @test v.info1 == only(m["info1"])
                @test gs_close([v.info4], m["info4"])
                @test gs_close([v.fval], m["fval"])
                if v.info1 == 0 && only(m["info1"]) == 0
                    @test gs_close([v.Q], m["Q"])
                    @test gs_close(v.model_moments, m["moments"])
                end
            end
            @printf("  %-16s %-22s %-14s code %d (%d) value %.10g (MATLAB %.10g), gap: value %.1e, moments %.1e\n", case, variant, point, v.info1,
                    only(m["info1"]), v.fval, only(m["fval"]), gs_gap([v.fval], m["fval"]),
                    v.info1 == 0 && haskey(m, "moments") ? gs_gap(v.model_moments, m["moments"]) : 0.0)
        end
    end
end

# The RBC model has one shock: its moments are collinear up to 1e-7 or 1e-8 even when centered, and the inverse of their covariance matrix
# is known to about 1e-9 on either side (README.md). What is computed from it, the standard errors and the J test, is compared.
const GS_COLLINEAR = ("rbc_gmm",)

# at MATLAB's estimates: the data, the bounds, the weighting matrices, the objective, the standard errors and the J test
function gs_check_estimates(context, case, fx; shocks = nothing)
    D = Dynare
    p = gs_problem(context, case, fx; shocks = shocks)
    data, options, f = p.results.data, p.options, p.problem.values[1]
    @test data.nobs == only(fx["nobs"])
    @test gs_close(data.data, fx["data_moments"])
    @test gs_close(data.m_data[1, :], fx["m_data_first"])
    @test gs_close(data.m_data[end, :], fx["m_data_last"])
    W = D.optimal_weighting_matrix(data.m_data, fx["data_moments"], options.bartlett_kernel_lag)
    Wm = D.optimal_weighting_matrix(data.m_data, fx["model_moments"], options.bartlett_kernel_lag)
    # (relative to the scale of each entry, as the Hessian of ../hessian)
    scaled(A, B) = (s = sqrt.(diag(B)); maximum(abs.(A .- B) ./ max.(1, s * s')))
    wgap = max(scaled(W, gs_square(fx["W_optimal"])), scaled(Wm, gs_square(fx["W_optimal_model"])))
    if case in GS_COLLINEAR
        println("  $case: the optimal weighting matrix is not compared (gap $wgap): see README.md")
    else
        @test wgap <= 1e-9
    end
    p.weighting.Sw, p.weighting.optimal = gs_square(fx["Sw"]), only(fx["Woptflag"]) == 1
    v = f(fx["mode"])
    @test gs_close([v.fval], fx["fval"])
    @test gs_close([v.Q], fx["Q"])
    @test gs_close(v.model_moments, fx["model_moments"])
    std, covariance, _ = quiet(() -> D.moments_standard_errors(f, fx["mode"], v.model_moments, data, p.weighting, options, p.names))
    sgap = maximum(abs.(std ./ fx["std"] .- 1))
    @test sgap <= 1e-5
    @test maximum(abs.(covariance .- gs_square(fx["covariance"])) ./ (fx["std"] * fx["std"]')) <= 1e-5
    j = quiet(() -> D.moments_jtest(f, fx["mode"], v, data, p.weighting, options))
    @test j.degrees_freedom == fx["J_test"][2]
    @test gs_close([j.j_stat, j.p_val], fx["J_test"][[1, 3]])
    @printf("  %-16s at MATLAB's estimates: weighting matrix gap %.1e, value %.1e, moments %.1e, standard errors %.1e, J test %.1e\n", case, wgap,
            gs_gap([v.fval], fx["fval"]), gs_gap(v.model_moments, fx["model_moments"]), sgap, gs_gap([j.j_stat, j.p_val], fx["J_test"][[1, 3]]))
    return p
end

# MATLAB's searches replayed: newrat and csminwel get MATLAB's value at each point that they ask for, and must ask for MATLAB's points in order. The stages
# of the estimation (another weighting matrix each) are told apart by the sum of the elements of Sw, and each starts from MATLAB's first point.
#
# Ill conditioned: the searches by csminwel alone, GS_REPLAY_ILL_CONDITIONED. Only the updates of the inverse Hessian are computed in a replay, and a long search
# amplifies their rounding errors: MATLAB's own csminwel1.m moves too when its start and its initial inverse Hessian are nudged by 1e-13 (noise_replays.csv,
# make_replay_noise.m, the method of ../osr). Compared with the measured-noise criterion, entry by entry (an entry that doesn't move keeps the plain rule). The others: 1e-10.
const GS_REPLAY_ILL_CONDITIONED = ("ansch_gmm", "sw_gmm", "nkm_gmm")
function gs_check_replay(context, case, fx, p, optimizers)
    D = Dynare
    tab = gs_csv("trace_$case.csv")
    names = propertynames(tab)
    n = length(p.names)
    points = [[Float64(getproperty(t, names[k])) for k in 1:n] for t in tab]
    marks = [t.sum_Sw for t in tab]
    stages = unique(marks)
    noise = Dict{Tuple{Int, Int}, Vector{Float64}}()          # (stage, evaluation) => moves
    for t in gs_csv("noise_replays.csv")
        t.case == case && push!(get!(noise, (t.stage, t.evaluation), Float64[]), t.move)
    end
    x, fval = fx["x0"], NaN
    # csminwel's random perturbations come from the uniform numbers of the start of the run
    D.osr_state(context).rng = D.MatlabTwister(0)
    gap = 0.0
    for (stage, mark) in enumerate(stages)
        rows = findall(==(mark), marks)
        stage == 1 && @test points[1] == fx["x0"]
        x = points[rows[1]]
        asked = Vector{Float64}[]
        replay = function (y)
            push!(asked, copy(y))
            k = length(asked)
            k <= length(rows) || return D.moments_failure(177, 0.1)
            t = tab[rows[k]]
            # (the recorded value of a failed point has the penalty of the search in it; the optimizers add it themselves)
            return t.info1 != 0 ? D.moments_failure(Int(t.info1), t.info4) : D.MomentsValue(t.fval, 0, 0.0, NaN, Float64[])
        end
        problem = D.IRFMatchingProblem(p.problem.perm, p.problem.iperm, fx["lb"], fx["ub"], Function[replay])
        for o in optimizers
            res = D.irf_matching_optimize(context, problem, o, x, p.options, p.names)
            x, fval = collect(Float64, res.x), res.fval
        end
        @test length(asked) == length(rows)
        gap = max(gap, maximum(maximum(abs.(a .- points[r])) for (a, r) in zip(asked, rows)))
        # the end of a stage: the start of the next one, or the estimates
        stage_end = stage == length(stages) ? fx["mode"] : points[findfirst(==(stages[stage + 1]), marks)]
        if case in GS_REPLAY_ILL_CONDITIONED
            moves = reduce(vcat, [noise[(stage, k)] for k in eachindex(rows)])
            @test measured_noise_check("$case, replay, stage $stage", reduce(vcat, asked), reduce(vcat, points[rows]), moves).ok
            @test measured_noise_check("$case, replay, end of stage $stage", x, stage_end, noise[(stage, 0)]).ok
        else
            @test gap <= 1e-10
            @test gs_close(x, stage_end; tol = 1e-10)
        end
    end
    @test gs_close([fval], fx["fval"]; tol = 1e-10)
    @printf("  %-16s replay: %d stages, %d points, gap %.1e\n", case, length(stages), length(points), gap)
end

# noise.csv: (case, quantity) => how far the end of MATLAB's own search moves when the parameters are nudged by 1e-13 (make_noise.m)
gs_noise(case, quantity) = [t.move for t in gs_csv("noise.csv") if t.case == case && t.quantity == quantity]

# The end of Dynare.jl's own search and what follows from it. Every search by newrat or csminwel is listed as ill conditioned, by its cause: both work with
# finite differences of the objective, and stop when the improvement is small, so that rounding differences move the end by far more than 1e-9.
# Compared entry by entry with the measured-noise criterion (../measured_noise.jl); an entry that may not be listed keeps the plain rule.
# Listed quantities that fail the criterion. They depend on the rounding of the build, which the option --check-bounds changes too (with bounds checking forced,
# the loops of Base's sums are not vectorised): Pkg.test forces it up to Julia 1.12 and no longer does in 1.13. Measured on the M4 (Julia 1.12) and on the Xeon
# (Julia 1.10 and 1.13), with and without --check-bounds=yes, the same with the pinned preprocessor and with the 7.2 build:
# - a model moment at the end of the search of ansch_prior (newrat) is 2.0e-3 from MATLAB's, where MATLAB's own end moves by 7.5e-5 (bound 7.5e-4), on arm64
#   with bounds checking and on x86_64 under Julia 1.10 without it; the objective there is within 7.4e-6 of MATLAB's 2.41. Within the bound on arm64 without
#   bounds checking (3.5e-4) and on x86_64 with it.
# - on x86_64 under Julia 1.13 without bounds checking, the search of ansch_gmm (csminwel alone) ends in another place: the objective is 2.0e-2 above MATLAB's
#   0.0062 (bound 2.2e-4), one parameter is on its bound and the covariance matrix of the estimates is not positive definite, so that the six quantities fail.
#   With bounds checking there, and in the other five settings, the objective ends within 2.7e-5 of MATLAB's.
const GS_BOUNDS_CHECKED = Base.JLOptions().check_bounds == 1
const GS_END_BROKEN =
    (Sys.ARCH == :aarch64 && GS_BOUNDS_CHECKED) || (Sys.ARCH == :x86_64 && !GS_BOUNDS_CHECKED && VERSION < v"1.11") ? (("ansch_prior", "model_moments"),) :
    Sys.ARCH == :x86_64 && !GS_BOUNDS_CHECKED ? Tuple(("ansch_gmm", q) for q in ("mode", "fval", "std", "Q", "model_moments", "J_test")) : ()
function gs_check_end(case, fx, r, perm)
    for (quantity, julia) in (("mode", r.mode[perm]), ("fval", [r.fval]), ("std", r.std_at_mode[perm]), ("Q", [r.Q]), ("model_moments", r.model_moments),
                              ("J_test", [r.J_test.j_stat, r.J_test.degrees_freedom, r.J_test.p_val]))
        @testset "$case, end of the search, $quantity" begin
            ok = measured_noise_check("$case, end of the search, $quantity", julia, fx[quantity], gs_noise(case, quantity)).ok
            if (case, quantity) in GS_END_BROKEN
                @test_broken ok
            else
                @test ok
            end
        end
    end
    @test r.parameters == r.mode
end

# matlab_behaviour.txt: name => outcome
gs_behaviour() = Dict(split(l, " | "; limit = 2)[1] => String(split(l, " | "; limit = 2)[2])
                      for l in eachline(joinpath(GS_DIR, "matlab_behaviour.txt")) if !startswith(l, "#"))
gs_vector(s) = parse.(Float64, split(strip(s, ['[', ']']), r"[ ;]+"))

@testset "GMM and SMM parity (MATLAB Dynare 7.2)" begin
    D = Dynare
    mktempdir() do tmp
        # (the case, the optimizers of its search)
        for (case, optimizers) in (("ansch_orders", ()), ("rbc_gmm", ()), ("ansch_smm", ()), ("rbc_me", ()), ("ansch_gmm", (4,)), ("ansch_prior", (5,)),
                                   ("ansch_smm_search", (5, 4)), ("sw_gmm", (4,)), ("nkm_gmm", (4,)))
            @testset "$case" begin
                fx = gs_fixture(case)
                context = gs_run(case, tmp)
                r = D.method_of_moments_results(context)
                perm = D.matlab_parameter_order(context.work.estimated_parameters)
                smm = r.method == "SMM"
                shocks = smm ? gs_shocks(context, case) : nothing
                # the bounds of the command
                @testset "the command" begin
                    @test gs_close(r.bounds[perm, 1], fx["lb"])
                    @test gs_close(r.bounds[perm, 2], fx["ub"])
                    isempty(optimizers) && @test gs_close(r.mode[perm], fx["x0"])
                    # the model is left at the estimates
                    for (k, name) in enumerate(r.names)
                        haskey(context.symboltable, name) && @test context.work.params[context.symboltable[name].orderintype] == r.mode[k]
                    end
                    # the table, with MATLAB's numbers
                    t = D.MomentsResults(method = r.method, names = r.names, data = D.MomentsData(r.data.moments, r.data.labels, r.data.duplicates,
                                         fx["data_moments"], r.data.m_data, r.data.nobs, r.data.columns), model_moments = fx["model_moments"])
                    @test split(rstrip(D.moments_comparison_table(t)), '\n') ==
                          split(rstrip(join(filter(l -> !startswith(l, "#"), readlines(joinpath(GS_DIR, "table_$case.txt"))), "\n")), '\n')
                end
                if smm && !isempty(optimizers)
                    # the command with MATLAB's normal numbers
                    field = Dict{String, Any}("options" => merge(gs_options(case), Dict{String, Any}("mode_compute" => optimizers[1],
                                              "additional_optimizer_steps" => collect(optimizers[2:end]), "nograph" => true)))
                    r = cd(() -> quiet(() -> D.method_of_moments!(context, field; smm_shocks = shocks)), GS_DIR)
                end
                if !isempty(optimizers)
                    @test all(s -> [t.optimizer for t in s.steps] == collect(optimizers), r.stages)
                    gs_check_end(case, fx, r, perm)
                end
                gs_check_points(context, case, fx; shocks = shocks)
                p = gs_check_estimates(context, case, fx; shocks = shocks)
                isempty(optimizers) || gs_check_replay(context, case, fx, p, optimizers)
                if case == "ansch_prior"
                    # mode_check at MATLAB's estimates. Its second column is the objective plus the change of the penalty from the estimates, Dynare.jl's distance the
                    # objective less that change
                    p.results.mode = fx["mode"][invperm(perm)]
                    p.weighting.Sw = gs_square(fx["Sw"])
                    options = D.mom_options(merge(gs_options(case), Dict{String, Any}("mode_check.status" => true, "mode_check.number_of_points" => 6,
                                                                                              "mode_check.neighbourhood_size" => 0.3)))
                    mc = quiet(() -> D.moments_mode_check(p.problem, p.results, context.work.estimated_parameters, options))
                    tab = gs_csv("mode_check_$case.csv")
                    for (k, i) in enumerate(perm)
                        rows = [t for t in tab if t.parameter == k]
                        @test gs_close(mc.grid[i], [t.x for t in rows])
                        @test gs_close(mc.objective[i], [t.objective for t in rows])
                        @test gs_close(mc.distance[i], [2 * t.objective - t.second for t in rows])
                    end
                    @test D.method_of_moments_results(context).mode_check !== nothing
                end
            end
        end
    end

    @testset "inputs that MATLAB rejects or treats otherwise, options" begin
        matlab = gs_behaviour()
        head = """
        var y c x; varexo e u; parameters rho a;
        rho = 0.9; a = 0.5;
        model(linear); y = rho*y(-1)+e; c = a*y+0.3*c(-1)+u; x = 0.2*y; end;
        shocks; var e = 1; var u; stderr 2; end;
        varobs y c;
        """
        estimated = "estimated_params; rho, 0.8, 0, 0.99; stderr u, 1.5, 0, 10; end;\n"
        moments = "matched_moments; y*y; c*c; y*c(-1); c; end;\n"
        gmm = "method_of_moments(mom_method = GMM, datafile = 'b_data.csv', mode_compute = 0, nograph);\n"
        smm = replace(gmm, "GMM" => "SMM")
        option(command, s) = replace(command, "nograph" => "nograph, $s")
        prior = "estimated_params; rho, 0.8, 0, 0.99, beta_pdf, 0.7, 0.1; stderr u, 1.5, 0, 10, gamma_pdf, 1.5, 0.5; end;\n"
        mktempdir() do tmp
            cp(joinpath(GS_DIR, "behaviour_data.csv"), joinpath(tmp, "b_data.csv"))
            for (name, W) in ("b_eye3" => Matrix(1.0I, 3, 3), "b_negative" => -Matrix(1.0I, 4, 4), "b_diagonal" => Matrix(Diagonal([1.0, 2.0, 3.0, 4.0])))
                D.MAT.matwrite(joinpath(tmp, "$name.mat"), Dict("weighting_matrix" => W))
            end
            D.MAT.matwrite(joinpath(tmp, "b_other.mat"), Dict("other" => 1.0))
            run_text(e, m, c) = gs_run("b", tmp; text = head * e * m * c)
            results(e, m, c) = D.method_of_moments_results(run_text(e, m, c))
            message(e, m, c) = try
                # (no context: the preprocessor's own error)
                run_text(e, m, c) isa D.Context ? "no error" : pp_last_error_message()
            catch err
                sprint(showerror, err)
            end
            # the same sentence as MATLAB's message
            squeeze(s) = replace(s, r"\s+" => " ")
            for (name, e, m, c) in (
                    ("order4", estimated, moments, option(gmm, "order = 4, pruning")),
                    ("hp_filter", estimated, moments, option(gmm, "hp_filter = 1600")),
                    ("one_sided_hp_filter", estimated, moments, option(gmm, "one_sided_hp_filter = 1600")),
                    ("bandpass_filter", estimated, moments, option(gmm, "bandpass_filter = [6, 32]")),
                    ("no_matched_moments", estimated, "", gmm),
                    ("not_observed", estimated, replace(moments, "c; end;" => "x; end;"), gmm),
                    ("third_moment", estimated, replace(moments, "y*y;" => "y^3;"), gmm),
                    ("mixed_priors", replace(estimated, "stderr u, 1.5, 0, 10;" => "stderr u, 1.5, 0, 10, gamma_pdf, 1.5, 0.5;"), moments, gmm),
                    ("measurement_error", replace(estimated, "end;" => "stderr y, 0.1, 0, 1; end;"), moments, gmm),
                    ("not_initialized", replace(estimated, "rho, 0.8, 0, 0.99;" => "rho, , 0, 0.99;"), moments, gmm),
                    ("outside_bounds", replace(estimated, "rho, 0.8, 0, 0.99;" => "rho, 0.995, 0, 0.99;"), moments, gmm),
                    ("few_moments", estimated, "matched_moments; y*y; end;\n", gmm),
                    ("nobs_vector", estimated, moments, option(gmm, "nobs = [40:50]")),
                    ("weights_size", estimated, moments, option(gmm, "weighting_matrix = ['b_eye3.mat']")),
                    ("weights_negative", estimated, moments, option(gmm, "weighting_matrix = ['b_negative.mat']")),
                    ("weights_name", estimated, moments, option(gmm, "weighting_matrix = ['b_other.mat']")))
                @testset "$name" begin
                    m_julia, m_matlab = message(e, m, c), matlab[name]
                    if name in ("hp_filter", "one_sided_hp_filter", "bandpass_filter") && !PP_72
                        # the preprocessor of DynarePreprocessor_jll doesn't know these options in method_of_moments
                        @test m_julia != "no error"
                        continue
                    end
                    @test startswith(m_matlab, "error: ")
                    # (MATLAB's load only warns about a missing variable, so that its own message is not reached)
                    words = name == "outside_bounds" ? "outside parameter bounds" : name == "weights_name" ? "No matrix named 'weighting_matrix' could be found in b_other.mat" :
                            replace(chopprefix(m_matlab, "error: "), r"^method_of_moments: " => "")
                    @test occursin(squeeze(words), squeeze(m_julia))
                end
            end
            # rejected by Dynare.jl alone, or with a message of its own
            for (e, m, c, words) in (
                    (estimated, moments, replace(gmm, "mode_compute = 0, " => ""), "13 (lsqnonlin"),
                    (estimated, moments, replace(gmm, "mode_compute = 0" => "mode_compute = 13"), "13 (lsqnonlin"),
                    (estimated, moments, option(gmm, "additional_optimizer_steps = [13]"), "additional_optimizer_steps = 13 (lsqnonlin"),
                    (estimated, moments, replace(smm, "mode_compute = 0" => "mode_compute = 1"), "mode_compute = 1 (fmincon"),
                    # (both are ported at orders 1 to 3: ../mom_analytic, ../mom_analytic23; MATLAB refuses order 4)
                    (estimated, moments, option(gmm, "order = 4, analytic_standard_errors"), "Perturbation orders higher than 3 are not implemented for GMM estimation"),
                    (estimated, moments, option(gmm, "order = 4, analytic_jacobian"), "Perturbation orders higher than 3 are not implemented for GMM estimation"),
                    (prior, moments, option(gmm, "mh_replic = 100"), "mh_replic > 0 is not supported"),
                    (estimated, moments, option(gmm, "tex"), "the option tex is not supported"),
                    (estimated, moments, option(gmm, "xls_sheet = 'a'"), "xls_sheet is not supported"),
                    (estimated, moments, option(smm, "order = 4"), "order = 4 is not supported"),
                    (estimated, moments, option(gmm, "order = 2, lyapunov_doubling_tol = 1e-12"), "lyapunov_doubling_tol"),
                    (estimated, moments, option(gmm, "nobs = 100"), "must not be greater than 60"),
                    (estimated, moments, replace(gmm, "datafile = 'b_data.csv', " => ""), "requires a data file"),
                    (estimated, moments, option(smm, "hp_filter = 1600, one_sided_hp_filter = 1600"), PP_72 ? "can only use one of HP" : ""),
                    (estimated, "data(file = 'b_data.csv');\n" * moments, gmm, "simultaneously use the data command and the datafile option"),
                    (estimated, moments, replace(gmm, "b_data.csv" => "b.csv"), "not allowed to have the same name"),
                    (replace(estimated, "rho, 0.8, 0, 0.99;" => "rho, 1.2, 0, 2;"), moments, gmm, "Blanchard"))
                @testset "$words" begin
                    @test occursin(words, message(e, m, c))
                end
            end

            # runs, with MATLAB's numbers (GMM: no random numbers)
            function check_run(name, r)
                m = match(r"^runs: data = (\[.*?\]|\S+); Q = (\S+); J = (\S+); model = (.*)$", matlab[name])
                @testset "$name" begin
                    @test m !== nothing
                    @test gs_close(r.data.data, gs_vector(m[1]))
                    if r.method == "GMM"
                        @test gs_close([r.Q], [parse(Float64, m[2])])
                        @test gs_close(r.model_moments, gs_vector(m[4]))
                        @test m[3] == "none" ? r.J_test === nothing : gs_close([r.J_test.j_stat], [parse(Float64, m[3])])
                    end
                end
            end
            reference = results(estimated, moments, gmm)
            check_run("reference", reference)
            check_run("reference_smm", results(estimated, moments, smm))
            check_run("two_blocks", results(estimated, moments * "matched_moments; y*y; c*c; c*c(-1); end;\n", gmm))
            check_run("just_identified", results(estimated, "matched_moments; y*y; c*c; end;\n", gmm))
            check_run("penalized_no_prior", results(estimated, moments, option(gmm, "penalized_estimator")))
            check_run("prior", results(prior, moments, gmm))
            check_run("mh_replic", results(estimated, moments, option(gmm, "mh_replic = 100")))
            check_run("calibrated_measurement_error", results("shocks; var y; stderr 0.5; end;\n" * estimated, moments, gmm))
            # MATLAB stops at order 2 for a linear model, at order 3 and with k_order_solver: Dynare.jl gives the moments of the (linear) solution
            for (name, s) in (("order2_linear", "order = 2, pruning"), ("order3", "order = 3, pruning"), ("k_order_solver", "k_order_solver"))
                @testset "$name" begin
                    @test startswith(matlab[name], "error: ")
                    @test gs_close(results(estimated, moments, option(gmm, s)).model_moments, reference.model_moments)
                end
            end
            @test startswith(matlab["order2_linear_smm"], "error: ")
            @test results(estimated, moments, option(smm, "order = 2, pruning")).model_moments ≈ results(estimated, moments, smm).model_moments rtol = 1e-9

            @testset "optimizers, mode_file, verbose, parallel tasks" begin
                best = parse(Float64, match(r"Q = (\S+);", matlab["search"])[1])
                search(a; more = "", weights = "weighting_matrix = ['IDENTITY_MATRIX']") =
                    results(replace(estimated, "0.8, 0, 0.99" => "0.8, -0.95, 0.99"), moments,      # (SolvOpt stops at a bound)
                            option(replace(gmm, "mode_compute = 0" => "mode_compute = $a"), "$weights$more"))
                r = results(estimated, moments, replace(gmm, "mode_compute = 0" => "mode_compute = 4, additional_optimizer_steps = [5], verbose"))
                @test abs(r.Q - best) <= 1e-6
                @test [length(s.steps) for s in r.stages] == [2, 2]
                @test [s.optimal for s in r.stages] == [false, true]
                reference_search = search(4)
                for (a, more) in ((8, ""), (101, ""), (2, ", optim = ('MaxIter', 20000)"), (9, ""))
                    ra = search(a; more = more)
                    @test only(only(ra.stages).steps).optimizer == a
                    @test ra.fval - reference_search.fval <= 1e-4
                end
                # a weighting matrix in a file; the starting values in a mode file
                D.MAT.matwrite(joinpath(tmp, "b_mode.mat"), Dict("xparam1" => reshape([1.7, 0.6], :, 1), "hh" => Matrix(1.0I, 2, 2), "parameter_names" => reshape(["stderr u", "rho"], :, 1)))
                rf = results(estimated, moments, option(gmm, "mode_file = b_mode, weighting_matrix = ['b_diagonal']"))
                @test sort(rf.mode) == [0.6, 1.7]
                d = rf.data.data - rf.model_moments
                @test rf.Q ≈ sum(k * d[k]^2 for k in 1:4) rtol = 1e-12
                # the finite differences by one task or by several: the same search, bit for bit
                context = run_text(estimated, moments, smm)
                field = Dict{String, Any}("options" => Dict{String, Any}("mom.mom_method" => "SMM", "datafile" => joinpath(tmp, "b_data.csv"), "mode_compute" => 5,
                                                                         "nograph" => true))
                r1, r4 = quiet() do
                    D.method_of_moments!(context, field; ntasks = 1), D.method_of_moments!(context, field; ntasks = 4)
                end
                @test r1.mode == r4.mode && r1.fval == r4.fval
                # seed: the same draws in every run, others with another seed
                field["options"]["mode_compute"] = 0
                rs = quiet(() -> D.method_of_moments!(context, field))
                @test rs.shocks.structural == r1.shocks.structural
                field["options"]["mom.seed"] = 5
                @test quiet(() -> D.method_of_moments!(context, field)).shocks.structural != r1.shocks.structural
                field["options"]["mom.bounded_shock_support"] = true
                @test maximum(abs, quiet(() -> D.method_of_moments!(context, field)).shocks.measurement) == 2
                @test_throws ErrorException quiet(() -> D.method_of_moments!(context, field; smm_shocks = D.SMMShocks(zeros(3, 2), zeros(3, 2))))
                # the graphs
                rd = results(estimated, moments, replace(gmm, "nograph" => "mode_check"))
                @test "CheckPlots_1.png" in basename.(rd.files)
                @test rd.mode_check.objective == rd.mode_check.distance
            end
        end
    end
end
