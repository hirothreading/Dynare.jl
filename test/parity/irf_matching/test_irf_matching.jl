# Parity test: method_of_moments(mom_method = irf_matching) and the blocks matched_irfs and matched_irfs_weights against MATLAB Dynare 7.2.
# Fixtures, tolerances and how to regenerate them: README.md here.
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # pp_last_error_message
include(joinpath(@__DIR__, "..", "measured_noise.jl"))        # the criterion for ill-conditioned points

const IM_DIR = @__DIR__

im_csv(file) = CSV.File(joinpath(IM_DIR, file); comment = "#", stringtype = String, types = Dict(:value => Float64, :name => String), validate = false)

# fixtures_<case>.csv as a dictionary: quantity => values
function im_fixture(case)
    d = Dict{String, Vector{Float64}}()
    for r in im_csv("fixtures_$case.csv")
        push!(get!(d, r.quantity, Float64[]), r.value)
    end
    return d
end
im_square(v) = (n = isqrt(length(v)); reshape(v, n, n))

# points_<case>.csv: (point, variant) => quantity => values
function im_points(case)
    d = Dict{Tuple{String, String}, Dict{String, Vector{Float64}}}()
    for r in im_csv("points_$case.csv")
        push!(get!(get!(d, (r.point, r.variant), Dict{String, Vector{Float64}}()), r.quantity, Float64[]), r.value)
    end
    return d
end

# the plain rule of the parity tests (an infinite or missing value of MATLAB only matches the same value)
im_close(julia, matlab; tol = 1e-9) = length(julia) == length(matlab) &&
    all(isequal(a, b) || (isfinite(a) && isfinite(b) && abs(a - b) <= tol * max(1, abs(b))) for (a, b) in zip(julia, matlab))
im_gap(julia, matlab) = maximum(abs(a - b) / max(1, abs(b)) for (a, b) in zip(julia, matlab) if isfinite(b); init = 0.0)

# runs a .mod file (of this folder, or the text given) in a temporary folder; returns the context
function im_run(name, tmp; text = nothing, output = devnull)
    for (dir, file) in ((IM_DIR, "rbc_common.inc"), (IM_DIR, "rbc_data.inc"), (IM_DIR, "sw_params.inc"), (IM_DIR, "sw_data.inc"), (IM_DIR, "nkm_data.inc"), (IM_DIR, "nkm_unconstrained.inc"),
                        (joinpath(IM_DIR, "..", "sw2007"), "sw2007_common.inc"))
        cp(joinpath(dir, file), joinpath(tmp, file); force = true)
    end
    path = joinpath(tmp, "$name.mod")
    text === nothing ? cp(joinpath(IM_DIR, "$name.mod"), path; force = true) : write(path, text)
    context = redirect_stdout(output) do
        cd(() -> dynare(path, "stoponerror"), tmp)
    end
    # (the callers that expect a preprocessor error give the text)
    context isa Dynare.Context || text !== nothing || error(pp_last_error_message())
    return context
end

# the bounds of a finished run (Dynare.jl's order) and MATLAB's order of its parameters
function im_setup(context)
    D = Dynare
    r = D.method_of_moments_results(context)
    ep = context.work.estimated_parameters
    lb, ub = D.irf_matching_bounds(ep, 1e-10, r.bayesian)
    perm = D.matlab_parameter_order(ep)
    return r, lb, ub, perm, invperm(perm)
end

# the matched IRFs, the weighting matrix, the starting values and the bounds
function im_check_data(context, fx)
    D = Dynare
    r, lb, ub, perm, _ = im_setup(context)
    @test r.data.data == fx["data_moments"]
    @test r.data.index == fx["irf_index"]
    @test r.data.horizon == only(fx["horizon"])
    W = zeros(size(r.data.W))
    for (i, j, v) in zip(fx["W_row"], fx["W_column"], fx["W_value"])
        W[Int(i), Int(j)] = v
    end
    @test r.data.W == W
    @test im_close([r.data.Winv_logdet], fx["Winv_logdet"])
    @test im_close(lb[perm], fx["lb"])
    @test im_close(ub[perm], fx["ub"])
end

# A point of points_<case>.csv on the edge of the Blanchard and Kahn conditions: the first root of the autoregressive process of rbc_ml is 0.999999 there
# (the upper bound less 1e-6, make_fixtures.m), which is the value of qz_criterium, so that the last bit of the eigenvalue computed by LAPACK decides
# whether it counts as explosive. MATLAB counts it as explosive (code 3), on arm64 (the fixture) and on x86_64 (R2025b on the Mac Pro, the same script,
# 2026-12-28), and so does Dynare.jl on arm64. On x86_64 Dynare.jl finds the eigenvalue equal to the criterium and solves the model under Julia 1.13
# (OpenBLAS 0.3.30), and under Julia 1.10 (OpenBLAS 0.3.23) LAPACK's dgges fails to reorder the decomposition (its error n + 2), reported as code 8.
const IM_EDGE_BROKEN = Sys.ARCH == :x86_64 ? (("rbc_ml", "near3", "plain"),) : ()

# the objective at MATLAB's points
function im_check_points(context, case; order2_draws = nothing)
    D = Dynare
    r, lb, ub, _, iperm = im_setup(context)
    for ((point, variant), p) in sort(collect(im_points(case)); by = first)
        solution = D.StochSimulOptions(; order = order2_draws === nothing ? 1 : 2, replic = order2_draws === nothing ? 1 : 2,
                                       drop = order2_draws === nothing ? 100 : 20, pruning = occursin("pruning1", variant),
                                       relative_irf = variant == "relative" || occursin("relative1", variant),
                                       LRE_options = D.LinearRationalExpectationsOptions(
                                           generalized_schur = D.LRE.GeneralizedSchurOptions(criterium = 1 - 1e-6)))
        f = D.irf_matching_objective(context, r.data, D.MomOptions(solution = solution), lb, ub; irf_draws = order2_draws)
        v = f(p["x"][iperm])
        if (case, point, variant) in IM_EDGE_BROKEN
            @testset "$case, $point, $variant" begin
                @test_broken v.info1 == only(p["info1"])
            end
            @printf("  %-12s %-14s %-24s code %d (MATLAB %d): on the edge of the Blanchard and Kahn conditions\n", case, point, variant, v.info1,
                    only(p["info1"]))
            continue
        end
        @testset "$case, $point, $variant" begin
            @test v.info1 == only(p["info1"])
            @test im_close([v.info4], p["info4"])
            @test im_close([v.fval], p["fval"])
            if v.info1 == 0
                @test im_close([v.Q], p["Q"])
                @test im_close(v.model_moments, p["moments"])
            end
        end
        @printf("  %-12s %-14s %-24s value %.10g (MATLAB %.10g), gap: value %.1e, IRFs %.1e\n", case, point, variant, v.fval, only(p["fval"]),
                im_gap([v.fval], p["fval"]), v.info1 == 0 ? im_gap(v.model_moments, p["moments"]) : 0.0)
    end
end

# the Hessian (relative to the scale of each entry), the standard deviations and the Laplace approximation at MATLAB's mode, with the
# tolerances of ../hessian
function im_check_hessian(context, fx)
    D = Dynare
    r, lb, ub, _, _ = im_setup(context)
    problem = D.IRFMatchingProblem(context, r.data, D.MomOptions(solution = D.mom_options(Dict("mom.mom_method" => "IRF_MATCHING")).solution), lb, ub)
    H, invhess, std = D.irf_matching_hessian(problem, fx["mode"])
    Hm = im_square(fx["hessian"])
    s = sqrt.(abs.(diag(Hm)))
    gap = maximum(abs.(H .- Hm) ./ (s * s'))
    @test gap <= 1e-6
    std_gap = maximum(abs.(std ./ fx["std"] .- 1))
    @test std_gap <= 1e-5
    fval = problem.values[1](fx["mode"]).fval
    laplace = haskey(fx, "laplace") ? D.laplace_approximation(invhess, fval) - only(fx["laplace"]) : 0.0
    @test abs(laplace) <= 1e-4
    return @sprintf("at MATLAB's mode: Hessian gap %.1e, standard deviations %.1e, Laplace %.1e", gap, std_gap, abs(laplace))
end

# MATLAB's searches replayed: newrat and csminwel get MATLAB's value at each point that they ask for, and must ask for MATLAB's points in order
function im_check_replay(context, case, fx, optimizers)
    D = Dynare
    r, lb, ub, perm, iperm = im_setup(context)
    tab = im_csv("trace_$case.csv")
    names = propertynames(tab)
    n = length(perm)
    points = [[Float64(getproperty(t, names[k])) for k in 1:n] for t in tab]
    asked = Vector{Float64}[]
    replay = function (x)
        push!(asked, copy(x))
        k = length(asked)
        k <= length(points) || return D.irf_matching_failure(50, 0.1)
        # (the recorded value of a failed point has the penalty of the search in it; newrat adds it itself)
        failed = tab[k].info1 != 0
        return D.IRFMatchingValue(failed ? Inf : tab[k].fval, Int(tab[k].info1), tab[k].info4, NaN, Float64[], zeros(0, 0, 0))
    end
    problem = D.IRFMatchingProblem(perm, iperm, fx["lb"], fx["ub"], Function[replay])
    x = fx["x0"]
    local res
    for o in optimizers
        res = D.irf_matching_optimize(context, problem, o, x, D.MomOptions(), D.matlab_parameter_name.(r.names)[perm])
        x = res.x
    end
    @test length(asked) == length(points)
    @test maximum(maximum(abs.(a .- b)) for (a, b) in zip(asked, points)) <= 1e-10
    @test im_close(res.x, fx["mode"]; tol = 1e-10)
    @test im_close([res.fval], fx["fval"]; tol = 1e-10)
end

# noise.csv: (case, quantity) => how far the end of MATLAB's own search moves when the parameters are nudged by 1e-13 (make_noise.m)
im_noise(case, quantity) = [t.move for t in im_csv("noise.csv") if t.case == case && t.quantity == quantity]

# The end of Dynare.jl's own search and what follows from it. Every search by newrat or csminwel is listed as ill conditioned, by its cause: both work with
# finite differences of the objective, and stop when the improvement is small, so that rounding differences move the end by far more than 1e-9.
# Compared entry by entry with the measured-noise criterion (../measured_noise.jl); an entry that may not be listed keeps the plain rule.
# Listed quantities that fail the criterion: on x86_64 under Julia 1.13, a standard deviation at the end of the search of rbc_bayes is 4.5e-6 from MATLAB's,
# where MATLAB's own end moves by 2.0e-7 (bound 2.0e-6), and 2.8e-6 on arm64 under Julia 1.13 (1.13.6, with or without bounds checking); 6.7e-7 under
# Julia 1.10 on x86_64 and 9.3e-7 on arm64 under Julia 1.12 (with or without bounds checking), within the bound.
const IM_END_BROKEN = (Sys.ARCH == :x86_64 && VERSION >= v"1.11") || (Sys.ARCH == :aarch64 && VERSION >= v"1.13") ? (("rbc_bayes", "std"),) : ()
function im_check_end(context, case, fx)
    r, _, _, perm, _ = im_setup(context)
    z = maximum(abs.(r.mode[perm] .- fx["mode"]) ./ fx["std"])
    for (quantity, julia) in (("mode", r.mode[perm]), ("fval", [r.fval]), ("std", r.std_at_mode[perm]), ("Q", [r.Q]),
                              ("laplace", [get(r.marginal_density, "LaplaceApproximation", NaN)]))
        haskey(fx, quantity) || continue
        @testset "$quantity" begin
            ok = measured_noise_check("$case, end of the search, $quantity", julia, fx[quantity], im_noise(case, quantity)).ok
            if (case, quantity) in IM_END_BROKEN
                @test_broken ok
            else
                @test ok
            end
        end
    end
    @test r.parameters == r.mode
    # the model is left at the mode
    ep = r.names
    for (k, name) in enumerate(ep)
        haskey(context.symboltable, name) || continue
        @test context.work.params[context.symboltable[name].orderintype] == r.mode[k]
    end
    return @sprintf("own search: mode within %.1e standard deviation, value %.10g (MATLAB %.10g)", z, r.fval, only(fx["fval"]))
end

# the final output (Q, model_moments, irf_model_varobs) at MATLAB's values of the parameters
function im_check_final(context, fx, x)
    D = Dynare
    r, lb, ub, _, iperm = im_setup(context)
    options = D.mom_options(Dict("mom.mom_method" => "IRF_MATCHING"))
    v = D.irf_matching_objective(context, r.data, options, lb, ub; all_shocks = true)(x[iperm])
    @test im_close([v.Q], fx["Q"])
    @test im_close(v.model_moments, fx["model_moments"])
    @test im_close(vec(v.irf_model_varobs), fx["irf_model_varobs"])
end

chopprefix_error(s) = s[(ncodeunits("error: ") + 1):end]

# matlab_behaviour.txt: name => outcome
im_behaviour() = Dict(split(l, " | "; limit = 2)[1] => String(split(l, " | "; limit = 2)[2])
                      for l in eachline(joinpath(IM_DIR, "matlab_behaviour.txt")) if !startswith(l, "#"))

@testset "IRF matching parity (MATLAB Dynare 7.2)" begin
    D = Dynare
    mktempdir() do tmp
        for (case, optimizers) in (("rbc_ml", (5, 4)), ("rbc_bayes", (5,)), ("sw_irf", (5,)), ("nkm_irf", (5,)))
            @testset "$case" begin
                fx = im_fixture(case)
                context = im_run(case, tmp)
                r = D.method_of_moments_results(context)
                @test r.bayesian == haskey(fx, "laplace")
                @test [s.optimizer for s in r.steps] == collect(optimizers)
                message = im_check_end(context, case, fx)
                im_check_data(context, fx)
                im_check_points(context, case)
                im_check_final(context, fx, fx["mode"])
                hessian_message = im_check_hessian(context, fx)
                im_check_replay(context, case, fx, optimizers)
                println("  $case: $message; $hessian_message")
                # the graphs: the priors and the comparison of the IRFs
                if case in ("rbc_ml", "rbc_bayes")
                    @test all(isfile, r.files)
                    @test "$(case)_matched_irf_eps_g1.png" in basename.(r.files)
                    @test ("Priors_1.png" in basename.(r.files)) == (case == "rbc_bayes")
                else
                    @test isempty(r.files)
                end
            end
        end

        @testset "rbc_order2: the IRFs at order 2 with MATLAB's shocks" begin
            context = im_run("rbc_order2", tmp)
            fx = im_fixture("rbc_order2")
            im_check_data(context, fx)
            tab = im_csv("normals_rbc_order2.csv")
            normals = Dict((s, j) => reduce(vcat, [[t.z1 t.z2] for t in tab if t.shock == s && t.replication == j]) for s in 1:2, j in 1:2)
            # irf.m: the normal numbers times the upper Cholesky factor of the covariance matrix in force
            draws(s, j) = normals[(s, j)] * cholesky(Symmetric(context.models[1].Sigma_e)).U
            im_check_points(context, "rbc_order2"; order2_draws = draws)
            # without them each evaluation draws its own shocks (as MATLAB's)
            r, lb, ub, _, _ = im_setup(context)
            o = D.mom_options(Dict("mom.mom_method" => "IRF_MATCHING", "order" => 2, "pruning" => true, "replic" => 2, "drop" => 20))
            f = D.irf_matching_objective(context, r.data, o, lb, ub)
            @test f(r.mode).fval != f(r.mode).fval
        end

        @testset "rbc_calib: starting values from the calibration" begin
            context = im_run("rbc_calib", tmp)
            fx = im_fixture("rbc_calib")
            r, _, _, perm, _ = im_setup(context)
            @test im_close(r.mode[perm], fx["mode"])
            @test im_close([r.fval], fx["fval"])
            @test im_close([r.Q], fx["Q"])
            @test im_close(vec(r.irf_model_varobs), fx["irf_model_varobs"])
            @test all(isnan, r.std_at_mode) && isempty(r.hessian)      # cova_compute = 0
            im_check_points(context, "rbc_calib")
        end

        @testset "rbc_mcmc" begin
            fx = im_fixture("rbc_mcmc")
            context = im_run("rbc_mcmc", tmp)
            r, lb, ub, perm, iperm = im_setup(context)
            ep = context.work.estimated_parameters
            im_check_data(context, fx)
            options = D.MomOptions(solution = D.mom_options(Dict("mom.mom_method" => "IRF_MATCHING")).solution, mcmc_replic = 1000, nograph = true)
            # MATLAB's draws replayed, from MATLAB's mode and covariance matrix
            normals = im_csv("normals_rbc_mcmc.csv")
            iterations = im_csv("iterations_rbc_mcmc.csv")
            uniforms = [t.u for t in iterations if !isnan(t.u)]
            rng = D.MHReplayRandom(permutedims(reduce(vcat, [[t.z1 t.z2] for t in normals])), uniforms)
            replay = D.IRFMatchingResults(names = r.names, data = r.data, bayesian = true, mode = fx["mode"][iperm],
                                          covariance = im_square(fx["covariance"])[iperm, iperm])
            redirect_stdout(() -> D.irf_matching_mcmc!(replay, context, r.data, options, lb, ub; rng = rng), devnull)
            @test rng.inormal == length(normals) && rng.iuniform == length(uniforms)
            chains = im_csv("chains_rbc_mcmc.csv")
            names = propertynames(chains)
            draws = cat([reduce(vcat, [[getproperty(t, names[2]) getproperty(t, names[3])] for t in chains if t.block == b]) for b in 1:2]...; dims = 3)
            logpost = reduce(hcat, [[t.logpost for t in chains if t.block == b] for b in 1:2])
            @test maximum(abs.(replay.chains.draws[:, perm, :] .- draws)) <= 1e-10
            @test maximum(abs.(replay.chains.logpost .- logpost)) <= 1e-6
            @test all(replay.chains.jscale .== fx["jscale"])
            s = replay.statistics
            for (julia, q) in ((s.mean, "posterior_mean"), (s.median, "posterior_median"), (s.var, "posterior_variance"), (s.hpd_lb, "posterior_hpdinf"),
                               (s.hpd_ub, "posterior_hpdsup"), (replay.metropolis_mean, "metropolis_mean"))
                @test im_close(julia[perm], fx[q])
            end
            @test im_close(vec(s.deciles[perm, :]), fx["posterior_deciles"])
            @test im_close(vec(replay.metropolis_covariance[perm, perm]), fx["mh_covariance"])
            @test abs(replay.marginal_density["ModifiedHarmonicMean"] - only(fx["mhm"])) <= 1e-8
            # the final output is at the posterior mean
            im_check_final(context, fx, fx["posterior_mean"])
            # the command's own draws
            @test r.parameters == r.statistics.mean
            @test r.metropolis_mean ≈ r.statistics.mean rtol = 1e-13
            @test size(r.chains.draws) == (1000, 2, 2)
            @test isfinite(r.marginal_density["ModifiedHarmonicMean"])
            @test r.convergence !== nothing
            z = abs.(r.statistics.mean[perm] .- fx["posterior_mean"]) ./ sqrt.(fx["posterior_variance"])
            @test all(z .<= 0.5)
            @printf("  rbc_mcmc: replay gap %.1e; own draws: posterior means within %.2f posterior standard deviations of MATLAB's\n",
                    maximum(abs.(replay.chains.draws[:, perm, :] .- draws)), maximum(z))
        end

        @testset "options of the MCMC" begin
            text = read(joinpath(IM_DIR, "rbc_mcmc.mod"), String)
            old = "mh_nblocks = 2, mh_replic = 1000, nograph);"
            @test occursin(old, text)
            # the scale tuned to an acceptance rate, from the prior variances, one chain; the graphs of the posterior
            context = im_run("rbc_tune", tmp; text = replace(text, old =>
                "mh_nblocks = 1, mh_replic = 3000, mh_tune_jscale = 0.4, mcmc_jumping_covariance = prior_variance, plot_priors = 0);"))
            r = D.method_of_moments_results(context)
            @test size(r.chains.draws) == (3000, 2, 1)
            @test r.chains.jscale != 2.38/sqrt(2)
            @test abs(only(r.statistics.acceptance_ratio) - 0.4) <= 0.1
            @test "PriorsAndPosteriors_1.png" in basename.(r.files)
            @test !("Priors_1.png" in basename.(r.files))
        end

        @testset "the other optimizers, mode_file, mode_check, verbose" begin
            text = read(joinpath(IM_DIR, "rbc_ml.mod"), String)
            command = "method_of_moments(mom_method = irf_matching, mode_compute = 5, additional_optimizer_steps=[4]);"
            @test occursin(command, text)
            fx = im_fixture("rbc_ml")
            # each from the starting values; none may end above MATLAB's minimum by more than 1e-4
            for (optimizer, more) in ((8, ""), (101, ""), (2, ", optim = ('MaxIter', 20000)"), (9, ""))
                context = im_run("rbc_opt$optimizer", tmp; text = replace(text, command =>
                    "method_of_moments(mom_method = irf_matching, mode_compute = $optimizer, nograph$more);"))
                r = D.method_of_moments_results(context)
                @test only(r.steps).optimizer == optimizer
                @test r.fval - only(fx["fval"]) <= 1e-4
                @printf("  mode_compute = %d: value %.8f (MATLAB's newrat and csminwel %.8f)\n", optimizer, r.fval, only(fx["fval"]))
            end
            context = im_run("rbc_verbose", tmp; text = replace(text, command =>
                "method_of_moments(mom_method = irf_matching, mode_compute = 4, additional_optimizer_steps=[8 5], verbose, silent_optimizer, " *
                "mode_check, mode_check_number_of_points = 5, graph_format = pdf);"))
            r = D.method_of_moments_results(context)
            @test [s.optimizer for s in r.steps] == [4, 8, 5]
            @test all(s -> all(isfinite, s.std), r.steps)
            @test issorted([s.fval for s in r.steps]; rev = true)
            @test r.steps[end].std == r.std_at_mode
            mc = r.mode_check
            @test length(mc.grid) == 2 && all(length.(mc.log_posterior) .== length.(mc.grid))
            # without priors both curves are the likelihood, highest at the mode
            @test all(isequal.(mc.log_posterior, mc.log_likelihood_kernel))
            @test all(maximum(filter(!isnan, y)) <= -r.fval + 1e-8 for y in mc.log_posterior)
            @test "CheckPlots_1.pdf" in basename.(r.files)
            # mode_file: MATLAB's mode (its file has the names, the mode and the Hessian), no search
            D.MAT.matwrite(joinpath(tmp, "matlab_mode.mat"), Dict("xparam1" => reshape(fx["mode"], :, 1), "hh" => im_square(fx["hessian"]),
                                                                 "parameter_names" => reshape(["root_g_1", "root_g_2"], :, 1), "fval" => only(fx["fval"])))
            context = im_run("rbc_mode_file", tmp; text = replace(text, command =>
                "method_of_moments(mom_method = irf_matching, mode_compute = 0, mode_file = matlab_mode, nograph);"))
            r = D.method_of_moments_results(context)
            @test r.mode == fx["mode"]
            @test im_close([r.fval], fx["fval"])
            @test maximum(abs.(r.std_at_mode ./ fx["std"] .- 1)) <= 1e-5
            # the finite differences by one task or by several: the same search, bit for bit
            context = im_run("rbc_bayes", tmp)
            field = Dict{String, Any}("options" => Dict{String, Any}("mom.mom_method" => "IRF_MATCHING", "nograph" => true))
            r1, r4 = redirect_stdout(devnull) do
                D.method_of_moments!(context, field; ntasks = 1), D.method_of_moments!(context, field; ntasks = 4)
            end
            @test r1.mode == r4.mode && r1.fval == r4.fval && r1.hessian == r4.hessian
        end
    end

    @testset "inputs that MATLAB rejects or treats otherwise" begin
        matlab = im_behaviour()
        head = """
        var y c x; varexo e u; parameters rho a;
        rho = 0.9; a = 0.5;
        model; y = rho*y(-1)+e; c = a*y+0.3*c(-1)+u; x = 0.2*y+0*c^2; end;
        initval; y = 0; c = 0; x = 0; end;
        shocks; var e = 1; var u; stderr 2; end;
        varobs y c;
        xx = [0.3, 0.2];
        """
        estimated = "estimated_params; rho, 0.8, 0, 0.99; stderr u, 1.5, 0, 10; end;\n"
        irfs = "matched_irfs; var c; varexo e; periods 1:3; values 0.4; var y; varexo e; periods 1:3; values 0.9; var c; varexo u; periods 1; values 1.4; end;\n"
        command = "method_of_moments(mom_method = irf_matching, mode_compute = 0, cova_compute = 0, nograph);\n"
        option(s) = replace(command, "nograph" => "nograph, $s")
        mktempdir() do tmp
            run_text(e, i, c) = im_run("b", tmp; text = head * e * i * c)
            message(e, i, c) = try
                # (no context: the preprocessor's own error)
                run_text(e, i, c) isa D.Context ? "no error" : pp_last_error_message()
            catch err
                sprint(showerror, err)
            end
            # the same sentence as MATLAB's message
            squeeze(s) = replace(s, r"\s+" => " ")
            for (name, e, i, c) in (
                    ("lsqnonlin", estimated, irfs, replace(command, "mode_compute = 0" => "mode_compute = 13")),
                    ("no_matched_irfs", estimated, "", command),
                    ("not_observed", estimated, replace(irfs, "var c; varexo u" => "var x; varexo u"), command),
                    ("mixed_priors", replace(estimated, "stderr u, 1.5, 0, 10;" => "stderr u, 1.5, 0, 10, gamma_pdf, 1.5, 0.5;"), irfs, command),
                    ("not_initialized", replace(estimated, "rho, 0.8, 0, 0.99;" => "rho, , 0, 0.99;"), irfs, command),
                    ("outside_bounds", replace(estimated, "rho, 0.8, 0, 0.99;" => "rho, 0.995, 0, 0.99;"), irfs, command),
                    ("few_moments", estimated, "matched_irfs; var c; varexo e; periods 1; values 0.4; end;\n", command),
                    ("values_length", estimated, replace(irfs, "periods 1:3; values 0.4" => "periods 1:3; values (xx)"), command),
                    ("weights_length", estimated, replace(irfs, "periods 1:3; values 0.4" => "periods 1:3; values 0.4; weights (xx)"), command),
                    ("negative_weight", estimated, replace(irfs, "values 0.4" => "values 0.4; weights -2"), command),
                    ("zero_weight", estimated, replace(irfs, "values 0.4" => "values 0.4; weights 0"), command),
                    ("weight_horizon", estimated, irfs * "matched_irfs_weights; c(1), e, y(4), e, 0.1; end;\n", command),
                    ("bad_start", replace(estimated, "rho, 0.8, 0, 0.99;" => "rho, 1.2, 0, 2;"), irfs, command),
                    ("weight_not_observed", estimated, irfs * "matched_irfs_weights; c(1), e, x(1), e, 0.1; end;\n", command))
                @testset "$name" begin
                    @test startswith(matlab[name], "error: ")
                    @test occursin(squeeze(chopprefix_error(matlab[name])), squeeze(message(e, i, c)))
                end
            end
            # (the preprocessor of DynarePreprocessor_jll rejects this option itself: its JSON is given here)
            e = try D.mom_options(Dict{String, Any}("mom.mom_method" => "IRF_MATCHING", "hp_filter" => 1600)); nothing catch err; err end
            @test "error: " * e.msg == matlab["hp_filter"]
            # MATLAB runs these, with the same results
            for (name, i) in (("reference", irfs), ("duplicate_entries", irfs * "matched_irfs; var c; varexo e; periods 2; values 0.7; end;\n"),
                              ("weight_not_matched", irfs * "matched_irfs_weights; c(1), e, c(3), u, 0.1; end;\n"))
                @testset "$name" begin
                    m = match(r"^runs: data = \[(.*?)\]; W diagonal = \[(.*?)\]; Q = (\S+);", matlab[name])
                    @test m !== nothing
                    r = D.method_of_moments_results(run_text(estimated, i, command))
                    @test r.data.data == parse.(Float64, split(m[1]))
                    @test diag(r.data.W) == parse.(Float64, split(m[2]))
                    @test isdiag(r.data.W)
                    @test im_close([r.Q], [parse(Float64, m[3])])
                end
            end
            # the labels: MATLAB writes those of the block's order beside the values of the other order; Dynare.jl each value's own
            r = D.method_of_moments_results(run_text(estimated, irfs, command))
            @test occursin("labels = c e (1) 0.9", matlab["reference"])
            @test r.data.labels[1] == ("y", "e", 1) && r.data.data[1] == 0.9
            # a period given twice in a block: MATLAB means to reject it but keeps the last value
            twice = "matched_irfs; var c; varexo e; periods 1:3 2; values 0.4 0.7; var y; varexo e; periods 1:3; values 0.9; end;\n"
            @test startswith(matlab["duplicate_periods"], "runs: ")
            @test occursin("duplicate 'periods'", message(estimated, twice, command))
            # order 3 and the k-order solver: MATLAB stops
            @test startswith(matlab["order3"], "error: ") && occursin("order = 3 is not supported", message(estimated, irfs, option("order = 3, pruning")))
            @test startswith(matlab["order2_k_order_solver"], "error: ")
            @test occursin("k_order_solver", message(estimated, irfs, option("order = 2, k_order_solver")))
            # what Dynare.jl doesn't support, or what is for GMM and SMM only: an error with the option's name
            # (dirname is supported since the port of ../mom_analytic, which tests it with IRF matching)
            for o in ("burnin = 10", "penalized_estimator", "tex", "mh_recover", "load_mh_file", "mh_posterior_mode_estimation",
                      "posterior_sampling_method = 'slice'", "irf_matching_file = my_transformations", "qz_zero_threshold = 1e-7")
                @test occursin(first(split(o, r"\W")), message(estimated, irfs, option(o)))
            end
            for a in (1, 3, 6, 7, 10, 12, 102)
                @test occursin("mode_compute = $a", message(estimated, irfs, replace(command, "mode_compute = 0" => "mode_compute = $a")))
            end
            @test occursin("mode_compute = 13 (lsqnonlin", message(estimated, irfs, "method_of_moments(mom_method = GMM, datafile = 'x.csv');\nmatched_moments; y; end;\n"))
            # options without effect are accepted
            @test message(estimated, irfs, option("lyapunov = doubling, schur_vec_tol = 1e-10")) == "no error"
            # no priors: only for this command
            @test occursin("no prior distribution", message(estimated, irfs, ""))
            @test occursin("maximum likelihood", message(estimated, irfs, command * "estimation(datafile = 'x.csv', mode_compute = 0);\n"))
        end
    end
end
