# Parity test: the csminwel optimizer (mode_compute = 4) and the optim option of newrat against
# MATLAB Dynare 7.2. Fixtures and how they were made: README.md here (make_fixtures.m).
#
# As for newrat (../newrat/README.md), a free run can't agree with MATLAB's evaluation by
# evaluation when the objective is computed on both sides (finite differences amplify last-bit
# differences): the replays test the logic (Julia's optimizer gets MATLAB's recorded value for
# every point it asks for, and must ask for MATLAB's points in order and end where MATLAB ends);
# the free runs are measured and reported.
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const CSMINWEL_DIR = @__DIR__

# the closed-form objective of ../newrat/toy_objective.m (same operations in the same order)
function csminwel_toy_objective(x)
    n = 20
    lik = zeros(n)
    total = 0.0
    for t in 1:n
        y = mod(t, 7) / 8 - 0.375
        c = mod(t, 5) / 4
        g = x[1] + x[2] * x[2] * c + x[3] * x[1] * t / 16
        d = y - g
        lik[t] = 0.5 * (d * d)
        total = total + lik[t]
    end
    lnprior = -0.5 * (x[1] * x[1] + x[2] * x[2] + x[3] * x[3]) / 100
    return total - lnprior, 0, 0.0, vcat(-lnprior, lik)
end

const CSMINWEL_FX = CSV.File(joinpath(CSMINWEL_DIR, "fixtures.csv"); comment = "#", stringtype = String,
                             types = Dict(:value => Float64))
csminwel_fixture(run, q) = [r.value for r in sort([r for r in CSMINWEL_FX if r.run == run && r.quantity == q], by = r -> r.index)]

function csminwel_trace(run, n)
    tr = CSV.File(joinpath(CSMINWEL_DIR, "trace_$run.csv"); comment = "#")
    cols = propertynames(tr)[2:n+1]
    points = [[Float64(getproperty(r, c)) for c in cols] for r in tr]
    return points, [Float64(r.fval) for r in tr], [Int(r.info1) for r in tr], [Float64(r.info4) for r in tr]
end
csminwel_trace_names(run) =
    [String(c) for c in propertynames(CSV.File(joinpath(CSMINWEL_DIR, "trace_$run.csv"); comment = "#", limit = 1))[2:end-3]]

# an objective that answers with MATLAB's recorded evaluations, and the points asked for
function csminwel_replay(run, n; dlik = nothing)
    points, values, info1, info4 = csminwel_trace(run, n)
    requested = Vector{Vector{Float64}}()
    f = function (x)
        push!(requested, copy(x))
        k = length(requested)
        k <= length(points) || return NaN, 0, 0.0, Float64[]
        return values[k], info1[k], info4[k], dlik === nothing ? Float64[] : dlik[k]
    end
    return f, requested, points
end

function csminwel_first_divergence(points_j, points_m, rtol)
    for k in 1:min(length(points_j), length(points_m))
        d = maximum(abs.(points_j[k] .- points_m[k]) ./ max.(1, abs.(points_m[k])))
        d > rtol && return k
    end
    return length(points_j) == length(points_m) ? 0 : min(length(points_j), length(points_m)) + 1
end

struct CsminwelTraced{F}
    f::F
    points::Vector{Vector{Float64}}
end
CsminwelTraced(f) = CsminwelTraced(f, Vector{Float64}[])
function (t::CsminwelTraced)(x)
    push!(t.points, copy(x))
    return t.f(x)
end

maxdiff(a, b) = maximum(abs.(a .- b))

@testset "csminwel and optim parity (MATLAB Dynare 7.2)" begin
    D = Dynare
    fx = csminwel_fixture

    @testset "MATLAB's random numbers (rng(0, 'twister'))" begin
        @test D.matlab_rand(D.MatlabTwister(0), 400) == fx("rand", "twister_seed0")
    end

    @testset "closed-form objective" begin
        x0 = fx("toy", "x0")
        f0, _, _ = D.newrat_penalty_objective(csminwel_toy_objective, x0, 1e8)
        g, badg = D.numgrad2(csminwel_toy_objective, f0, x0, 1e8, 1e-6)
        @test maxdiff(g, fx("toy", "numgrad2_g")) <= 1e-10
        @test badg == (only(fx("toy", "numgrad2_badg")) != 0)
        # the default run and the runs with MaxIter = 2 and TolFun = 1e-2, the options read from
        # optim strings as the preprocessor writes them
        for (run, optim) in (("toy", ""), ("toy_maxiter2", "''MaxIter'',2"), ("toy_tolfun", "''TolFun'',1e-2"))
            options = D.csminwel_options_from_optim(optim, 3)
            @test (options.crit, options.nit) == (only(fx(run, "crit")), only(fx(run, "nit")))
            f, requested, points = csminwel_replay(run, 3)
            res = D.csminwel1(f, x0, options)
            @test length(requested) == length(points)
            n = min(length(requested), length(points))
            @test maximum(maxdiff(requested[k], points[k]) for k in 1:n) <= 1e-10
            @test maxdiff(res.x, fx(run, "x")) <= 1e-10
            @test abs(res.fval - only(fx(run, "fval"))) <= 1e-10
            @test maxdiff(vec(res.H), fx(run, "H")) <= 1e-10
            @test (res.iterations, res.fcount, res.retcode) ==
                  (only(fx(run, "iterations")), only(fx(run, "fcount")), only(fx(run, "retcode")))
            # Julia's own evaluation of the objective
            traced = CsminwelTraced(csminwel_toy_objective)
            free = D.csminwel1(traced, x0, options)
            k = csminwel_first_divergence(traced.points, points, 1e-10)
            @printf("  csminwel %-14s replay: %d evaluations as MATLAB; free run: first divergence %d, end point gap %.1e\n",
                    run, length(requested), k, maxdiff(free.x, fx(run, "x")))
            if run == "toy"
                # Broken, as measured (2026-12-20, Apple M4): MATLAB's and Julia's values of the
                # same formula differ in the last bits (about 2e-14, ../newrat/README.md), and
                # numgrad2's differences with a step of 1e-6 turn that into a different step from
                # evaluation 35 on; the end points differ by 7.1e-9. The two shorter runs end
                # before that point.
                @test_broken k == 0
                # On x86_64 (2013 Mac Pro, Julia 1.13, 2026-12-20) the path also leaves MATLAB's
                # but the end point is within 1e-10 of it; on aarch64 it is 7.1e-9 away.
                if Sys.ARCH == :x86_64
                    @test maxdiff(free.x, fx(run, "x")) <= 1e-10
                else
                    @test_broken maxdiff(free.x, fx(run, "x")) <= 1e-10
                end
            else
                @test k == 0
                @test maxdiff(free.x, fx(run, "x")) <= 1e-10
            end
        end
    end

    @testset "newrat with the optim keys MaxIter and TolFun (closed form, replay)" begin
        x0 = fx("newrat_toy_maxiter2", "x0")
        bounds = hcat(fx("newrat_toy_maxiter2", "lb"), fx("newrat_toy_maxiter2", "ub"))
        for (run, optim) in (("newrat_toy_maxiter2", "''MaxIter'',2"), ("newrat_toy_tolfun", "''TolFun'',1e-1"))
            options = D.newrat_options_from_optim(optim)
            @test (options.tolerance_f, options.maxiter) == (only(fx(run, "crit")), only(fx(run, "nit")))
            dl = CSV.File(joinpath(CSMINWEL_DIR, "trace_$(run)_dlik.csv"); comment = "#")
            dliks = [[Float64(getproperty(r, c)) for c in propertynames(dl)[2:end]] for r in dl]
            f, requested, points = csminwel_replay(run, 3; dlik = dliks)
            res = D.newrat(f, x0, bounds, options)
            @test length(requested) == length(points)
            n = min(length(requested), length(points))
            @test maximum(maxdiff(requested[k], points[k]) for k in 1:n) <= 1e-10
            @test maxdiff(res.x, fx(run, "x")) <= 1e-10
            @test (res.iterations, res.fcount, res.exitflag) ==
                  (only(fx(run, "iterations")), only(fx(run, "fcount")), only(fx(run, "exitflag")))
        end
        # the other keys: TolGstep is newrat's tolerance.gstep; unsupported values raise errors
        @test D.newrat_options_from_optim("''TolGstep'',1e-4,''verbosity'',0").gstep_tolerance == 1e-4
        for optim in ("''Hessian'',0", "''robust'',true", "''SaveFiles'',1", "''TolGstepRel'',1e-5")
            @test_throws ErrorException D.newrat_options_from_optim(optim)
        end
        @test_logs (:warn, r"Unknown option") D.newrat_options_from_optim("''NoSuchKey'',1")
        @test D.csminwel_options_from_optim("''InitialInverseHessian'',''eye(3)*1e-3''", 3).H0 == 1e-3 * Matrix(I, 3, 3)
        for optim in ("''NumgradAlgorithm'',3", "''SaveFiles'',1", "''InitialInverseHessian'',''diag([1 2 3])''")
            @test_throws ErrorException D.csminwel_options_from_optim(optim, 3)
        end
    end

    # a model's posterior objective in MATLAB's parameter order (as newrat's test)
    function matlab_order_objective(context, observations, varobs)
        ep = context.work.estimated_parameters
        perm = D.matlab_parameter_order(ep)
        iperm = invperm(perm)
        f = D.newrat_objective(context, observations, varobs)
        names = D.matlab_parameter_name.(D.get_parameter_names(ep))
        return (x -> f(x[iperm])), perm, names[perm]
    end

    function model_runs(run, context, observations, varobs)
        f, perm, names = matlab_order_objective(context, observations, varobs)
        @test names == csminwel_trace_names(run)
        x0 = fx(run, "x0")
        # replay
        fr, requested, points = csminwel_replay(run, length(x0))
        res = D.csminwel1(fr, x0, D.CsminwelOptions())
        @test length(requested) == length(points)
        n = min(length(requested), length(points))
        @test maximum(maxdiff(requested[k], points[k]) for k in 1:n) <= 1e-10
        @test maxdiff(res.x, fx(run, "x")) <= 1e-10
        @test (res.iterations, res.fcount, res.retcode) ==
              (only(fx(run, "iterations")), only(fx(run, "fcount")), only(fx(run, "retcode")))
        # free run, measured
        traced = CsminwelTraced(f)
        free = D.csminwel1(traced, x0, D.CsminwelOptions())
        k = csminwel_first_divergence(traced.points, points, 1e-8)
        @printf("  csminwel %-8s replay: %d evaluations as MATLAB. Free run: %d iterations, %d evaluations (MATLAB %d, %d), %s; first divergence (1e-8 relative) at evaluation %d; minus log posterior %.10f (MATLAB %.10f); largest relative gap of the end point %.1e\n",
                run, length(requested), free.iterations, free.fcount, only(fx(run, "iterations")), only(fx(run, "fcount")),
                free.message, k, free.fval, only(fx(run, "fval")),
                maximum(abs.(free.x .- fx(run, "x")) ./ max.(1, abs.(fx(run, "x")))))
        return free, perm
    end

    @testset "fs2000_rho005 (full Kalman filter), from the prior mean" begin
        mktempdir() do tmp
            src = joinpath(CSMINWEL_DIR, "..", "fs2000_likelihood")
            cp(joinpath(src, "fs2000_data.csv"), joinpath(tmp, "fs2000_data.csv"))
            # make_fixtures.m runs csminwel with options_.riccati_tol = -1 (the full Kalman filter in
            # every period): the same line before the estimation command here, so that the command's
            # search and the direct runs below use the full filter too
            text = replace(read(joinpath(src, "fs2000_rho005.mod"), String), "estimation(" => "options_.riccati_tol = -1;\nestimation(")
            write(joinpath(tmp, "fs2000_csminwel.mod"), replace(text, "mh_replic=0," => "mh_replic=0, mode_compute=4,"))
            write(joinpath(tmp, "fs2000_csminwel_maxiter.mod"),
                  replace(text, "mh_replic=0," => "mh_replic=0, mode_compute=4, optim=('MaxIter',2),"))
            # the estimation command runs csminwel from the prior mean
            context = cd(() -> dynare(joinpath(tmp, "fs2000_csminwel.mod"), "stoponerror"), tmp)
            varobs = context.work.observed_variables
            observations = D.get_transposed_data!(context, joinpath(tmp, "fs2000_data.csv"), D.EstimationOptions().data,
                                                  varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 192)
            mode = copy(context.results.model_results[1].estimation.posterior_mode)
            free, perm = model_runs("fs2000", context, observations, varobs)
            # the estimation command runs csminwel from its initial values (the prior mean, as
            # Dynare.jl computes it: MATLAB's x0 can differ in the last bits)
            f, _, _ = matlab_order_objective(context, observations, varobs)
            xinit = Float64.(collect(D.get_initial_value_or_mean(context = context)))[perm]
            @test maxdiff(xinit, fx("fs2000", "x0")) <= 1e-12
            @test mode[perm] == D.csminwel1(f, xinit, D.CsminwelOptions()).x
            @test isfinite(context.results.model_results[1].estimation.marginal_density["LaplaceApproximation"])
            # optim = ('MaxIter', 2): csminwel stops after its third iteration (itct > nit), as MATLAB
            c2 = cd(() -> dynare(joinpath(tmp, "fs2000_csminwel_maxiter.mod"), "stoponerror"), tmp)
            f, _, _ = matlab_order_objective(c2, observations, varobs)
            r2 = D.csminwel1(f, xinit, D.CsminwelOptions(nit = 2))
            @test r2.iterations == 3 && r2.retcode == 8
            @test c2.results.model_results[1].estimation.posterior_mode[perm] == r2.x
        end
    end

    @testset "Smets and Wouters (2007), default set-up, from the initial values" begin
        mktempdir() do tmp
            src = joinpath(CSMINWEL_DIR, "..", "sw2007")
            for f in ("sw2007_common.inc", "sw2007_default.mod", "usmodel_data.csv", "usmodel_mode.mat")
                cp(joinpath(src, f), joinpath(tmp, f))
            end
            context = cd(() -> dynare(joinpath(tmp, "sw2007_default.mod"), "stoponerror"), tmp)   # mode_compute = 0
            # make_fixtures.m runs csminwel with options_.riccati_tol = -1: the same here
            D.set_riccati_tol!(context, -1)
            varobs = context.work.observed_variables
            observations = D.get_transposed_data!(context, joinpath(tmp, "usmodel_data.csv"), D.EstimationOptions().data,
                                                  varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 230)
            free, _ = model_runs("sw2007", context, observations, varobs)
            # MATLAB's estimation command (fixtures_mode.csv, default riccati_tol) ended at the same value
            fm = CSV.File(joinpath(src, "fixtures_mode.csv"); comment = "#", stringtype = String)
            @test only(fx("sw2007", "fval")) == -only(r.value for r in fm if r.mode_compute == 4 && r.quantity == "logpost")
        end
    end
end
