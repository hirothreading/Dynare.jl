# Parity test: the newrat optimizer (mode_compute = 5) against MATLAB Dynare 7.2. Fixtures,
# tolerances and how to regenerate them: README.md here.
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const NEWRAT_DIR = @__DIR__

# the closed-form objective of toy_objective.m, with the same floating-point operations in the
# same order (no library functions, a sequential sum)
function newrat_toy_objective(x)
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

# records every evaluation, as the MATLAB fixtures do through penalty_objective_function
struct TracedObjective{F}
    f::F
    points::Vector{Vector{Float64}}
    values::Vector{Float64}
end
TracedObjective(f) = TracedObjective(f, Vector{Float64}[], Float64[])
function (t::TracedObjective)(x)
    out = t.f(x)
    push!(t.points, copy(x))
    push!(t.values, out[1])
    return out
end

function newrat_fixture()
    runs = ("toy", "fs2000_estimation", "fs2000_full_filter", "nkm_pkf", "nkm_ivf")
    fx = Dict(run => CSV.File(joinpath(NEWRAT_DIR, "fixtures_$run.csv"); comment = "#", stringtype = String,
                              types = Dict(:value => Float64)) for run in runs)
    return (run, q) -> [r.value for r in sort([r for r in fx[run] if r.quantity == q], by = r -> r.index)]
end

function newrat_trace(run, n)
    tr = CSV.File(joinpath(NEWRAT_DIR, "trace_$run.csv"); comment = "#")
    cols = propertynames(tr)[2:n+1]
    points = [[Float64(getproperty(r, c)) for c in cols] for r in tr]
    values = [Float64(r.fval) for r in tr]
    info1 = [Int(r.info1) for r in tr]
    return points, values, info1
end

# the objective in MATLAB's parameter order, and the parameter names in that order as the MATLAB
# traces spell them ("stderr e_a" for Dynare.jl's "Std(e_a)")
function newrat_matlab_order(context, observations, varobs)
    D = Dynare
    ep = context.work.estimated_parameters
    perm = D.matlab_parameter_order(ep)
    iperm = invperm(perm)
    f = D.newrat_objective(context, observations, varobs)
    names = [startswith(n, "Std(") ? "stderr " * n[5:end-1] : n for n in D.get_parameter_names(ep)]
    return (x -> f(x[iperm])), perm, names[perm]
end

trace_names(run) = [String(c) for c in propertynames(CSV.File(joinpath(NEWRAT_DIR, "trace_$run.csv"); comment = "#", limit = 1))[2:end-3]]

# first evaluation where the sequences part (relative difference of the points above `rtol`)
function first_divergence(points_j, points_m, rtol)
    for k in 1:min(length(points_j), length(points_m))
        d = maximum(abs.(points_j[k] .- points_m[k]) ./ max.(1, abs.(points_m[k])))
        d > rtol && return k
    end
    return length(points_j) == length(points_m) ? 0 : min(length(points_j), length(points_m)) + 1
end

@testset "newrat parity (MATLAB Dynare 7.2)" begin
    D = Dynare
    fixture = newrat_fixture()

    @testset "closed-form objective" begin
        x0 = fixture("toy", "x0")
        bounds = hcat(fixture("toy", "lb"), fixture("toy", "ub"))
        opts = D.NewratOptions()
        hess_info = D.NewratHessInfo(opts.gstep, opts.tolerance_f, NaN, fill(opts.gradient_epsilon, 3), false)
        fval0, _, _ = D.newrat_penalty_objective(newrat_toy_objective, x0, 1e8)
        dum, gg, htol1, igg, hhg, h1, _ = D.mr_hessian(x0, newrat_toy_objective, fval0, 0, 1e-5, hess_info, bounds)
        @test maximum(abs.(dum .- fixture("toy", "mr_hessian_hessian"))) <= 1e-10
        @test maximum(abs.(gg .- fixture("toy", "mr_hessian_gg"))) <= 1e-10
        @test maximum(abs.(htol1 .- fixture("toy", "mr_hessian_htol"))) <= 1e-10
        @test maximum(abs.(vec(igg) .- fixture("toy", "mr_hessian_igg"))) <= 1e-10
        @test maximum(abs.(vec(hhg) .- fixture("toy", "mr_hessian_hhg"))) <= 1e-10
        @test maximum(abs.(h1 .- fixture("toy", "mr_hessian_h1"))) <= 1e-10
        fc1, xc1, _, rc1 = D.csminit1(newrat_toy_objective, x0, fval0, fval0, gg, false, igg, false)
        @test abs(fc1 - only(fixture("toy", "csminit1_fhat"))) <= 1e-10
        @test maximum(abs.(xc1 .- fixture("toy", "csminit1_xhat"))) <= 1e-10
        @test rc1 == only(fixture("toy", "csminit1_retcode"))
        fg, xg, ig, _ = D.mr_gstep(h1, x0, bounds, newrat_toy_objective, fval0, htol1, opts.gradient_epsilon, false)
        @test abs(fg - only(fixture("toy", "mr_gstep_f"))) <= 1e-10
        @test maximum(abs.(xg .- fixture("toy", "mr_gstep_x"))) <= 1e-10
        @test ig == fixture("toy", "mr_gstep_ig")
        # The full run, replayed: Julia's newrat gets MATLAB's recorded value and per-period vector
        # for each point it asks for, so the two sides compute on identical inputs and any
        # difference is a difference in newrat's logic. It must ask for MATLAB's points, in order.
        points, values, info1 = newrat_trace("toy", 3)
        dl = CSV.File(joinpath(NEWRAT_DIR, "trace_toy_dlik.csv"); comment = "#")
        dliks = [[Float64(getproperty(r, c)) for c in propertynames(dl)[2:end]] for r in dl]
        requested = Vector{Vector{Float64}}()
        replay = function (x)
            push!(requested, copy(x))
            k = length(requested)
            k <= length(points) || return NaN, 0, 0.0, Float64[]
            return values[k], info1[k], 0.0, dliks[k]
        end
        res = D.newrat(replay, x0, bounds, opts)
        @test length(requested) == length(points)
        n = min(length(requested), length(points))
        @test maximum(maximum(abs.(requested[k] .- points[k])) for k in 1:n) <= 1e-10
        @test maximum(abs.(res.x .- fixture("toy", "x"))) <= 1e-10
        @test abs(res.fval - only(fixture("toy", "fval"))) <= 1e-10
        @test res.iterations == only(fixture("toy", "iterations"))
        @test res.fcount == only(fixture("toy", "fcount"))
        @test res.exitflag == only(fixture("toy", "exitflag"))

        # The full run with Julia's own evaluation of the objective. Broken, as measured
        # (README.md): MATLAB's and Julia's values of the same formula differ in the last bits
        # (about 2e-14), and newrat's second differences with steps of 1.65e-7 turn that into
        # different steps from evaluation 38 on; the end points differ by 4.2e-5.
        traced = TracedObjective(newrat_toy_objective)
        res = D.newrat(traced, x0, bounds, opts)
        @test_broken first_divergence(traced.points, points, 1e-10) == 0
        @test_broken maximum(abs.(res.x .- fixture("toy", "x"))) <= 1e-10
    end

    @testset "fs2000_rho005" begin
        dir = joinpath(NEWRAT_DIR, "..", "fs2000_likelihood")
        # the estimation command runs newrat (mode_compute = 5, the default) from the prior mean
        context = cd(() -> dynare(joinpath(dir, "fs2000_rho005.mod"), "stoponerror"), dir)
        ep = context.work.estimated_parameters
        varobs = context.work.observed_variables
        observations = D.get_transposed_data!(context, joinpath(dir, "fs2000_data.csv"), D.EstimationOptions().data,
                                              varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 192)
        sd = fixture("fs2000_estimation", "mode_std")
        x0 = fixture("fs2000_full_filter", "x0")
        f, perm, names = newrat_matlab_order(context, observations, varobs)
        @test names == trace_names("fs2000_full_filter")
        bounds = hcat(fixture("fs2000_full_filter", "lb"), fixture("fs2000_full_filter", "ub"))
        @test D.mean.(ep.prior)[perm] ≈ x0 atol = 1e-12
        @test hcat(ep.lower_bound, ep.upper_bound)[perm, :] == bounds
        # MATLAB's run_newrat('fs2000_full_filter', ...) follows options_.riccati_tol = -1 in
        # make_fixtures.m (the full Kalman filter in every period): the same here, for this search only
        default_options = context.work.likelihood
        @test default_options.riccati_tol == 1e-6   # the estimation command's, MATLAB's default
        D.set_riccati_tol!(context, -1)
        traced = TracedObjective(f)
        res = D.newrat(traced, x0, bounds)
        context.work.likelihood = default_options
        # against MATLAB's run with the full filter (riccati_tol = -1).
        # Broken, as measured (README.md): the objectives differ by about 1e-11; with steps down to
        # 3.6e-8, newrat's finite differences turn that into a different first step (evaluation
        # 30, right after the first Hessian), and its stopping rule (improvement below 1e-5) then
        # ends the two searches at points whose objectives differ by 9.8e-6.
        points, _, _ = newrat_trace("fs2000_full_filter", length(x0))
        k = first_divergence(traced.points, points, 1e-8)
        distance = (res.x .- fixture("fs2000_full_filter", "x")) ./ sd
        @info @sprintf("newrat on fs2000_rho005: %d evaluations (MATLAB %d); first evaluation where the points differ by more than 1e-8 relative: %d; minus log posterior %.9f (MATLAB %.9f); end points differ by %s posterior sd",
                       length(traced.points), length(points), k, res.fval, only(fixture("fs2000_full_filter", "fval")),
                       join([@sprintf("%.4f", d) for d in distance], ", "))
        # The end point depends on the platform's rounding (README.md): on x86_64 (Mac Pro, Julia
        # 1.13) newrat ends within 0.003 sd of MATLAB's despite the early divergence; on aarch64
        # (Mac mini) it ends farther away, as measured, with --check-bounds=yes (what Pkg.test passes up to
        # Julia 1.12; the option changes the rounding) and within 0.01 sd without it (Julia 1.12)
        if Sys.ARCH == :x86_64 || Base.JLOptions().check_bounds != 1
            @test all(abs.(distance) .<= 0.01)
        else
            @test_broken all(abs.(distance) .<= 0.01)
        end
        @test_broken abs(res.fval - only(fixture("fs2000_full_filter", "fval"))) <= 1e-6
        @test_broken k == 0
        # the estimation command (same search) against MATLAB's estimation (default riccati_tol)
        mode = context.results.model_results[1].estimation.posterior_mode[perm]
        @test all(abs.(mode .- fixture("fs2000_estimation", "x")) .<= 0.01 .* sd)
    end

    @testset "NKM with the OccBin IVF (replay of a prefix)" begin
        # The IVF objective returns no per-period contributions (MATLAB: DLIK = []), so newrat's
        # mr_hessian uses no outer-product Hessian: a branch the other runs don't reach. MATLAB's
        # run (newrat.maxiter = 20) stops by itself after 13 iterations.
        src = joinpath(NEWRAT_DIR, "..", "occbin_nkm")
        mktempdir() do dir
            for file in ("NKM_common.inc", "nkm_data.csv", "nkm_ivf.mod")
                cp(joinpath(src, file), joinpath(dir, file))
            end
            context = cd(() -> dynare(joinpath(dir, "nkm_ivf.mod"), "stoponerror"), dir)   # mode_compute = 0
            ep = context.work.estimated_parameters
            varobs = context.work.observed_variables
            observations = D.get_transposed_data!(context, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data,
                                                  varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
            x0 = fixture("nkm_ivf", "x0")
            bounds = hcat(fixture("nkm_ivf", "lb"), fixture("nkm_ivf", "ub"))
            f, perm, names = newrat_matlab_order(context, observations, varobs)
            @test names == trace_names("nkm_ivf")
            @test hcat(ep.lower_bound, ep.upper_bound)[perm, :] == bounds
            tr = CSV.File(joinpath(NEWRAT_DIR, "trace_nkm_ivf.csv"); comment = "#")
            cols = propertynames(tr)[2:length(x0)+1]
            points = [[Float64(getproperty(r, c)) for c in cols] for r in tr]
            values = [Float64(r.fval) for r in tr]
            info1 = [Int(r.info1) for r in tr]
            info4 = [Float64(r.info4) for r in tr]
            # Dynare.jl's objective at MATLAB's points: value, error code and penalty (MATLAB's trace
            # holds the penalized value where the code isn't 0)
            out = [f(p) for p in points]
            finite = info1 .== 0
            @test isfinite.(first.(out)) == finite
            gap = maximum(abs.(first.(out)[finite] .- values[finite]))
            @test gap <= 1e-6
            @test [o[2] for o in out] == info1
            @test maximum(abs.([o[3] for o in out] .- info4)) <= 1e-10
            @test all(isempty(o[4]) for o in out)
            # replay: Julia's newrat gets MATLAB's values and must ask for MATLAB's points
            requested = Vector{Vector{Float64}}()
            replay = function (x)
                push!(requested, copy(x))
                k = length(requested)
                k <= length(points) || return NaN, 0, 0.0, Float64[]
                return values[k], info1[k], info4[k], Float64[]
            end
            opts = D.NewratOptions(maxiter = Int(only(fixture("nkm_ivf", "maxiter"))))
            res = D.newrat(replay, x0, bounds, opts)
            @test length(requested) == length(points)
            n = min(length(requested), length(points))
            point_gap = maximum(maximum(abs.(requested[k] .- points[k]) ./ max.(1, abs.(points[k]))) for k in 1:n)
            # Broken, as measured (README.md): the requested points agree within 1.7e-16 for the
            # first two iterations, then drift by roundoff in the BFGS updates of the inverse
            # Hessian (from evaluation 418 on) up to 3.7e-8; the number of evaluations, the
            # iterations, the exit flag and the end value are exactly MATLAB's (tested below)
            @test_broken point_gap <= 1e-10
            @test maximum(abs.(res.x .- fixture("nkm_ivf", "x")) ./ max.(1, abs.(fixture("nkm_ivf", "x")))) <= 1e-10
            @test res.fval == only(fixture("nkm_ivf", "fval"))
            @test res.iterations == only(fixture("nkm_ivf", "iterations"))
            @test res.fcount == only(fixture("nkm_ivf", "fcount"))
            @test res.exitflag == only(fixture("nkm_ivf", "exitflag"))
            @info @sprintf("newrat on NKM with the IVF (replay, %d iterations): %d of %d evaluations requested, points within %.1e; Dynare.jl's objective at MATLAB's points within %.1e",
                           res.iterations, length(requested), length(points), point_gap, gap)
        end
    end

    @testset "NKM with the OccBin IVF, newrat restarted: the diagonal-Hessian step without a Hessian" begin
        # PYDYNARE_TRIAGE.md #21b (README.md). Without per-period contributions newrat has a Hessian
        # for its diagonal-Hessian step (taken when an iteration improves by less than ftol) only after
        # an iteration that improved (the inverse of its BFGS matrix). MATLAB's restart 1 (from the end
        # of the recorded run) improves, then takes that step and stops normally; its restart 2 (from
        # the end of restart 1) does not improve in its first iteration and stops in csminit1 (an empty
        # H0) after 244 evaluations. Replays: Julia's newrat gets MATLAB's values.
        fr(run) = CSV.File(joinpath(NEWRAT_DIR, "fixtures_$run.csv"); comment = "#", stringtype = String,
                           types = Dict(:value => Float64))
        fx(run, q) = [r.value for r in sort([r for r in fr(run) if r.quantity == q], by = r -> r.index)]
        function replay_run(run, nx, x0, bounds)
            points, values, info1 = newrat_trace(run, nx)
            info4 = [Float64(r.info4) for r in CSV.File(joinpath(NEWRAT_DIR, "trace_$run.csv"); comment = "#")]
            requested = Vector{Vector{Float64}}()
            replay = function (x)
                push!(requested, copy(x))
                k = length(requested)
                k <= length(points) || return NaN, 0, 0.0, Float64[]
                return values[k], info1[k], info4[k], Float64[]
            end
            res = nothing
            msg = nothing
            try
                res = D.newrat(replay, x0, bounds, D.NewratOptions())
            catch e
                msg = sprint(showerror, e)
            end
            n = min(length(requested), length(points))
            gap = n == 0 ? Inf : maximum(maximum(abs.(requested[k] .- points[k]) ./ max.(1, abs.(points[k]))) for k in 1:n)
            return res, msg, requested, points, gap
        end
        bounds = hcat(fx("nkm_ivf_restart1", "lb"), fx("nkm_ivf_restart1", "ub"))
        # restart 1: MATLAB's run ends normally (exit flag 1) after taking the diagonal-Hessian step
        x0 = fx("nkm_ivf_restart1", "x0")
        res, msg, requested, points, gap = replay_run("nkm_ivf_restart1", length(x0), x0, bounds)
        n1 = length(requested)
        @test msg === nothing
        @test length(requested) == length(points)
        @test gap <= 1e-10
        if res !== nothing
            @test maximum(abs.(res.x .- fx("nkm_ivf_restart1", "x")) ./ max.(1, abs.(fx("nkm_ivf_restart1", "x")))) <= 1e-10
            @test res.fval == only(fx("nkm_ivf_restart1", "fval"))
            @test res.iterations == only(fx("nkm_ivf_restart1", "iterations"))
            @test res.fcount == only(fx("nkm_ivf_restart1", "fcount"))
            @test res.exitflag == only(fx("nkm_ivf_restart1", "exitflag"))
        end
        # restart 2: MATLAB stops (fixtures_nkm_ivf_restart_errors.csv); Dynare.jl stops at the same
        # evaluation with a clear message (it failed with a MethodError on diag(nothing))
        x0 = fx("nkm_ivf_restart2", "x0")
        res, msg, requested, points, gap = replay_run("nkm_ivf_restart2", length(x0), x0, bounds)
        errs = CSV.File(joinpath(NEWRAT_DIR, "fixtures_nkm_ivf_restart_errors.csv"); comment = "#", stringtype = String)
        @test all(r.status == "error" && occursin("csminit1:80", r.message) for r in errs)
        @test msg !== nothing && occursin("diagonal-Hessian step", msg) && occursin("MATLAB Dynare 7.2 stops here too", msg)
        @test length(requested) == length(points) == Int(only(fx("nkm_ivf_restart2", "fcount_before_error")))
        @test gap <= 1e-10
        @info @sprintf("newrat restarted on NKM with the IVF (replay): restart 1 %d evaluations; restart 2 stops after %d evaluations (MATLAB %d), points within %.1e",
                       n1, length(requested), length(points), gap)
    end

    @testset "NKM with the OccBin PKF" begin
        src = joinpath(NEWRAT_DIR, "..", "occbin_nkm")
        mktempdir() do dir
            for file in ("NKM_common.inc", "nkm_data.csv", "nkm_pkf.mod")
                cp(joinpath(src, file), joinpath(dir, file))
            end
            context = cd(() -> dynare(joinpath(dir, "nkm_pkf.mod"), "stoponerror"), dir)   # mode_compute = 0
            ep = context.work.estimated_parameters
            varobs = context.work.observed_variables
            observations = D.get_transposed_data!(context, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data,
                                                  varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
            x0 = fixture("nkm_pkf", "x0")
            bounds = hcat(fixture("nkm_pkf", "lb"), fixture("nkm_pkf", "ub"))
            f, perm, names = newrat_matlab_order(context, observations, varobs)
            @test names == trace_names("nkm_pkf")
            @test hcat(ep.lower_bound, ep.upper_bound)[perm, :] == bounds
            # Blanchard-Kahn failures: MATLAB's code and penalty info(2) at the points of MATLAB's
            # trace where it got one (code 4, indeterminacy)
            tr = CSV.File(joinpath(NEWRAT_DIR, "trace_nkm_pkf.csv"); comment = "#")
            cols = propertynames(tr)[2:length(x0)+1]
            bk = [r for r in tr if r.info1 in (3, 4)]
            @test !isempty(bk)
            for r in bk
                _, code, info4, _ = f([Float64(getproperty(r, c)) for c in cols])
                @test code == r.info1
                @test abs(info4 - r.info4) <= 1e-8
            end
            traced = TracedObjective(f)
            res = D.newrat(traced, x0, bounds)
            points, _, _ = newrat_trace("nkm_pkf", length(x0))
            prior_sd = D.std.(ep.prior)[perm]
            distance = (res.x .- fixture("nkm_pkf", "x")) ./ prior_sd
            @info @sprintf("newrat on NKM: %d evaluations (MATLAB %d), first evaluation where the points differ by more than 1e-8 relative: %d; log posterior %.6f (MATLAB %.6f); end points differ by %s prior sd",
                           length(traced.points), length(points), first_divergence(traced.points, points, 1e-8),
                           -res.fval, -only(fixture("nkm_pkf", "fval")),
                           join([@sprintf("%.3f", d) for d in distance], ", "))
            # Broken, as measured (README.md): the sequences part at evaluation 30, as for fs2000, and
            # on this kinked objective the two searches stop at different points: Dynare.jl's log
            # posterior is 2.6 higher (MATLAB confirms the objective at Dynare.jl's end point within
            # 1e-6: point julia_newrat_end in ../occbin_nkm/test_occbin_estimation.jl).
            @test_broken abs(res.fval - only(fixture("nkm_pkf", "fval"))) <= 1e-3
            @test_broken all(abs.(distance) .<= 0.01)
        end
    end
end
