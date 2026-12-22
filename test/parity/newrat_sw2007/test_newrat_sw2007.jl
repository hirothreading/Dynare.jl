# Parity test: newrat (mode_compute = 5) on Smets and Wouters (2007) against MATLAB Dynare 7.2.
# Fixtures, tolerances and how to regenerate them: README.md here. The free newrat end point on this
# model is a path accident (two local modes; PORTING_STATUS.md, "newrat on Smets and Wouters"), so
# it is not compared; instead:
#   1. objective parity on a thinned trace of MATLAB's full search;
#   2. a replay of MATLAB's first iterations: Dynare.jl's newrat gets MATLAB's values (and, inside
#      mr_hessian, MATLAB's per-period vectors) and must ask for MATLAB's points, in order;
#   3. a restart at MATLAB's end point, and the Hessian (hessian.m) and Laplace approximation there.
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const NRSW_DIR = @__DIR__

function nrsw_fixture()
    fx = CSV.File(joinpath(NRSW_DIR, "fixtures.csv"); comment = "#", stringtype = String, types = Dict(:value => Float64))
    return (run, q) -> [r.value for r in sort([r for r in fx if r.run == run && r.quantity == q], by = r -> r.index)]
end

# a trace file: evaluation numbers, points, values, error codes and penalties
function nrsw_trace(name, n)
    tr = CSV.File(joinpath(NRSW_DIR, "$name.csv"); comment = "#")
    cols = propertynames(tr)[2:n+1]
    return ([Int(r.eval) for r in tr], [[Float64(getproperty(r, c)) for c in cols] for r in tr],
            [Float64(r.fval) for r in tr], [Int(r.info1) for r in tr], [Float64(r.info4) for r in tr])
end

# the per-period vectors of the replay's mr_hessian evaluations (float64, little endian, one column
# [evaluation; DLIK] per evaluation, NaN-padded)
function nrsw_dlik(rows, cols)
    raw = Vector{Float64}(undef, rows * cols)
    read!(joinpath(NRSW_DIR, "replay_dlik.f64"), raw)
    M = reshape(ltoh.(raw), rows, cols)
    return Dict(Int(M[1, k]) => M[2:end, k] for k in 1:cols)
end

# largest Hessian difference relative to the scale of the entry, as ../hessian
nrsw_hessian_gap(H, Hm) = (s = sqrt.(abs.(diag(Hm))); maximum(abs.(H .- Hm) ./ (s * s')))

@testset "newrat on Smets and Wouters (2007) (MATLAB Dynare 7.2)" begin
    D = Dynare
    fixture = nrsw_fixture()
    mktempdir() do tmp
        for f in ("sw2007_common.inc", "sw2007_default.mod", "usmodel_data.csv")
            cp(joinpath(NRSW_DIR, "..", "sw2007", f), joinpath(tmp, f))
        end
        modfile = joinpath(tmp, "sw2007_default.mod")
        # this test runs its own searches: the model without its estimation command
        write(modfile, replace(read(modfile, String), r"estimation\([^;]*\);" => ""))
        context = cd(() -> dynare(modfile, "stoponerror"), tmp)
        # make_fixtures.m sets options_.riccati_tol = -1 (the full Kalman filter in every period)
        # before all its searches and evaluations: the same here
        D.set_riccati_tol!(context, -1)
        varobs = context.work.observed_variables
        observations = D.get_transposed_data!(context, joinpath(tmp, "usmodel_data.csv"), D.EstimationOptions().data, varobs,
                                              D.Undated(typemin(Int)), D.Undated(typemin(Int)), 230)
        ep = context.work.estimated_parameters
        perm = D.matlab_parameter_order(ep)
        iperm = invperm(perm)
        n = length(perm)
        names = CSV.File(joinpath(NRSW_DIR, "parameter_names.csv"))
        @test D.matlab_parameter_name.(D.get_parameter_names(ep))[perm] == [String(r.name) for r in names]
        x0 = fixture("full", "x0")
        bounds = hcat(fixture("full", "lb"), fixture("full", "ub"))
        @test collect(Float64, D.get_initial_value_or_mean(context = context))[perm] == x0
        @test hcat(ep.lower_bound, ep.upper_bound)[perm, :] == bounds
        g = D.newrat_objective(context, observations, varobs)
        f = x -> g(x[iperm])

        @testset "objective on MATLAB's search (thinned trace)" begin
            evals, points, values, info1, info4 = nrsw_trace("trace_full_thinned", n)
            out = [f(p) for p in points]
            @test [o[2] for o in out] == info1
            feasible = info1 .== 0
            gaps = [abs(out[k][1] - values[k]) / max(1, abs(values[k])) for k in findall(feasible)]
            @test maximum(gaps) <= 1e-9
            # infeasible points: MATLAB's trace holds base_penalty + info(4); compare the penalties
            pgaps = [abs(out[k][3] - info4[k]) / max(1, abs(info4[k])) for k in findall(.!feasible)]
            isempty(pgaps) || @test maximum(pgaps) <= 1e-9
            k = findall(feasible)[argmax(gaps)]
            @info @sprintf("newrat SW2007, objective at %d points of MATLAB's %d-evaluation search (%d infeasible): largest relative gap %.2e at evaluation %d (objective %.6f)%s",
                           length(points), Int(only(fixture("full", "evaluations"))), count(.!feasible), maximum(gaps), evals[k],
                           values[k], isempty(pgaps) ? "" : @sprintf("; penalties within %.2e", maximum(pgaps)))
        end

        @testset "replay of MATLAB's first $(Int(only(fixture("replay", "maxiter")))) iterations" begin
            evals, points, values, info1, info4 = nrsw_trace("trace_replay", n)
            @test evals == 1:length(points)
            dlik = nrsw_dlik(Int(only(fixture("replay", "dlik_rows"))), Int(only(fixture("replay", "dlik_columns"))))
            requested = Vector{Vector{Float64}}()
            replay = function (x)
                push!(requested, copy(x))
                k = length(requested)
                k <= length(points) || return NaN, 0, 0.0, Float64[]
                return values[k], info1[k], info4[k], get(dlik, k, Float64[])
            end
            res = D.newrat(replay, x0, bounds, D.NewratOptions(maxiter = Int(only(fixture("replay", "maxiter")))))
            @test length(requested) == length(points)
            m = min(length(requested), length(points))
            gap = maximum(maximum(abs.(requested[k] .- points[k]) ./ max.(1, abs.(points[k]))) for k in 1:m)
            @test gap <= 1e-10
            @test res.iterations == only(fixture("replay", "iterations"))
            @test res.fcount == only(fixture("replay", "fcount"))
            @test res.exitflag == only(fixture("replay", "exitflag"))
            @test res.fval == only(fixture("replay", "fval"))
            @test maximum(abs.(res.x .- fixture("replay", "x")) ./ max.(1, abs.(fixture("replay", "x")))) <= 1e-10
            @info @sprintf("newrat SW2007 replay: %d of %d evaluations requested, points within %.1e (identical: %s), %d iterations",
                           length(requested), length(points), gap, all(isequal(requested[k], points[k]) for k in 1:m), res.iterations)
        end

        @testset "restart at MATLAB's end point; Hessian and Laplace approximation there" begin
            xm = fixture("full", "x")
            fm = only(fixture("full", "fval"))
            @test abs(f(xm)[1] - fm) <= 1e-9 * max(1, abs(fm))
            res = D.newrat(f, xm, bounds)
            # newrat.m goes on while an iteration improves the objective by at least tolerance.f
            # and stops after the first one that doesn't (line 246: (fval0(icount)-fval) < ftol,
            # ftol = tolerance.f = 1e-5; exitflag 1). Restarted at MATLAB's end point, MATLAB's
            # newrat itself makes 2 iterations that improve it by 1.49e-5 in all. "Stays there":
            # stopped by that rule (exitflag 1), after as many iterations as MATLAB's restart, with
            # an improvement of at most tolerance.f per iteration
            improvement = f(xm)[1] - res.fval
            ftol = D.NewratOptions().tolerance_f
            @test res.exitflag == 1
            @test res.iterations == only(fixture("restart", "iterations"))
            @test 0 <= improvement <= res.iterations * ftol
            # the end points of the two restarts, in posterior standard deviations (MATLAB's)
            sd = sqrt.(abs.(diag(permutedims(reshape(fixture("hessian", "invhess"), n, n)))))
            moved = maximum(abs.(res.x .- fixture("restart", "x")) ./ sd)
            @info @sprintf("newrat SW2007 restart at MATLAB's end point: %d iteration(s) (MATLAB %d), %d evaluations (MATLAB %d), improvement %.2e (MATLAB %.2e); end points of the two restarts at most %.2e posterior sd apart",
                           res.iterations, Int(only(fixture("restart", "iterations"))), res.fcount, Int(only(fixture("restart", "fcount"))),
                           improvement, only(fixture("restart", "fval_start")) - only(fixture("restart", "fval")), moved)
            # the Hessian of hessian.m, as posterior_mode_after_search! computes it
            problem = D.DSGELogPosteriorDensity(context, observations, varobs)
            start = D.mode_search_steady_state_start(context)
            objective = θ -> (D.reset_steady_state_start!(context, start); -problem(θ))
            θ = xm[iperm]
            @test abs(objective(θ) - only(fixture("hessian", "fval"))) <= 1e-6
            H = D.dynare_hessian(objective, θ)[perm, perm]
            Hm = permutedims(reshape(fixture("hessian", "hh"), n, n))
            gap = nrsw_hessian_gap(H, Hm)
            @test gap <= 1e-6
            invhess = D.dynare_inverse_hessian(H)
            invhess_m = permutedims(reshape(fixture("hessian", "invhess"), n, n))
            is_pd = isposdef(Symmetric((invhess + invhess') / 2))
            @test is_pd == (only(fixture("hessian", "invhess_is_pd")) == 1)
            std_gap = maximum(abs.(sqrt.(abs.(diag(invhess))) ./ sqrt.(abs.(diag(invhess_m))) .- 1))
            @test std_gap <= 1e-5
            laplace = D.laplace_approximation(invhess, objective(θ))
            laplace_m = only(fixture("hessian", "laplace"))
            @test isnan(laplace) == isnan(laplace_m)
            isnan(laplace_m) || @test abs(laplace - laplace_m) <= 1e-4
            @info @sprintf("newrat SW2007 Hessian at MATLAB's end point: gap %.2e; std gap %.2e; Laplace %.6f (MATLAB %.6f); inverse positive definite: %s",
                           gap, std_gap, laplace, laplace_m, is_pd)
        end
    end
end
