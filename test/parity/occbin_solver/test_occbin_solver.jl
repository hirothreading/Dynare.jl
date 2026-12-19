# Parity test: occbin_constraints, occbin_setup and occbin_solver against MATLAB Dynare 7.2.
# Fixtures, tolerances and how to regenerate them: README.md here.
using Dynare
using CSV
using Test

const OCCBIN_SOLVER_DIR = @__DIR__

# matrix of a fixture quantity, from its (row, col) or (period, row) entries
function occbin_fixture_matrix(rows, i, j)
    A = fill(NaN, maximum(getproperty(r, i) for r in rows), maximum(getproperty(r, j) for r in rows))
    for r in rows
        A[getproperty(r, i), getproperty(r, j)] = r.value
    end
    return A
end

maxabsdiff(A, B) = size(A) == size(B) ? maximum(abs.(A .- B)) : Inf

@testset "OccBin solver parity (MATLAB Dynare 7.2)" begin
    for model in ("nkm_solver", "rbc_occbin", "rbc_occbin_swapped")
        @testset "$model" begin
            context = cd(() -> dynare(joinpath(OCCBIN_SOLVER_DIR, model * ".mod"), "stoponerror"),
                         OCCBIN_SOLVER_DIR)
            fx = CSV.File(joinpath(OCCBIN_SOLVER_DIR, "fixtures_$model.csv"); comment = "#",
                          stringtype = String, types = Dict(:value => Float64))
            q(name) = [r for r in fx if r.quantity == name]
            results = context.results.model_results[1]
            simul = results.occbin.simul
            solution = simul.solution
            m = context.models[1]
            n = m.endogenous_nbr

            @testset "steady state" begin
                ys = q("ys")
                @test length(ys) == n
                endogenous = [first(p) for p in sort([p for p in context.symboltable
                                                      if last(p).symboltype == Dynare.Endogenous],
                                                     by = p -> last(p).orderintype)]
                for r in ys
                    r.row <= m.original_endogenous_nbr && @test endogenous[r.row] == r.name
                    @test simul.ys[r.row] ≈ r.value rtol = 1e-10
                end
            end

            @testset "decision rule" begin
                A = zeros(n, n)
                B = zeros(n, m.exogenous_nbr)
                Dynare.make_A_B!(A, B, m, results)
                @test maxabsdiff(A, occbin_fixture_matrix(q("decrule_T"), :row, :col)) <= 1e-8
                @test maxabsdiff(B, occbin_fixture_matrix(q("decrule_R"), :row, :col)) <= 1e-8
            end

            @testset "linear path" begin
                @test maxabsdiff(simul.linear, occbin_fixture_matrix(q("linear"), :period, :row)) <= 1e-8
            end

            @testset "piecewise solution matrices" begin
                n_shock_periods = size(simul.shocks_sequence, 1)
                @test size(solution.T, 3) == n_shock_periods
                for (name, X) in (("T", solution.T), ("R", solution.R))
                    rows = q(name)
                    worst = 0.0
                    for t in 1:n_shock_periods
                        worst = max(worst, maxabsdiff(X[:, :, t],
                                    occbin_fixture_matrix([r for r in rows if r.period == t], :row, :col)))
                    end
                    @test worst <= 1e-8
                end
                Cfx = fill(NaN, n, n_shock_periods)
                for r in q("C")
                    Cfx[r.row, r.period] = r.value
                end
                @test maxabsdiff(solution.C, Cfx) <= 1e-8
            end

            @testset "OccBin path" begin
                @test maxabsdiff(simul.piecewise, occbin_fixture_matrix(q("piecewise"), :period, :row)) <= 1e-8
            end

            @testset "regime history" begin
                nc = length(context.work.occbin.constraints)
                history = solution.regime_history
                @test length(history) == maximum(r.period for r in q("regime_1"))
                for c in 1:nc, t in eachindex(history)
                    regime = [r for r in q("regime_$c") if r.period == t]
                    start = [r for r in q("regimestart_$c") if r.period == t]
                    @test history[t].regime[c] == [r.value == 1 for r in sort(regime, by = r -> r.col)]
                    @test history[t].regimestart[c] == [Int(r.value) for r in sort(start, by = r -> r.col)]
                end
            end

            @testset "exo_pos and error flag" begin
                @test simul.exo_pos == [Int(r.value) for r in sort(q("exo_pos"), by = r -> r.col)]
                @test solution.error_flag == Int(only(q("error_flag")).value)
            end
        end
    end

    # the solver with an initial regime guess and maxit = 1, as the OccBin filters and
    # check_regimes.m call it: the guess, not the iteration, decides the first period's regime
    @testset "nkm_solver with an initial regime guess and maxit = 1" begin
        context = cd(() -> dynare(joinpath(OCCBIN_SOLVER_DIR, "nkm_solver.mod"), "stoponerror"), OCCBIN_SOLVER_DIR)
        fx = CSV.File(joinpath(OCCBIN_SOLVER_DIR, "fixtures_nkm_solver_guess.csv"); comment = "#",
                      stringtype = String, types = Dict(:value => Float64))
        q(name) = [r for r in fx if r.quantity == name]
        setup = context.work.occbin
        opts = deepcopy(setup.simul)
        opts.maxit = 1
        opts.init_regime = [Dynare.OccbinRegime([[false, true, false]], [[1, 2, 5]])]
        DM = Dynare.OccbinDM(context, setup.constraints)
        ys = context.results.model_results[1].trends.endogenous_steady_state
        solution = Dynare.occbin_solve_one_constraint(DM, setup.difference, context.work.params, ys, opts)
        @test solution.error_flag == Int(only(q("error_flag")).value)
        @test maxabsdiff(solution.piecewise .+ transpose(ys), occbin_fixture_matrix(q("piecewise"), :period, :row)) <= 1e-8
        worst = 0.0
        for t in axes(solution.T, 3)
            worst = max(worst, maxabsdiff(solution.T[:, :, t],
                        occbin_fixture_matrix([r for r in q("T") if r.period == t], :row, :col)))
        end
        @test worst <= 1e-8
        history = solution.regime_history
        @test length(history) == maximum(r.period for r in q("regime_1"))
        for t in eachindex(history)
            regime = sort([r for r in q("regime_1") if r.period == t], by = r -> r.col)
            start = sort([r for r in q("regimestart_1") if r.period == t], by = r -> r.col)
            @test history[t].regime[1] == [r.value == 1 for r in regime]
            @test history[t].regimestart[1] == [Int(r.value) for r in start]
        end
    end

    # options and commands that are not ported must stop with an error, not be ignored
    @testset "unsupported OccBin options raise errors" begin
        message(f) = try
            f(); ""
        catch e
            sprint(showerror, e)
        end
        mktempdir() do dir
            cp(joinpath(OCCBIN_SOLVER_DIR, "NKM_common.inc"), joinpath(dir, "NKM_common.inc"))
            cases = ("occbin_setup(likelihood_inversion_filter);" => "not supported yet",
                     "occbin_setup;\noccbin_solver(simul_curb_retrench);" => "not supported yet",
                     "estimation(datafile='nodata.csv', mh_replic=0);" =>
                         "estimation with OccBin (occbin_constraints) is not supported yet",
                     "calib_smoother(datafile='nodata.csv');" =>
                         "calib_smoother with OccBin (occbin_constraints) is not supported yet")
            for (k, (statements, expected)) in enumerate(cases)
                modfile = joinpath(dir, "case$k.mod")
                write(modfile, "@#include \"NKM_common.inc\"\n" * statements * "\n")
                @test occursin(expected, message(() -> cd(() -> dynare(modfile, "stoponerror"), dir)))
            end
            # mode_compute! and rwmh_compute! build the likelihood without the estimation command
            write(joinpath(dir, "data.csv"), "yg,inom,pi\n" * repeat("1.0,1.01,1.005\n", 10))
            modfile = joinpath(dir, "plain.mod")
            write(modfile, "@#include \"NKM_common.inc\"\n")
            context = cd(() -> dynare(modfile, "stoponerror"), dir)
            @test occursin("estimation with OccBin",
                           message(() -> Dynare.mode_compute!(context = context, datafile = joinpath(dir, "data.csv"))))
            @test occursin("estimation with OccBin",
                           message(() -> Dynare.rwmh_compute!(context = context, datafile = joinpath(dir, "data.csv"),
                                                       mcmc_replic = 10)))
        end
    end
end
