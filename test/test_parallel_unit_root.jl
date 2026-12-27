# Likelihood evaluations in parallel tasks give the serial results for a model with a unit root.
#
# The first-order solver and the Lyapunov solver select eigenvalues with different radii (LAPACK's gges and gees
# through FastLapackInterface). Until the fork's commit 699175c that package kept the radius in one global variable, so
# an evaluation in one task could select with the radius of another: with 4 tasks, 6 to 10 % of the evaluations of
# this model gave another outcome (mostly a false Blanchard-Kahn failure). The check needs several threads to be
# effective (`Pkg.test(julia_args = ["--threads=4"])`); on one thread it passes trivially.
# The model (a forward-looking model with an unobserved random walk) and the data are made for this test: the
# comparison is Dynare.jl against itself, not against MATLAB.
using Dynare, Test
using Dynare.Random   # not a test dependency

@testset "parallel likelihood evaluations of a model with a unit root" begin
    D = Dynare
    folder = mktempdir()
    cp(joinpath(@__DIR__, "models", "parallel_unit_root", "rw.mod"), joinpath(folder, "rw.mod"))
    context = cd(() -> dynare("rw.mod", "stoponerror"), folder)
    rng = MersenneTwister(1)
    Y = Matrix{Union{Missing, Float64}}(0.1 .* randn(rng, 2, 100))
    varobs = context.work.observed_variables
    points = [[0.8, 0.1, 0.1, 0.1] .* (1 .+ 0.05 .* randn(rng, 4)) for _ in 1:150]
    # the likelihood or the exception, and the number of NaN in the variance of the endogenous variables
    function evaluate(c, ws, p)
        l = try
            D.loglikelihood(p, c, Y, ws)
        catch e
            e isa InterruptException && rethrow()
            string(typeof(e))
        end
        return (l, count(isnan, c.results.model_results[1].linearrationalexpectations.endogenous_variance))
    end
    function evaluate_all()
        c = deepcopy(context)
        ws = D.SSWs(c, Y, varobs)
        return [evaluate(c, ws, p) for p in points]
    end
    serial = evaluate_all()
    @test isequal(evaluate_all(), serial)
    parallel = D.with_model_functions_frozen() do
        fetch.([Threads.@spawn(evaluate_all()) for _ in 1:4])
    end
    @test all(isequal(serial), parallel)
end
