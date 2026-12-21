# detrend_data! and the helpers of src/data.jl: y - ys - g*τ - q*τ^2, τ = first_period + t - 1, with
# the variables along dimension 1 (variable × period, as the smoothers call it) or 2 (period ×
# variable). The trend models of test/parity/trend_models check it against MATLAB through
# calib_smoother.
using Dynare
using Test

@testset "detrend data" begin
    ys = [1.0, 1.5, 3.0]
    g = [0.05, 0.0, -0.02]
    q = [0.01, 0.0, 0.005]
    nper = 4
    x = [10.0 * i + t for i in 1:3, t in 1:nper]       # variable × period
    for first_period in (1, 5)
        τ = first_period:(first_period + nper - 1)
        target_q = [x[i, t] - ys[i] - g[i] * τ[t] - q[i] * τ[t]^2 for i in 1:3, t in 1:nper]
        target_l = [x[i, t] - ys[i] - g[i] * τ[t] for i in 1:3, t in 1:nper]
        @test Dynare.remove_quadratic_trend!(copy(x), ys, g, q; dim = 1, first_period = first_period) ≈ target_q
        @test Dynare.remove_quadratic_trend!(permutedims(x), ys, g, q; dim = 2, first_period = first_period) ≈ permutedims(target_q)
        @test Dynare.remove_linear_trend!(copy(x), ys, g; dim = 1, first_period = first_period) ≈ target_l
        @test Dynare.remove_linear_trend!(permutedims(x), ys, g; dim = 2, first_period = first_period) ≈ permutedims(target_l)
    end
    @test Dynare.remove_steadystate!(copy(x), ys; dim = 1) ≈ x .- ys
    @test Dynare.remove_steadystate!(permutedims(x), ys; dim = 2) ≈ permutedims(x .- ys)
    # missing observations stay missing
    y = Matrix{Union{Missing, Float64}}(x)
    y[2, 3] = missing
    Dynare.remove_linear_trend!(y, ys, g; dim = 1, first_period = 2)
    @test ismissing(y[2, 3])
    @test y[1, 1] ≈ x[1, 1] - ys[1] - 2 * g[1]
end
