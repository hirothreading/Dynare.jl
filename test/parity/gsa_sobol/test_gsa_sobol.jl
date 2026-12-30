# Parity test: the Sobol sequence (src/gsa/sobol.jl) against the MEX qmc_sequence of MATLAB Dynare 7.2. Fixtures: points.csv, values.csv (make_fixtures.m, run by run_matlab.sh);
# README.md. The uniform numbers are compared exactly, the normal ones and those on a sphere with the tolerance 1e-13 max(1, |MATLAB|).
using Dynare
using Test

const SOBOL_DIR = @__DIR__
sobol_lines(file) = [split(l, ',') for l in eachline(joinpath(SOBOL_DIR, file)) if !startswith(l, "#")]

# the digest of make_fixtures.m
function sobol_digest(x)
    s = UInt64(0)
    for (k, v) in enumerate(x)
        b = UInt64(v*2.0^53)
        w = UInt64(mod(k*2654435761, 2^20))
        s += (b % UInt64(2)^20)*w + 3*((b >> 20) % UInt64(2)^20)*w + 7*(b >> 40)
    end
    return s % UInt64(2)^53
end

@testset "the Sobol sequence against MATLAB Dynare 7.2" begin
    @testset "uniform, d = $(f[1]) from point $(f[2])" for f in sobol_lines("points.csv")
        d, seed, n, next = parse.(Int, f[1:4])
        A = Dynare.sobol_uniform!(Matrix{Float64}(undef, n, d), seed)
        @test [sobol_digest(x) for x in eachcol(A)] == parse.(UInt64, f[5:end])
        @test all(x -> 0 <= x < 1, A)
        n <= 5000 && @test Dynare.qmc_sequence(d, seed, 0, n) == (permutedims(A), next)
    end
    @testset "type $(f[3]), d = $(f[1]) from point $(f[2])" for f in sobol_lines("values.csv")
        d, seed, type, n = parse.(Int, f[1:4])
        e = parse.(Float64, split(f[5]))
        extra = isempty(e) ? nothing : length(e) == 1 ? only(e) : reshape(e, d, :)
        x, _ = Dynare.qmc_sequence(d, seed, type, n, extra)
        y = reshape(parse.(Float64, f[6:end]), d, n)
        type == 0 ? (@test x == y) : @test all(((a, b),) -> isequal(a, b) || abs(a - b) <= 1e-13*max(1, abs(b)), zip(x, y))
    end
    # in two calls
    a, s = Dynare.qmc_sequence(4, 0, 0, 100)
    b, _ = Dynare.qmc_sequence(4, s, 0, 28)
    @test [a b] == Dynare.qmc_sequence(4, 0, 0, 128)[1]
    @test_throws "between 1 and 1111" Dynare.qmc_sequence(1112, 1, 0, 10)
    @test_throws "type of the sequence" Dynare.qmc_sequence(3, 1, 3, 10)
end
