# The environment variable DYNARE_BLAS (src/blas_library.jl): nothing changes without it, and a file that doesn't exist
# is an error before anything is forwarded. (What the libraries of benchmark/blas give is measured there, not here: they
# are not part of the repository.)
using Dynare
using Dynare.LinearAlgebra: BLAS
using Test

@testset "DYNARE_BLAS: libraries forwarded over Julia's BLAS" begin
    loaded() = [l.libname for l in BLAS.get_config().loaded_libs]
    before = loaded()
    @test Dynare.forward_blas_libraries("") == 0
    @test_throws ErrorException Dynare.forward_blas_libraries("/nonexistent/libopenblas64_.dylib")
    @test_throws ErrorException Dynare.forward_blas_libraries(first(before) * ":/nonexistent/liblapack.dylib#dgges")
    @test loaded() == before
end
