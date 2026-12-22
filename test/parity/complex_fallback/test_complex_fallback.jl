# The fallback of the model functions to MATLAB's complex arithmetic (src/dynare_functions.jl,
# `DFunctions.complex_model_functions`), against MATLAB Dynare 7.2 (fixtures.csv, make_fixtures.m).
#
# cplx.mod at four points (c > 0; c < 0 with A = 0, where A*c^alpha is MATLAB's real 0; c < 0 with
# A = 1; c(-1), c(+1) > 0 > c): the residuals and the Jacobian of the dynamic and static models in
# MATLAB's arithmetic (real and imaginary parts), and the values the MEX file
# perfect_foresight_problem makes of them (a complex value becomes NaN). Tolerance 1e-12 relative
# (the same operations in the same order; MATLAB's and Julia's complex `^`, `log` and `sqrt` may
# differ in the last bits); the pattern of the values with a zero imaginary part and of the NaN
# of the MEX file exactly. Also: the complex copy is made again for the model of a context after
# another model's functions were loaded (the guard of `ensure_model_functions!`).
using Dynare
using Test

const CF_DIR = @__DIR__

function cf_read(file)
    rows = Dict{Tuple{String,String},Vector{ComplexF64}}()
    for line in eachline(file)
        (startswith(line, "#") || startswith(line, "point,")) && continue
        f = split(line, ',')
        key = (String(f[1]), String(f[2]))
        v = get!(rows, key, ComplexF64[])
        i = parse(Int, f[3])
        length(v) < i && resize!(v, i)
        v[i] = complex(parse(Float64, f[4]), parse(Float64, f[5]))
    end
    return rows
end

cf_gap(a, b) = maximum(abs(x - y) / max(1.0, abs(y)) for (x, y) in zip(a, b); init = 0.0)

function cf_dense(nzval, colptr, rowval, nrows, ncols)
    g = zeros(eltype(nzval), nrows, ncols)
    for c in 1:ncols, k in colptr[c]:colptr[c+1]-1
        g[rowval[k], c] = nzval[k]
    end
    return g
end

const CF_POINTS = ("positive", "A0_negative", "A1_negative", "mixed")

function cf_check(ctx, fx)
    D = Dynare.DFunctions
    m = ctx.models[1]
    n = m.endogenous_nbr
    nx = m.exogenous_nbr
    params = ctx.work.params
    for p in CF_POINTS
        @testset "$p" begin
            y = real.(fx[(p, "input_y")])
            x = real.(fx[(p, "input_x")])
            ys = real.(fx[(p, "input_ys")])
            Tlen = sum(m.dynamic_tmp_nbr[1:2])
            # dynamic model, MATLAB's arithmetic
            Dynare.ensure_model_functions!(ctx)
            r = zeros(ComplexF64, n)
            D.complex_dynamic_resid!(zeros(ComplexF64, Tlen), r, y, x, params, ys)
            @test cf_gap(r, fx[(p, "dynamic_resid")]) <= 1e-12
            @test iszero.(imag.(r)) == iszero.(imag.(fx[(p, "dynamic_resid")]))
            nz = zeros(ComplexF64, length(m.dynamic_g1_sparse_rowval))
            D.complex_dynamic_derivatives!(zeros(ComplexF64, Tlen), nz, y, x, params, ys)
            g1 = cf_dense(nz, m.dynamic_g1_sparse_colptr, m.dynamic_g1_sparse_rowval, n, 3n + nx)
            @test cf_gap(vec(g1), fx[(p, "dynamic_g1")]) <= 1e-12
            @test iszero.(imag.(vec(g1))) == iszero.(imag.(fx[(p, "dynamic_g1")]))
            # static model: Dynare.static_residuals returns MATLAB's (complex) residuals
            rs = Dynare.static_residuals(ctx, ys, x, params)
            @test cf_gap(rs, fx[(p, "static_resid")]) <= 1e-12
            @test (rs isa Vector{Float64}) == all(iszero, imag.(fx[(p, "static_resid")]))
            Tslen = sum(m.static_tmp_nbr[1:2])
            nzs = zeros(ComplexF64, length(m.static_g1_sparse_rowval))
            D.complex_static_derivatives!(zeros(ComplexF64, Tslen), nzs, ys, x, params)
            gs = cf_dense(nzs, m.static_g1_sparse_colptr, m.static_g1_sparse_rowval, n, n)
            @test cf_gap(vec(gs), fx[(p, "static_g1")]) <= 1e-12
            # the MEX file's values: the real fallback of a real evaluation that fails
            rr = zeros(n)
            Tr = zeros(Tlen)
            ok = try
                D.dynamic_resid!(Tr, rr, y, x, params, ys)
                true
            catch e
                e isa DomainError || rethrow()
                D.dynamic_resid_real_or_nan!(Tr, rr, y, x, params, ys)
            end
            @test ok
            mex = real.(fx[(p, "mex_resid")])
            @test isnan.(rr) == isnan.(mex)
            @test cf_gap(rr[.!isnan.(rr)], mex[.!isnan.(mex)]) <= 1e-12
            nzr = zeros(length(m.dynamic_g1_sparse_rowval))
            try
                D.dynamic_derivatives!(Tr, nzr, y, x, params, ys)
            catch e
                e isa DomainError || rethrow()
                D.dynamic_derivatives_real_or_nan!(Tr, nzr, y, x, params, ys)
            end
            # the MEX file's Jacobian: the columns of the current period (one period, no lag or lead)
            J = cf_dense(nzr, m.dynamic_g1_sparse_colptr, m.dynamic_g1_sparse_rowval, n, 3n + nx)[:, n+1:2n]
            mexJ = reshape(real.(fx[(p, "mex_jacobian")]), n, n)
            @test isnan.(J) == isnan.(mexJ)
            @test cf_gap(J[.!isnan.(J)], mexJ[.!isnan.(mexJ)]) <= 1e-12
        end
    end
end

@testset "complex-arithmetic fallback of the model functions (MATLAB Dynare 7.2)" begin
    fx = cf_read(joinpath(CF_DIR, "fixtures.csv"))
    tmp = mktempdir()
    cp(joinpath(CF_DIR, "cplx.mod"), joinpath(tmp, "cplx.mod"))
    ctx = redirect_stdout(devnull) do
        cd(() -> dynare(joinpath(tmp, "cplx.mod"), "stoponerror"), tmp)
    end
    @test ctx isa Dynare.Context
    @testset "evaluation at the points" begin
        cf_check(ctx, fx)
    end
    # MATLAB's operations: narrowing of a zero imaginary part, principal branch of negative numbers
    D = Dynare.DFunctions
    @test D.m_times(0.0, D.m_pow(-0.5, 0.64)) === 0.0 || D.m_times(0.0, D.m_pow(-0.5, 0.64)) === -0.0
    @test D.m_pow(-0.5, 0.64) isa ComplexF64 && imag(D.m_pow(-0.5, 0.64)) > 0
    @test D.m_pow(D.m_minus(complex(3.0, 0.0)), 0.5) ≈ sqrt(complex(-3.0))
    @test D.m_log(-2.0) == log(complex(-2.0))
    @test D.m_lt(complex(-1.0, 5.0), 0.0)
    @testset "complex copy after another model was loaded" begin
        tmp2 = mktempdir()
        cp(joinpath(CF_DIR, "..", "..", "models", "example1", "example1.mod"), joinpath(tmp2, "example1.mod"))
        redirect_stdout(devnull) do
            cd(() -> dynare(joinpath(tmp2, "example1.mod"), "stoponerror"), tmp2)
        end
        # example1's functions (and their complex copy) are loaded now; the context of cplx.mod
        # gets its own again
        @test D.loaded_fingerprint[] != ctx.workspaces[:model_functions].fingerprint
        # the complex copy of example1's functions
        @test D.complex_model_functions().fingerprint == D.loaded_fingerprint[]
        cf_check(ctx, fx)
        @test D.complex_model_functions().fingerprint == ctx.workspaces[:model_functions].fingerprint
    end
end
