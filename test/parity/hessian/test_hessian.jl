# Parity test: the Hessian at the posterior mode (MATLAB's hessian.m), the posterior variance and
# the Laplace approximation, against MATLAB Dynare 7.2. Fixtures, tolerances and how to regenerate
# them: README.md here.
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const HESSIAN_DIR = @__DIR__

function hessian_fixture(case)
    fx = CSV.File(joinpath(HESSIAN_DIR, "fixtures_$case.csv"); comment = "#", stringtype = String,
                  types = Dict(:value => Float64, :name => String))
    values(q) = [r.value for r in sort([r for r in fx if r.quantity == q], by = r -> r.index)]
    n = length(values("x"))
    return (x = values("x"), names = [r.name for r in sort([r for r in fx if r.quantity == "x"], by = r -> r.index)],
            fval = only(values("fval")), laplace = only(values("laplace")), is_pd = only(values("invhess_is_pd")) == 1,
            hh = permutedims(reshape(values("hh"), n, n)), invhess = permutedims(reshape(values("invhess"), n, n)))
end

# largest difference of the Hessians relative to the scale of the entry, sqrt(|H_ii H_jj|)
function hessian_gap(H, Hm)
    s = sqrt.(abs.(diag(Hm)))
    return maximum(abs.(H .- Hm) ./ (s * s'))
end

matlab_names(D, ep, perm) = [startswith(n, "Std(") ? "stderr " * n[5:end-1] : n for n in D.get_parameter_names(ep)[perm]]

@testset "Hessian parity (MATLAB Dynare 7.2)" begin
    D = Dynare

    @testset "fs2000_rho005" begin
        dir = joinpath(HESSIAN_DIR, "..", "fs2000_likelihood")
        # the estimation command: newrat, then the Hessian at Dynare.jl's mode
        context = cd(() -> dynare(joinpath(dir, "fs2000_rho005.mod"), "stoponerror"), dir)
        ep = context.work.estimated_parameters
        varobs = context.work.observed_variables
        observations = D.get_transposed_data!(context, joinpath(dir, "fs2000_data.csv"), D.EstimationOptions().data,
                                              varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 192)
        problem = D.DSGELogPosteriorDensity(context, observations, varobs)
        perm = D.matlab_parameter_order(ep)
        iperm = invperm(perm)
        objective = x -> -problem(x[iperm])
        full = hessian_fixture("fs2000_full_filter")
        default = hessian_fixture("fs2000_estimation")
        @test matlab_names(D, ep, perm) == full.names
        # at MATLAB's mode. fs2000_full_filter: make_fixtures.m sets options_.riccati_tol = -1 (the
        # full Kalman filter in every period) for this case, so the same here
        default_options = context.work.likelihood
        @test default_options.riccati_tol == 1e-6     # MATLAB's default, that of the estimation command
        D.set_riccati_tol!(context, -1)
        @test abs(objective(full.x) - full.fval) <= 1e-6
        H = D.dynare_hessian(objective, full.x)
        gap_full = hessian_gap(H, full.hh)
        @test gap_full <= 1e-6
        invhess = D.dynare_inverse_hessian(H)
        std_gap = maximum(abs.(sqrt.(diag(invhess)) ./ sqrt.(diag(full.invhess)) .- 1))
        @test std_gap <= 1e-5
        laplace = D.laplace_approximation(invhess, objective(full.x))
        @test abs(laplace - full.laplace) <= 1e-4
        @test abs(laplace - default.laplace) <= 1e-4
        # fs2000_estimation: MATLAB's default riccati_tol (its estimation command), Dynare.jl's default
        context.work.likelihood = default_options
        @test default.x == full.x
        @test abs(objective(default.x) - default.fval) <= 1e-6
        H_default = D.dynare_hessian(objective, default.x)
        gap_default = hessian_gap(H_default, default.hh)
        @test gap_default <= 1e-6
        # the estimation command, at Dynare.jl's own mode (within 0.01 posterior sd of MATLAB's,
        # ../newrat): posterior standard deviations and the Laplace approximation
        results = context.results.model_results[1].estimation
        std_julia = results.posterior_mode_std[perm]
        std_matlab = sqrt.(diag(default.invhess))
        est_std_gap = maximum(abs.(std_julia ./ std_matlab .- 1))
        @test est_std_gap <= 1e-2
        est_laplace = results.marginal_density["LaplaceApproximation"]
        @test abs(est_laplace - default.laplace) <= 1e-2
        @info @sprintf("Hessian fs2000_rho005 at MATLAB's mode: gap %.2e (full filter), %.2e (MATLAB's default riccati_tol); std gap %.2e; Laplace %.6f (MATLAB %.6f). Estimation command: std gap %.2e, Laplace %.6f",
                       gap_full, gap_default, std_gap, laplace, full.laplace, est_std_gap, est_laplace)
    end

    @testset "NKM with the OccBin PKF" begin
        src = joinpath(HESSIAN_DIR, "..", "occbin_nkm")
        mktempdir() do tmp
            for file in ("NKM_common.inc", "nkm_data.csv", "nkm_pkf.mod")
                cp(joinpath(src, file), joinpath(tmp, file))
            end
            context = cd(() -> dynare(joinpath(tmp, "nkm_pkf.mod"), "stoponerror"), tmp)   # mode_compute = 0
            ep = context.work.estimated_parameters
            varobs = context.work.observed_variables
            observations = D.get_transposed_data!(context, joinpath(tmp, "nkm_data.csv"), D.EstimationOptions().data,
                                                  varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
            problem = D.DSGELogPosteriorDensity(context, observations, varobs)
            perm = D.matlab_parameter_order(ep)
            iperm = invperm(perm)
            objective = x -> -problem(x[iperm])
            for case in ("nkm_newrat_end", "nkm_julia_newrat_end")
                fx = hessian_fixture(case)
                @test matlab_names(D, ep, perm) == fx.names
                @test abs(objective(fx.x) - fx.fval) <= 1e-6
                H = D.dynare_hessian(objective, fx.x)
                gap = hessian_gap(H, fx.hh)
                @test gap <= 1e-6
                invhess = D.dynare_inverse_hessian(H)
                is_pd = isposdef(Symmetric((invhess + invhess') / 2))
                @test is_pd == fx.is_pd
                laplace = D.laplace_approximation(invhess, objective(fx.x))
                @test isnan(laplace) == isnan(fx.laplace)
                isnan(fx.laplace) || @test abs(laplace - fx.laplace) <= 1e-4
                @info @sprintf("Hessian NKM at %s: gap %.2e; inverse positive definite: %s (MATLAB %s); smallest eigenvalue of the Hessian %.3e",
                               case, gap, is_pd, fx.is_pd, minimum(eigvals(Symmetric((H + H') / 2))))
            end
        end
    end
end
