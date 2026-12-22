# Parity test: the mode_file option of the estimation command, with MATLAB Dynare 7.2's _mode.mat
# files and with Dynare.jl's saved contexts. Fixtures, tolerances and how to regenerate them:
# README.md here.
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const MODE_FILE_DIR = @__DIR__
const MODE_FILE_FS2000 = joinpath(MODE_FILE_DIR, "..", "fs2000_likelihood")

function mode_file_fixture(case, quantity)
    fx = CSV.File(joinpath(MODE_FILE_DIR, "fixtures.csv"); comment = "#", stringtype = String,
                  types = Dict(:value => Float64, :name => String))
    rows = sort([r for r in fx if r.case == case && r.quantity == quantity], by = r -> (r.i, r.j))
    return rows
end

function mode_file_case(case)
    mode = mode_file_fixture(case, "mode")
    n = length(mode)
    V = permutedims(reshape([r.value for r in mode_file_fixture(case, "variance")], n, n))
    return (names = [r.name for r in mode], mode = [r.value for r in mode], variance = V,
            laplace = only(mode_file_fixture(case, "laplace")).value)
end

# a copy of fs2000_rho005.mod in `tmp`, named `name`, with this estimation statement, preceded by
# MATLAB's `options_.riccati_tol = -1;` (the full Kalman filter in every period), as make_fixtures.m's
# run_estimation writes its copies (there in a verbatim block)
function write_fs2000_mod(tmp, name, estimation_line)
    lines = split(read(joinpath(MODE_FILE_FS2000, "fs2000_rho005.mod"), String), '\n')
    k = only(findall(l -> startswith(strip(l), "estimation("), lines))
    lines[k] = "options_.riccati_tol = -1;\n" * estimation_line
    write(joinpath(tmp, name * ".mod"), join(lines, '\n'))
    return joinpath(tmp, name * ".mod")
end

const MODE_FILE_ESTIMATION = "estimation(datafile='fs2000_data.csv', nobs=192, plot_priors=0"

# largest difference of two covariance matrices relative to sqrt(V_ii V_jj) of the second
function covariance_gap(V, Vm)
    s = sqrt.(abs.(diag(Vm)))
    return maximum(abs.(V .- Vm) ./ (s * s'))
end

@testset "mode_file parity (MATLAB Dynare 7.2)" begin
    D = Dynare
    @test D.EstimationOptions().mcmc_replic == 20000          # MATLAB's default mh_replic
    @test isnan(D.EstimationOptions().mcmc_jscale)            # MATLAB: 2.38/sqrt(npar)
    @test D.EstimationOptions().mcmc_chains == 2              # MATLAB's default mh_nblck

    mktempdir() do tmp
        cp(joinpath(MODE_FILE_FS2000, "fs2000_data.csv"), joinpath(tmp, "fs2000_data.csv"))
        for f in readdir(MODE_FILE_DIR)
            endswith(f, ".mat") && cp(joinpath(MODE_FILE_DIR, f), joinpath(tmp, f))
        end

        @testset "MATLAB mode file, mode_compute = 0: $case" for (case, file) in
                (("as_saved", "fs2000_rho005_mode"), ("reversed", "fs2000_reversed_mode"),
                 ("old_names", "fs2000_old_names_mode"), ("extra", "'fs2000_extra_mode.mat'"))
            fx = mode_file_case(case)
            modfile = write_fs2000_mod(tmp, "fs2000_$case",
                                       MODE_FILE_ESTIMATION * ", mh_replic=0, mode_compute=0, mode_file=$file);")
            context = cd(() -> dynare(modfile, "stoponerror"), tmp)
            # the .mod file's `options_.riccati_tol = -1;` reached the estimation command
            @test context.work.likelihood.riccati_tol == -1.0
            ep = context.work.estimated_parameters
            est = context.results.model_results[1].estimation
            perm = D.matlab_parameter_order(ep)
            @test D.matlab_parameter_name.(D.get_parameter_names(ep)[perm]) == fx.names
            @test est.posterior_mode[perm] == fx.mode
            gap = covariance_gap(est.posterior_mode_covariance[perm, perm], fx.variance)
            @test gap <= 1e-10
            laplace_gap = abs(est.marginal_density["LaplaceApproximation"] - fx.laplace)
            @test laplace_gap <= 1e-6
            @printf("  %-9s  covariance gap %.1e, Laplace gap %.1e\n", case, gap, laplace_gap)
        end

        @testset "MATLAB mode file with a mode search: the starting point" begin
            fx = mode_file_fixture("partial_start", "start")
            modfile = write_fs2000_mod(tmp, "fs2000_partial", MODE_FILE_ESTIMATION * ", mh_replic=0, mode_compute=0);")
            context = cd(() -> dynare(modfile, "stoponerror"), tmp)
            ep = context.work.estimated_parameters
            perm = D.matlab_parameter_order(ep)
            names = D.matlab_parameter_name.(D.get_parameter_names(ep))
            @test names[perm] == [r.name for r in fx]
            mf = D.read_mode_file(D.resolve_mode_file("fs2000_partial_mode", tmp))
            x0 = D.get_initial_value_or_mean(context = context)
            # in MATLAB's order, as the estimation command calls it
            start, invhess = D.check_mode_file(x0[perm], names[perm], mf, 5; display = false)
            @test invhess === nothing
            in_file = [n in mf.parameter_names for n in names[perm]]
            # the values in the file are copied; the others are the initial values or prior means
            @test start[in_file] == [r.value for r in fx][in_file]
            @test maximum(abs.(start[.!in_file] .- [r.value for r in fx][.!in_file])) <= 1e-12
            # as MATLAB: with mode_compute = 0 every estimated parameter must be in the file
            @test_throws ErrorException D.check_mode_file(x0[perm], names[perm], mf, 0; display = false)
        end

        @testset "Dynare.jl saved context as mode file" begin
            # newrat in Dynare.jl; the context is saved in fs2000_jl/output/fs2000_jl.jls
            modfile = write_fs2000_mod(tmp, "fs2000_jl", MODE_FILE_ESTIMATION * ", mh_replic=0);")
            first = cd(() -> dynare(modfile, "stoponerror"), tmp)
            est1 = first.results.model_results[1].estimation
            saved = joinpath(tmp, "fs2000_jl", "output", "fs2000_jl.jls")
            @test isfile(saved)
            for form in ("fs2000_jl", "fs2000_jl/output/fs2000_jl.jls", "fs2000_jl/output/fs2000_jl")
                @test D.resolve_mode_file(form, tmp) == saved
            end
            modfile = write_fs2000_mod(tmp, "fs2000_from_jl",
                                       MODE_FILE_ESTIMATION * ", mh_replic=0, mode_compute=0, mode_file='fs2000_jl');")
            second = cd(() -> dynare(modfile, "stoponerror"), tmp)
            est2 = second.results.model_results[1].estimation
            @test est2.posterior_mode == est1.posterior_mode
            @test est2.posterior_mode_covariance == est1.posterior_mode_covariance
            @test abs(est2.marginal_density["LaplaceApproximation"] - est1.marginal_density["LaplaceApproximation"]) <= 1e-10
        end

        @testset "MCMC from a MATLAB mode file" begin
            modfile = write_fs2000_mod(tmp, "fs2000_mcmc",
                                       MODE_FILE_ESTIMATION * ", mh_replic=100, mode_compute=0, mode_file=fs2000_rho005_mode);")
            context = cd(() -> dynare(modfile, "stoponerror"), tmp)
            ep = context.work.estimated_parameters
            est = context.results.model_results[1].estimation
            perm = D.matlab_parameter_order(ep)
            @test est.posterior_mode[perm] == mode_file_case("as_saved").mode
            @test size(est.mh_chains.draws) == (100, length(ep), 2)
            @test all(isfinite, est.mh_chains.draws)
        end

        @testset "Hessian with a negative diagonal entry; one parameter" begin
            # not a parity check (MATLAB goes on with complex numbers there): the inverse of hh
            # itself, a NaN Laplace approximation, and the MCMC with another proposal covariance
            vars = D.MAT.matread(joinpath(tmp, "fs2000_rho005_mode.mat"))
            vars["hh"][1, 1] = -vars["hh"][1, 1]
            D.MAT.matwrite(joinpath(tmp, "fs2000_indefinite_mode.mat"), vars)
            modfile = write_fs2000_mod(tmp, "fs2000_indefinite",
                                       MODE_FILE_ESTIMATION * ", mh_replic=50, mode_compute=0, mode_file=fs2000_indefinite_mode, mcmc_jumping_covariance=identity_matrix, mh_nblocks=1, mh_jscale=0.001);")
            D.Random.seed!(20261220)   # the MCMC draws from the default random stream
            context = cd(() -> dynare(modfile, "stoponerror"), tmp)
            ep = context.work.estimated_parameters
            est = context.results.model_results[1].estimation
            perm = D.matlab_parameter_order(ep)
            @test est.posterior_mode_covariance[perm, perm] ≈ inv(vars["hh"]) rtol = 1e-12
            @test isnan(est.marginal_density["LaplaceApproximation"])
            # one chain (it starts at the mode) and a small scale: an identity proposal is far too wide
            @test size(est.mh_chains.draws) == (50, length(ep), 1)
            # MAT.jl reads a 1x1 matrix as a number
            D.MAT.matwrite(joinpath(tmp, "one_mode.mat"),
                           Dict("xparam1" => 0.3, "hh" => 4.0, "parameter_names" => Any["alp"]))
            mf = D.read_mode_file(joinpath(tmp, "one_mode.mat"))
            @test mf.xparam1 == [0.3] && mf.hh == fill(4.0, 1, 1) && mf.parameter_names == ["alp"]
            @test D.check_mode_file([0.1], ["alp"], mf, 0; display = false) == ([0.3], fill(0.25, 1, 1))
        end

        @test_throws ErrorException D.resolve_mode_file("no_such_mode_file", tmp)
    end
end
