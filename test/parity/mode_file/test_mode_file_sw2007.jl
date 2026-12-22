# Parity test: the mode_file option of the estimation command on Smets and Wouters (2007), with
# MATLAB Dynare 7.2's _mode.mat files (MATLAB's own newrat mode and variants of it) and with
# Dynare.jl's saved contexts. Fixtures (sw_*), tolerances and how to regenerate them: README.md
# here, section "Smets and Wouters (2007)". The tolerances are those of the fs2000 cases
# (test_mode_file.jl).
using Dynare
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const MODE_FILE_SW_DIR = @__DIR__
const MODE_FILE_SW2007 = joinpath(MODE_FILE_SW_DIR, "..", "sw2007")

mfsw_num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)

# sw_fixtures.csv: case,quantity,values... (names: strings; variance: row-major; variance_equals:
# the case whose variance MATLAB gave bit for bit)
function mfsw_fixtures()
    d = Dict{Tuple{String, String}, Vector{String}}()
    for l in eachline(joinpath(MODE_FILE_SW_DIR, "sw_fixtures.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        d[(f[1], f[2])] = String.(f[3:end])
    end
    return d
end
function mfsw_case(fx, case)
    names = fx[(case, "names")]
    n = length(names)
    vcase = haskey(fx, (case, "variance_equals")) ? only(fx[(case, "variance_equals")]) : case
    V = permutedims(reshape(mfsw_num.(fx[(vcase, "variance")]), n, n))
    return (names = names, mode = mfsw_num.(fx[(case, "mode")]), variance = V,
            laplace = mfsw_num(only(fx[(case, "laplace")])), logpost = mfsw_num(only(fx[(case, "logpost")])))
end

# a .mod file in `tmp` with sw2007_common.inc and this estimation statement
function mfsw_write_mod(tmp, name, options)
    write(joinpath(tmp, name * ".mod"), """
          @#include "sw2007_common.inc"
          estimation(datafile='usmodel_data.csv', first_obs=1, plot_priors=0, nograph, nodiagnostic, mh_replic=0$options);
          """)
    return joinpath(tmp, name * ".mod")
end

# largest difference of two covariance matrices relative to sqrt(V_ii V_jj) of the second
function mfsw_covariance_gap(V, Vm)
    s = sqrt.(abs.(diag(Vm)))
    return maximum(abs.(V .- Vm) ./ (s * s'))
end

# context.work.likelihood with another riccati_tol (LikelihoodOptions is immutable)
function mfsw_set_riccati_tol!(context, tol)
    lo = context.work.likelihood
    context.work.likelihood = Dynare.LikelihoodOptions(; (f => getfield(lo, f) for f in fieldnames(typeof(lo)))..., riccati_tol = tol)
    return context
end

@testset "mode_file parity, Smets and Wouters (2007) (MATLAB Dynare 7.2)" begin
    D = Dynare
    fx = mfsw_fixtures()
    mktempdir() do tmp
        for f in ("sw2007_common.inc", "usmodel_data.csv")
            cp(joinpath(MODE_FILE_SW2007, f), joinpath(tmp, f))
        end
        for f in readdir(MODE_FILE_SW_DIR)
            startswith(f, "sw_") && endswith(f, ".mat") && cp(joinpath(MODE_FILE_SW_DIR, f), joinpath(tmp, f))
        end
        println("mode_file, Smets and Wouters (2007): parity with MATLAB Dynare 7.2")
        contexts = Dict{String, Any}()

        @testset "MATLAB mode file, mode_compute = 0: $case" for (case, file) in
                (("as_saved", "sw_newrat_mode"), ("reversed", "sw_reversed_mode"),
                 ("old_names", "sw_old_names_mode"), ("extra", "'sw_extra_mode.mat'"))
            m = mfsw_case(fx, case)
            modfile = mfsw_write_mod(tmp, "sw_$case", ", mode_compute=0, mode_file=$file")
            context = cd(() -> dynare(modfile, "stoponerror"), tmp)
            contexts[case] = context
            ep = context.work.estimated_parameters
            est = context.results.model_results[1].estimation
            perm = D.matlab_parameter_order(ep)
            @test D.matlab_parameter_name.(D.get_parameter_names(ep)[perm]) == m.names
            @test est.posterior_mode[perm] == m.mode
            gap = mfsw_covariance_gap(est.posterior_mode_covariance[perm, perm], m.variance)
            @test gap <= 1e-10
            # the Laplace approximation of the estimation command (its log posterior kernel at the
            # mode with Dynare.jl's default riccati_tol: see the checks below)
            laplace_gap = abs(est.marginal_density["LaplaceApproximation"] - m.laplace)
            @test laplace_gap <= 1e-6
            # the log posterior kernel at the loaded mode, with MATLAB's default riccati_tol = 1e-6
            # (MATLAB's runs use its defaults; set here explicitly, so that the check holds whatever
            # Dynare.jl's default is), and with the full Kalman filter (riccati_tol = -1)
            varobs = context.work.observed_variables
            observations = D.get_transposed_data!(context, joinpath(tmp, "usmodel_data.csv"), D.EstimationOptions().data,
                                                  varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 230)
            θ = collect(Float64, est.posterior_mode)
            mfsw_set_riccati_tol!(context, -1.0)
            lp_full = D.DSGELogPosteriorDensity(context, observations, varobs)(θ)
            mfsw_set_riccati_tol!(context, 1e-6)
            lp = D.DSGELogPosteriorDensity(context, observations, varobs)(θ)
            lp_gap = abs(lp - m.logpost)
            @test lp_gap <= 1e-6
            laplace = D.laplace_approximation(est.posterior_mode_covariance, -lp)
            @test abs(laplace - m.laplace) <= 1e-6
            @printf("  %-9s  covariance gap %.1e, Laplace gap %.1e, log posterior kernel gap %.1e (riccati_tol = -1 and 1e-6 differ by %.1e)\n",
                    case, gap, laplace_gap, lp_gap, abs(lp - lp_full))
        end

        @testset "MATLAB mode file with a mode search: the starting point" begin
            names_m = fx[("partial_start", "names")]
            start_m = mfsw_num.(fx[("partial_start", "start")])
            modfile = mfsw_write_mod(tmp, "sw_partial", ", mode_compute=0")
            context = cd(() -> dynare(modfile, "stoponerror"), tmp)
            ep = context.work.estimated_parameters
            perm = D.matlab_parameter_order(ep)
            names = D.matlab_parameter_name.(D.get_parameter_names(ep))
            @test names[perm] == names_m
            mf = D.read_mode_file(D.resolve_mode_file("sw_partial_mode", tmp))
            x0 = D.get_initial_value_or_mean(context = context)
            # in MATLAB's order, as the estimation command calls it
            start, invhess = D.check_mode_file(x0[perm], names[perm], mf, 5; display = false)
            @test invhess === nothing
            in_file = [n in mf.parameter_names for n in names[perm]]
            @test count(in_file) == 8
            # the values in the file are copied; the others are the initial values or prior means
            @test start[in_file] == start_m[in_file]
            @test maximum(abs.(start[.!in_file] .- start_m[.!in_file])) <= 1e-12
            # as MATLAB: with mode_compute = 0 every estimated parameter must be in the file
            @test_throws ErrorException D.check_mode_file(x0[perm], names[perm], mf, 0; display = false)
        end

        @testset "Dynare.jl saved context as mode file" begin
            # the run of the case as_saved (mode_compute = 0 from MATLAB's file) saved its context in
            # sw_as_saved/output/sw_as_saved.jls (no mode search here: newrat on this model takes
            # minutes and its end point depends on the path, see ../newrat_sw2007)
            est1 = contexts["as_saved"].results.model_results[1].estimation
            saved = joinpath(tmp, "sw_as_saved", "output", "sw_as_saved.jls")
            @test isfile(saved)
            @test D.resolve_mode_file("sw_as_saved", tmp) == saved
            modfile = mfsw_write_mod(tmp, "sw_from_jl", ", mode_compute=0, mode_file='sw_as_saved'")
            second = cd(() -> dynare(modfile, "stoponerror"), tmp)
            est2 = second.results.model_results[1].estimation
            @test est2.posterior_mode == est1.posterior_mode
            @test est2.posterior_mode_covariance == est1.posterior_mode_covariance
            @test abs(est2.marginal_density["LaplaceApproximation"] - est1.marginal_density["LaplaceApproximation"]) <= 1e-10
        end
    end
end
