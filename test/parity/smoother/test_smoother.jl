# Parity test: the classical smoother of the estimation command (option smoother), against MATLAB
# Dynare 7.2. Fixtures, tolerances and how to regenerate them: README.md here.
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const SMOOTHER_DIR = @__DIR__
const SMOOTHER_FS2000 = joinpath(SMOOTHER_DIR, "..", "fs2000_likelihood")

# a copy of fs2000_rho005.mod in `tmp` with these estimation options added, and MATLAB's
# `options_.riccati_tol = -1;` before the estimation command (the full Kalman filter in every period),
# as make_fixtures.m writes its copies (there in a verbatim block)
function smoother_fs2000_mod(tmp, name, options)
    text = read(joinpath(SMOOTHER_FS2000, "fs2000_rho005.mod"), String)
    replic = occursin("mh_replic", options) ? "" : "mh_replic=0, "
    text = replace(text, "estimation(" => "options_.riccati_tol = -1;\nestimation(")
    write(joinpath(tmp, name * ".mod"), replace(text, "mh_replic=0," => replic * options * ","))
    return joinpath(tmp, name * ".mod")
end

# largest |Julia - MATLAB| / max(1, |MATLAB|) of each oo_ field
function smoother_gaps(s, fx)
    idx = Dict(n => i for (i, n) in enumerate(s.endogenous_names))
    xidx = Dict(n => i for (i, n) in enumerate(s.exogenous_names))
    gap = Dict{String, Float64}()
    for r in fx
        f = r.field
        v = f == "SmoothedVariables" ? s.smoothed_variables[r.period, idx[r.name]] :
            f == "UpdatedVariables" ? s.updated_variables[r.period, idx[r.name]] :
            f == "FilteredVariables" ? s.filtered_variables[r.period, idx[r.name]] :
            f == "SmoothedShocks" ? s.smoothed_shocks[r.period, xidx[r.name]] :
            f == "FilteredVariablesKStepAhead" && r.step in s.filter_step_ahead ?
                s.filtered_variables_k_step_ahead[findfirst(==(r.step), s.filter_step_ahead), idx[r.name], r.period] :
            f == "State_uncertainty" && s.state_uncertainty !== nothing ?
                s.state_uncertainty[idx[r.name], idx[r.name2], r.period] :
            nothing
        v === nothing && continue
        gap[f] = max(get(gap, f, 0.0), abs(v - r.value) / max(1.0, abs(r.value)))
    end
    return gap
end

@testset "smoother parity (MATLAB Dynare 7.2)" begin
    D = Dynare
    fx = CSV.File(joinpath(SMOOTHER_DIR, "fixtures_fs2000.csv"); comment = "#", stringtype = String,
                  types = Dict(:value => Float64, :name => String, :name2 => String))
    mktempdir() do tmp
        cp(joinpath(SMOOTHER_FS2000, "fs2000_data.csv"), joinpath(tmp, "fs2000_data.csv"))
        cp(joinpath(SMOOTHER_DIR, "..", "mode_file", "fs2000_rho005_mode.mat"), joinpath(tmp, "fs2000_rho005_mode.mat"))

        @testset "fs2000_rho005 at MATLAB's mode" begin
            modfile = smoother_fs2000_mod(tmp, "fs2000_smoother",
                "mode_compute=0, mode_file=fs2000_rho005_mode, smoother, consider_all_endogenous, filter_step_ahead=[1:3]")
            context = cd(() -> dynare(modfile, "stoponerror"), tmp)
            s = context.results.model_results[1].estimation.smoother
            # every variable MATLAB stores is there
            @test issubset(Set(r.name for r in fx if r.field == "SmoothedVariables"), Set(s.endogenous_names))
            @test s.filter_step_ahead == [1, 2, 3]
            @test size(s.filtered_variables_k_step_ahead) == (3, length(s.endogenous_names), 192 + 3)
            gaps = smoother_gaps(s, fx)
            for f in ("SmoothedVariables", "UpdatedVariables", "FilteredVariables",
                      "FilteredVariablesKStepAhead", "SmoothedShocks")
                @test gaps[f] <= 1e-9
                @printf("  %-28s gap %.1e\n", f, gaps[f])
            end
            # also in the model results (used by forecasts): smoothed variables and shocks
            @test size(context.results.model_results[1].smoother) == (192, length(s.endogenous_names) + length(s.exogenous_names))
        end

        @testset "smoothed_state_uncertainty" begin
            # needs the KalmanFilterTools fork of [sources]: 0.1.6 computed Var(y_t | all data)
            # with N_t instead of N_{t-1} (0.31 against MATLAB's 1.1e-4 for k in period 192)
            modfile = smoother_fs2000_mod(tmp, "fs2000_uncertainty",
                "mode_compute=0, mode_file=fs2000_rho005_mode, smoother, consider_all_endogenous, smoothed_state_uncertainty")
            context = cd(() -> dynare(modfile, "stoponerror"), tmp)
            s = context.results.model_results[1].estimation.smoother
            n = length(s.endogenous_names)
            @test size(s.state_uncertainty) == (n, n, 192)
            gap = smoother_gaps(s, fx)["State_uncertainty"]
            @test gap <= 1e-9
            @printf("  %-28s gap %.1e\n", "State_uncertainty", gap)
        end

        @testset "smoother_redux" begin
            # the smoother on the restricted state vector (observed and lagged variables), the other
            # variables reconstructed (DsgeSmoother.m's redux branch): fixtures_fs2000_redux.csv,
            # and the full run within 1e-12 (MATLAB's redux and full runs agree to 1.4e-13, redux_checks.txt)
            fr = CSV.File(joinpath(SMOOTHER_DIR, "fixtures_fs2000_redux.csv"); comment = "#", stringtype = String,
                          types = Dict(:value => Float64, :name => String, :name2 => String))
            modfile = smoother_fs2000_mod(tmp, "fs2000_redux",
                "mode_compute=0, mode_file=fs2000_rho005_mode, smoother, smoother_redux, consider_all_endogenous, filter_step_ahead=[1:3], smoothed_state_uncertainty")
            context = cd(() -> dynare(modfile, "stoponerror"), tmp)
            s = context.results.model_results[1].estimation.smoother
            gaps = smoother_gaps(s, fr)
            @test Set(keys(gaps)) == Set(r.field for r in fr)
            for (f, g) in sort(collect(gaps))
                @test g <= 1e-9
                @printf("  redux %-28s gap %.1e\n", f, g)
            end
            modfile = smoother_fs2000_mod(tmp, "fs2000_noredux",
                "mode_compute=0, mode_file=fs2000_rho005_mode, smoother, consider_all_endogenous, filter_step_ahead=[1:3], smoothed_state_uncertainty")
            full = cd(() -> dynare(modfile, "stoponerror"), tmp).results.model_results[1].estimation.smoother
            for (a, b) in ((s.smoothed_variables, full.smoothed_variables), (s.updated_variables, full.updated_variables),
                           (s.filtered_variables_k_step_ahead, full.filtered_variables_k_step_ahead),
                           (s.smoothed_shocks, full.smoothed_shocks), (s.state_uncertainty, full.state_uncertainty))
                @test maximum(abs.(a .- b)) <= 1e-12
            end
        end

        @testset "where the smoother runs" begin
            # without the smoother option, as MATLAB (frequentist_smoother): at the mode
            modfile = smoother_fs2000_mod(tmp, "fs2000_default", "mode_compute=0, mode_file=fs2000_rho005_mode")
            context = cd(() -> dynare(modfile, "stoponerror"), tmp)
            s = context.results.model_results[1].estimation.smoother
            @test s !== nothing && isempty(s.filter_step_ahead)
            @test smoother_gaps(s, fx)["SmoothedVariables"] <= 1e-9
            # mode_compute = 0 without a mode file: the smoother at the initial values, then stop
            modfile = smoother_fs2000_mod(tmp, "fs2000_initial", "mode_compute=0, smoother, consider_all_endogenous")
            context = cd(() -> dynare(modfile, "stoponerror"), tmp)
            @test context.results.model_results[1].estimation.smoother !== nothing
            @test isempty(context.results.model_results[1].estimation.posterior_mode)
            # the posterior smoother (with an MCMC; ported 2026-12-20, parity on NKM in
            # ../occbin_nkm/test_occbin_smoother_mcmc.jl): it runs at the kept draws, and the
            # classical smoother doesn't run after it
            modfile = smoother_fs2000_mod(tmp, "fs2000_mcmc",
                "mode_compute=0, mode_file=fs2000_rho005_mode, smoother, mh_replic=10")
            context = cd(() -> dynare(modfile, "stoponerror"), tmp)
            est = context.results.model_results[1].estimation
            @test est.smoother === nothing
            ps = est.posterior_smoother
            @test ps isa Dynare.PosteriorSmootherResults && size(ps.draws, 1) == 10 && all(ps.successful)
            @test size(ps.smoothed_variables.mean) == (192, length(ps.endogenous_names))
            @test all(isfinite, ps.smoothed_variables.mean)
        end
    end
end
