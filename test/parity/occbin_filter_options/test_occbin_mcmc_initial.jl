# Parity test: the smoother after an MCMC with OccBin constraints, a unit root, the diffuse filter and
# smoothed_state_uncertainty: each draw's smoother runs again from a random initial state, drawn from the smoothed state in
# period 0 and its variance. Reference: MATLAB Dynare 7.2 with the N_1 line of missing_DiffuseKalmanSmootherH3_Z.m corrected
# (stock MATLAB's variance of period 0 is wrong, and not even a covariance matrix), with the same parameter draws and the same
# random numbers (initial_state_lib.jl), so every number is deterministic: |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|).
# Fixtures: make_fixtures_mcmc_initial.m; README.md here, "After an MCMC: the random initial state".
using Dynare
using Dynare.Printf: @printf
using Test

include(joinpath(@__DIR__, "initial_state_lib.jl"))

const OMI_DIR = @__DIR__

omi_flat(history) = reduce(vcat, [[length(r.regime[1]); Int.(r.regime[1]); r.regimestart[1]] for r in history])

@testset "OccBin smoother after an MCMC: unit root, diffuse filter, random initial states (MATLAB Dynare 7.2, N_1 line corrected)" begin
    D = Dynare
    pkf = "occbin_setup(likelihood_piecewise_kalman_filter);"
    # the smoother of ivfl is the piecewise one (the likelihood doesn't matter: the draws are MATLAB's); ivf: the inversion filter
    cases = (("full", "full", pkf), ("late", "late", pkf),
             ("ivfl", "late", "occbin_setup(likelihood_inversion_filter, smoother_piecewise_kalman_filter);"),
             ("ivf", "late", "occbin_setup(likelihood_inversion_filter, smoother_inversion_filter);"))
    @testset "$tag" for (tag, data, setup) in cases
        fx = isl_read(joinpath(OMI_DIR, "fixtures_mcmc_initial_$tag.csv"))
        nd = maximum(k[2] for k in keys(fx))
        context, observations, varobs = mktempdir() do dir
            for f in ("nkm_rw.inc", "occopt_rw_$data.csv")
                cp(joinpath(OMI_DIR, f), joinpath(dir, f))
            end
            cp(joinpath(OMI_DIR, "..", "occbin_nkm", "full_7.2", "NKM_mh_mode_saved.mat"), joinpath(dir, "NKM_mh_mode_saved.mat"))
            mod = joinpath(dir, "mi_$tag.mod")
            write(mod, """
                @#include "nkm_rw.inc"
                $setup
                estimation(datafile='occopt_rw_$data.csv', nobs=60, mode_file=NKM_mh_mode_saved, mode_compute=0, mh_replic=0, plot_priors=0, nograph, smoother, consider_all_endogenous, diffuse_filter);
                """)
            context = cd(() -> dynare(mod, "stoponerror"), dir)
            varobs = context.work.observed_variables
            observations = D.get_transposed_data!(context, joinpath(dir, "occopt_rw_$data.csv"), D.EstimationOptions().data,
                                                  varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 60)
            context, observations, varobs
        end
        names = D.matlab_parameter_name.(D.get_parameter_names(context.work.estimated_parameters))
        draws = reduce(vcat, [transpose(vec(isl_matrix(fx[("fixed", b, "param")], names))) for b in 1:nd])
        random = haskey(fx, ("fixed", 1, "V0"))
        stored = [b for b in 1:nd if haskey(fx, ("fixed", b, "smoothed"))]
        @test nd == 10 && stored == (tag in ("full", "late") ? collect(1:10) : [1, 5, 10])
        @test random == (tag != "ivf")       # MATLAB drops smoothed_state_uncertainty with the smoother of the inversion filter
        z = nothing
        if random
            z, gaps = initial_state_z(context, draws, observations, varobs, fx, "fixed")
            for (k, g) in sort!(collect(gaps))
                @test g <= 1e-9
                @printf("  %-4s period 0, %-4s                  gap %.1e\n", tag, k, g)
            end
            # stock MATLAB's variance of period 0 has negative eigenvalues: the singular values are their absolute values
            @test all(<(-1e-5), only(fx[("stock", 0, "min_eigenvalue")]).second)
            @test all(>(-1e-15), only(fx[("fixed", 0, "min_eigenvalue")]).second)
        end
        ps = D.posterior_smoother(context, draws, observations, varobs; filter_step_ahead = [1, 4], state_uncertainty = true,
                                  initial_state_draws = z)
        @test all(ps.successful)
        endo = Dict(n => i for (i, n) in enumerate(ps.endogenous_names))
        exo = Dict(n => i for (i, n) in enumerate(ps.exogenous_names))
        # each draw
        g = Dict{String, Float64}()
        note(k, j, m) = g[k] = max(get(g, k, 0.0), isl_maxgap(j, m))
        for b in 1:nd
            haskey(fx, ("fixed", b, "smoothed")) || continue
            foreach(((n, m),) -> note("smoothed", ps.per_draw.smoothed[:, endo[n], b], m), fx[("fixed", b, "smoothed")])
            foreach(((n, m),) -> note("shocks", ps.per_draw.shocks[:, exo[n], b], m), fx[("fixed", b, "shock")])
            @test omi_flat(ps.per_draw.regimes[b]) == only(fx[("fixed", b, "regimes")]).second
        end
        # posterior statistics of the smoother
        function statistics(variant, k)
            object = startswith(k, "mean_filtered") ? ps.filtered_variables_k_step_ahead[findfirst(==(parse(Int, k[14:end])), ps.filter_step_ahead), :, :] :
                     k == "mean_State_uncertainty" ? reduce(hcat, [[ps.state_uncertainty.mean[i, i, t] for i in 1:length(endo)] for t in axes(ps.state_uncertainty.mean, 3)]) :
                     k == "mean_UpdatedVariables" ? transpose(ps.updated_variables.mean) :
                     k == "mean_Init_State" ? ps.initial_state.mean :
                     k == "mean_SmoothedVariables" ? transpose(ps.smoothed_variables.mean) :
                     k == "var_SmoothedVariables" ? transpose(ps.smoothed_variables.var) :
                     k == "mean_SmoothedShocks" ? transpose(ps.smoothed_shocks.mean) : transpose(ps.smoothed_shocks.var)
            idx = endswith(k, "Shocks") ? exo : endo
            return maximum(isl_maxgap(object[idx[n], :], m) for (n, m) in fx[(variant, 0, k)])
        end
        for k in sort!([k[3] for k in keys(fx) if k[1] == "fixed" && k[2] == 0 && startswith(k[3], r"mean_|var_")])
            g[k] = statistics("fixed", k)
        end
        @test random == haskey(g, "mean_filtered4") == haskey(g, "mean_State_uncertainty")
        for (k, v) in sort!(collect(g))
            @test v <= 1e-9
            @printf("  %-4s %-30s gap %.1e\n", tag, k, v)
        end
        # stock MATLAB at the same draws: the statistics that the wrong variance changes (selected from the fixtures, stock
        # against corrected MATLAB)
        for k in ("mean_SmoothedVariables", "var_SmoothedVariables", "mean_SmoothedShocks", "var_SmoothedShocks")
            changed = maximum(isl_maxgap(s.second, f.second) for (s, f) in zip(fx[("stock", 0, k)], fx[("fixed", 0, k)]))
            gap = statistics("stock", k)
            @printf("  %-4s %-30s gap %.1e with stock MATLAB\n", tag, k, gap)
            if changed > 1e-9
                @test_broken gap <= 1e-9
            else
                @test gap <= 1e-9
            end
            @test random == (changed > 1e-9)
        end
        moved = only(fx[("fixed", 0, "series_moved")]).second
        @printf("  %-4s stock against corrected MATLAB, largest change of a smoothed variable per draw: %.1e to %.1e\n", tag, extrema(moved)...)
        @test random ? all(>(1e-3), moved) : all(iszero, moved)
        if random && tag == "full"
            # numbers of a wrong size are an error, not a failed draw
            @test_throws D.OccbinUnsupportedError D.posterior_smoother(context, draws[1:1, :], observations, varobs; state_uncertainty = true,
                                                                       initial_state_draws = [z[1][1:2, :]])
        end
    end
end
