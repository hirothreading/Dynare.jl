# The phase 1 target: Dynare 7.2's own NKM.mod (full_7.2/, unchanged) runs in Dynare.jl with only
# its inline MATLAB code removed, with datafile=dataobsfile (the v7.3 .mat file) and
# mode_file=NKM_mh_mode_saved, and the results of its estimations equal MATLAB's fixtures
# (README.md here). Lines removed from NKM.mod (numbers of the unchanged file; each is checked
# below before it is removed):
#   3          options_.TeX=1;
#   6          options_.occbin.smoother.debug=1;   (MATLAB: no effect on the results here,
#              smoother_checks.txt (iii))
#   17         occbin.plot_regimes(...)
#   21-31      [forecast, error_flag] = occbin.forecast(...), options_.occbin.forecast.*, figure/subplot/plot
#   34-48      t0=42; options_.occbin.irf.*; oo_.occbin.irfs = occbin.irf(...); var_list_ = ...;
#              options_.occbin.plot_irf.*; options_.irf=40; occbin.plot_irfs(...)
#   49         oo0=oo_;
#   57-93      the for ... end loops that compare the smoother_redux run with the first one (this
#              test makes the same comparisons in Julia, below)
#   96         options_.smoother_redux=false;   (Dynare.jl's estimation options don't persist from
#              one command to the next, so the next estimation has no smoother_redux anyway)
#   113-128    figure/subplot/plot/legend
#   137-138    write_latex_dynamic_model; collect_latex_files;   (LaTeX output: out of scope)
#   139-143    [status, cmdout]=system(['pdflatex ...']) and its if ... end
# Everything else (occbin_setup, the five estimation commands, smoother2histval,
# occbin_write_regimes) runs. Tolerance: 1e-9 relative, regimes exactly; NKM.mod's own redux check
# 1e-10 absolute.
using Dynare
using CSV
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const NKM_FULL_DIR = @__DIR__

const NKM_FULL_STRIPPED = vcat(3, 6, 17, 21:31, 34:49, 57:93, 96, 113:128, 137:143)

function nkm_full_text(last_line = typemax(Int))
    lines = readlines(joinpath(NKM_FULL_DIR, "full_7.2", "NKM.mod"))
    @assert length(lines) == 143 "NKM.mod is not the unchanged 7.2 file"
    # what is removed is MATLAB code, not Dynare statements
    removed = strip.(lines[NKM_FULL_STRIPPED])
    @assert all(l -> isempty(l) || startswith(l, "options_.") || startswith(l, "occbin.") || startswith(l, "[forecast") ||
                     startswith(l, "figure") || startswith(l, "subplot") || startswith(l, "plot") ||
                     startswith(l, "legend") || startswith(l, "t0=") || startswith(l, "oo_.occbin.irfs") ||
                     startswith(l, "var_list_") || startswith(l, "//") || startswith(l, "oo0=") ||
                     startswith(l, "for ") || startswith(l, "mer(") || startswith(l, "end") || startswith(l, "if ") ||
                     startswith(l, "error(") || startswith(l, "else") || startswith(l, "disp(") ||
                     startswith(l, "write_latex") || startswith(l, "collect_latex") || startswith(l, "[status") ||
                     startswith(l, "cmdout"), removed)
    keep = [k for k in 1:min(last_line, length(lines)) if !(k in NKM_FULL_STRIPPED)]
    return join(lines[keep], "\n") * "\n"
end

nkm_full_gap(j, m) = abs(j - m) / max(1.0, abs(m))

function nkm_full_smoother_gaps(s, lin, laplace, file)
    fx = CSV.File(joinpath(NKM_FULL_DIR, file); comment = "#", stringtype = String,
                  types = Dict(:value => Float64, :name => String, :name2 => String))
    idx = Dict(n => i for (i, n) in enumerate(s.endogenous_names))
    xidx = Dict(n => i for (i, n) in enumerate(s.exogenous_names))
    gap = Dict{String, Float64}()
    for r in fx
        f = r.field
        v = f == "SmoothedVariables" ? s.smoothed_variables[r.period, idx[r.name]] :
            f == "UpdatedVariables" ? s.updated_variables[r.period, idx[r.name]] :
            f == "FilteredVariables" ? s.filtered_variables[r.period, idx[r.name]] :
            f == "SmoothedShocks" ? s.smoothed_shocks[r.period, xidx[r.name]] :
            f == "FilteredVariablesKStepAhead" ? s.filtered_variables_k_step_ahead[r.step, idx[r.name], r.period] :
            f == "State_uncertainty" ? s.state_uncertainty[idx[r.name], idx[coalesce(r.name2, r.name)], r.period] :
            f == "Init_State" ? s.initial_state[idx[r.name]] :
            f == "linear_SmoothedVariables" ? lin.smoothed_variables[r.period, idx[r.name]] :
            f == "linear_UpdatedVariables" ? lin.updated_variables[r.period, idx[r.name]] :
            f == "linear_SmoothedShocks" ? lin.smoothed_shocks[r.period, xidx[r.name]] :
            f == "scalar" ? laplace : error("unexpected field $f")
        gap[f] = max(get(gap, f, 0.0), nkm_full_gap(v, r.value))
    end
    return gap
end

@testset "NKM.mod of Dynare 7.2, inline MATLAB removed (phase 1 target)" begin
    D = Dynare
    mktempdir() do dir
        for f in ("NKM_common.inc", "dataobsfile.mat", "NKM_mh_mode_saved.mat")
            cp(joinpath(NKM_FULL_DIR, "full_7.2", f), joinpath(dir, f))
        end
        run(name, text) = (write(joinpath(dir, name * ".mod"), text); cd(() -> dynare(joinpath(dir, name * ".mod"), "stoponerror"), dir))

        # the first estimation (PKF smoother) and smoother2histval: lines 1 to 20
        ca = run("nkm_full_a", nkm_full_text(20))
        ra = ca.results.model_results[1]
        sa, oa = ra.estimation.smoother, ra.occbin.smoother
        @testset "first estimation: PKF smoother" begin
            gaps = nkm_full_smoother_gaps(sa, oa.linear_smoother, ra.estimation.marginal_density["LaplaceApproximation"],
                                          "fixtures_smoother_pkf.csv")
            for (f, g) in sort(collect(gaps))
                @test g <= 1e-9
                @printf("  NKM.mod est. 1 %-28s gap %.1e\n", f, g)
            end
            rg = CSV.File(joinpath(NKM_FULL_DIR, "fixtures_smoother_regimes.csv"); comment = "#", stringtype = String,
                          types = Dict(:regime => String, :regimestart => String))
            ints(x) = parse.(Int, split(strip(x)))
            final = [D.OccbinRegime([Bool.(ints(r.regime))], [ints(r.regimestart)])
                     for r in sort([r for r in rg if r.run == "pkf" && r.history == "final"], by = r -> r.period)]
            @test oa.regime_history == final
            @test (oa.error_flag, oa.warning_flag) == (0, 0)
        end
        @testset "smoother2histval(period=42)" begin
            fx = CSV.File(joinpath(NKM_FULL_DIR, "fixtures_histval.csv"); comment = "#", stringtype = String)
            endo = String.(D.get_endogenous(ca.symboltable))
            exo = String.(D.get_exogenous(ca.symboltable))
            g = maximum(nkm_full_gap(ca.work.histval[r.lag_position, r.field == "endo_histval" ? findfirst(==(r.variable), endo) :
                                                     length(endo) + findfirst(==(r.variable), exo)], r.value) for r in fx)
            @test g <= 1e-9
        end

        # the second estimation (smoother_redux): lines 1 to 55
        cc = run("nkm_full_c", nkm_full_text(55))
        rc = cc.results.model_results[1]
        sc = rc.estimation.smoother
        @testset "second estimation: smoother_redux" begin
            gaps = nkm_full_smoother_gaps(sc, rc.occbin.smoother.linear_smoother,
                                          rc.estimation.marginal_density["LaplaceApproximation"], "fixtures_smoother_pkf_redux.csv")
            for (f, g) in sort(collect(gaps))
                @test g <= 1e-9
                @printf("  NKM.mod est. 2 %-28s gap %.1e\n", f, g)
            end
            # NKM.mod's own checks (lines 57 to 93): redux against the first run, 1e-10
            @test maximum(abs.(sc.smoothed_variables .- sa.smoothed_variables)) <= 1e-10
            @test maximum(abs.(sc.updated_variables .- sa.updated_variables)) <= 1e-10
            @test maximum(abs.(sc.filtered_variables .- sa.filtered_variables)) <= 1e-10
            @test maximum(abs.(sc.filtered_variables_k_step_ahead .- sa.filtered_variables_k_step_ahead)) <= 1e-10
        end

        # the whole file: the MCMC estimations with the posterior smoother (PKF, then IVF twice) and
        # occbin_write_regimes(smoother)
        t = @elapsed cb = run("nkm_full", nkm_full_text())
        rb = cb.results.model_results[1]
        @testset "the whole file" begin
            ps = rb.estimation.posterior_smoother
            # the last estimation: IVF smoother after an MCMC of 50 draws per chain
            @test ps isa D.PosteriorSmootherResults && size(ps.draws, 1) == 50 && all(ps.successful)
            @test all(isnan, ps.updated_variables.mean) && ps.filtered_variables === nothing
            @test rb.estimation.smoother === nothing
            # occbin_write_regimes(smoother) wrote the regimes of the last OccBin smoother run by
            # an estimation command without MCMC (the second: MATLAB keeps oo_.occbin.smoother from it)
            path = joinpath(dir, "nkm_full", "output", "nkm_full_occbin_regimes.csv")
            @test isfile(path)
            expected = [l for l in readlines(joinpath(NKM_FULL_DIR, "fixtures_write_regimes_pkf_smoother_occbin_regimes.csv"))
                        if !startswith(l, "#")]
            @test readlines(path) == expected
            # smoother2histval's initial condition is still there
            @test cb.work.histval == ca.work.histval
            @printf("  NKM.mod, whole file: %.0f s\n", t)
        end
    end
end
