# Parity test: occbin_write_regimes and smoother2histval on the NKM model against MATLAB Dynare 7.2
# (make_tools_fixtures.m; README.md here, "occbin_write_regimes" and "smoother2histval").
# occbin_write_regimes writes CSV instead of MATLAB's XLS: the rows are compared as text with the
# fixtures (MATLAB's sheet read back). smoother2histval: the initial conditions to 1e-9 relative,
# then a stoch_simul simulation that starts from them.
using Dynare
using CSV
using LinearAlgebra
using Test

const OCCBIN_TOOLS_DIR = @__DIR__

occbin_tools_rows(path) = [l for l in readlines(path) if !startswith(l, "#")]

@testset "occbin_write_regimes and smoother2histval (MATLAB Dynare 7.2)" begin
    D = Dynare
    gap(j, m) = abs(j - m) / max(1.0, abs(m))
    mktempdir() do dir
        for f in ("NKM_common.inc", "nkm_data.csv", "nkm_pkf_smoother_write_regimes.mod", "nkm_solver_write_regimes.mod",
                  "nkm_pkf_smoother_histval.mod", "nkm_pkf_smoother_histval_last.mod", "nkm_pkf_smoother_histval_invars.mod",
                  "nkm_pkf_smoother_histval_outfile.mod", "nkm_pkf_smoother_histval_stoch_simul.mod")
            cp(joinpath(OCCBIN_TOOLS_DIR, f), joinpath(dir, f))
        end
        cp(joinpath(OCCBIN_TOOLS_DIR, "full_7.2", "NKM_mh_mode_saved.mat"), joinpath(dir, "NKM_mh_mode_saved.mat"))
        run(name) = cd(() -> dynare(joinpath(dir, name * ".mod"), "stoponerror"), dir)

        @testset "occbin_write_regimes" begin
            for (model, files) in (("nkm_pkf_smoother_write_regimes",
                                    ("nkm_pkf_smoother_write_regimes_occbin_regimes" => "pkf_smoother_occbin_regimes",
                                     "nkm_regimes_named" => "pkf_smoother_nkm_regimes_named",
                                     "nkm_regimes_periods10" => "pkf_smoother_nkm_regimes_periods10")),
                                   ("nkm_solver_write_regimes",
                                    ("nkm_solver_write_regimes_occbin_regimes" => "solver_occbin_regimes",
                                     "nkm_solver_regimes_named" => "solver_nkm_solver_regimes_named",
                                     "nkm_solver_regimes_periods10" => "solver_nkm_solver_regimes_periods10")))
                run(model)
                for (written, fixture) in files
                    path = joinpath(dir, model, "output", written * ".csv")
                    @test isfile(path)
                    @test readlines(path) == occbin_tools_rows(joinpath(OCCBIN_TOOLS_DIR, "fixtures_write_regimes_$fixture.csv"))
                end
            end
            # the int2str spacing of entries with several digits (MATLAB: int2str([1 5 12]))
            @test D.matlab_int2str([1, 5, 12]) == "1   5  12"
            @test D.matlab_int2str([0, 1, 0]) == "0  1  0"
        end

        @testset "smoother2histval" begin
            for (model, fixture) in (("nkm_pkf_smoother_histval", "fixtures_histval.csv"),
                                     ("nkm_pkf_smoother_histval_last", "fixtures_histval_last.csv"),
                                     ("nkm_pkf_smoother_histval_invars", "fixtures_histval_invars.csv"))
                context = run(model)
                @test context.modfileinfo.has_histval
                fx = CSV.File(joinpath(OCCBIN_TOOLS_DIR, fixture); comment = "#", stringtype = String)
                endo = String.(D.get_endogenous(context.symboltable))
                exo = String.(D.get_exogenous(context.symboltable))
                h = context.work.histval
                @test size(h) == (1, length(endo) + length(exo))
                g = 0.0
                for r in fx
                    col = r.field == "endo_histval" ? findfirst(==(r.variable), endo) : length(endo) + findfirst(==(r.variable), exo)
                    g = max(g, gap(h[r.lag_position, col], r.value))
                end
                @test count(r -> r.field == "endo_histval", fx) == length(endo)
                @test count(r -> r.field == "exo_histval", fx) == length(exo)
                @test g <= 1e-9
                println("  $model: histval gap $g")
            end
            # outfile: MATLAB saves a dseries for histval_file, which Dynare.jl can't read yet
            err = try
                run("nkm_pkf_smoother_histval_outfile")
                nothing
            catch e
                sprint(showerror, e)
            end
            @test err !== nothing && occursin("outfile option is not supported yet", err)

            # a stoch_simul simulation after smoother2histval(period = 42) starts from it: period 1 is
            # ys + A (histval - ys) + B e_1 (MATLAB's stoch_simul.m, tools_checks.txt), here with
            # Dynare.jl's own random shock e_1, so the check is that this holds for some e_1
            context = run("nkm_pkf_smoother_histval_stoch_simul")
            model = context.models[1]
            results = context.results.model_results[1]
            sim = results.simulations[end].data
            y = Matrix(sim)
            ys = results.trends.endogenous_steady_state
            fx = CSV.File(joinpath(OCCBIN_TOOLS_DIR, "fixtures_histval.csv"); comment = "#", stringtype = String)
            endo = String.(D.get_endogenous(context.symboltable))
            histval = [only(r.value for r in fx if r.field == "endo_histval" && r.variable == v) for v in endo]
            @test maximum(gap.(y[1, :], histval)) <= 1e-9
            A = zeros(model.endogenous_nbr, model.endogenous_nbr)
            B = zeros(model.endogenous_nbr, model.exogenous_nbr)
            D.make_A_B!(A, B, model, results)
            z = y[2, :] - ys - A * (histval - ys)
            e = B \ z
            @test maximum(abs.(B * e - z)) <= 1e-12
        end
    end
end
