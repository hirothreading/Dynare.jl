# The datafile option as MATLAB Dynare 7.2 reads it (matlab/utilities/dataset/makedataset.m and
# load_mat_file_data_legacy.m): .csv and .mat files (MAT v5 and v7.3), a name without extension
# looked up among m, mat, csv, xls, xlsx; the observed variables of a .mat file matched by name.
using Dynare
using CSV
using Test

@testset "datafile (.csv, .mat, no extension)" begin
    D = Dynare
    # the observations of `variables`, columns in that order (looked up by name)
    columns(aat, variables) = hcat([Matrix(aat)[:, findfirst(==(Symbol(v)), D.column_labels(aat))] for v in variables]...)
    nkm = joinpath(@__DIR__, "parity", "occbin_nkm")
    mktempdir() do dir
        cp(joinpath(nkm, "nkm_data.csv"), joinpath(dir, "nkm_data.csv"))
        cp(joinpath(nkm, "full_7.2", "dataobsfile.mat"), joinpath(dir, "dataobsfile.mat"))
        varobs = ["yg", "inom", "pi"]

        @testset "lookup of the file" begin
            cd(dir) do
                @test D.resolve_datafile("nkm_data") == "nkm_data.csv"
                @test D.resolve_datafile("dataobsfile") == "dataobsfile.mat"
                @test D.resolve_datafile("nkm_data.csv") == "nkm_data.csv"
                @test D.resolve_datafile(joinpath(dir, "dataobsfile")) == joinpath(dir, "dataobsfile.mat")
                msg(f) = try
                    f()
                    ""
                catch e
                    sprint(showerror, e)
                end
                @test occursin("can't find a datafile", msg(() -> D.resolve_datafile("no_such_data")))
                # two candidates, as makedataset.m: an error asking for an extension
                cp("nkm_data.csv", "both.csv")
                cp("dataobsfile.mat", "both.mat")
                @test occursin("more than one candidate", msg(() -> D.resolve_datafile("both")))
                # formats MATLAB reads that Dynare.jl doesn't: a clear error
                for ext in ("m", "xls", "xlsx")
                    write("other.$ext", "")
                    @test occursin("only .csv and .mat data files are supported", msg(() -> D.resolve_datafile("other.$ext")))
                    @test occursin("only .csv and .mat data files are supported", msg(() -> D.resolve_datafile("other")))
                    rm("other.$ext")
                end
                # a .mat file without one of the observed variables
                @test occursin("not contained in the dataset", msg(() -> D.read_datafile("dataobsfile.mat", ["yg", "nope"])))
            end
        end

        @testset "NKM: the v7.3 .mat file and the CSV give the same data, likelihood and smoother" begin
            csv = D.read_datafile(joinpath(dir, "nkm_data.csv"), varobs)
            mat = D.read_datafile(joinpath(dir, "dataobsfile"), varobs)
            @test size(mat) == size(csv)
            @test columns(mat, varobs) == columns(csv, varobs)
            for file in ("NKM_common.inc", "nkm_pkf_smoother.mod")
                cp(joinpath(nkm, file), joinpath(dir, file))
            end
            cp(joinpath(nkm, "full_7.2", "NKM_mh_mode_saved.mat"), joinpath(dir, "NKM_mh_mode_saved.mat"))
            text = read(joinpath(dir, "nkm_pkf_smoother.mod"), String)
            write(joinpath(dir, "nkm_matdata.mod"), replace(text, "datafile='nkm_data.csv'" => "datafile=dataobsfile"))
            @test occursin("datafile=dataobsfile", read(joinpath(dir, "nkm_matdata.mod"), String))
            c_csv = cd(() -> dynare(joinpath(dir, "nkm_pkf_smoother.mod"), "stoponerror"), dir)
            c_mat = cd(() -> dynare(joinpath(dir, "nkm_matdata.mod"), "stoponerror"), dir)
            r_csv = c_csv.results.model_results[1]
            r_mat = c_mat.results.model_results[1]
            @test r_mat.estimation.marginal_density["LaplaceApproximation"] ==
                  r_csv.estimation.marginal_density["LaplaceApproximation"]
            θ = r_csv.estimation.posterior_mode
            obs(c, f) = D.get_transposed_data!(c, joinpath(dir, f), D.EstimationOptions().data, varobs,
                                               D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
            o_csv = obs(c_csv, "nkm_data.csv")
            o_mat = obs(c_mat, "dataobsfile")
            @test o_mat == o_csv
            @test D.occbin_pkf_loglikelihood(θ, c_mat, o_mat) == D.occbin_pkf_loglikelihood(θ, c_csv, o_csv)
            s_csv = r_csv.estimation.smoother
            s_mat = r_mat.estimation.smoother
            @test s_mat.smoothed_variables == s_csv.smoothed_variables
            @test s_mat.smoothed_shocks == s_csv.smoothed_shocks
            @test s_mat.updated_variables == s_csv.updated_variables
            @test s_mat.filtered_variables_k_step_ahead == s_csv.filtered_variables_k_step_ahead
            @test s_mat.state_uncertainty == s_csv.state_uncertainty
        end
    end

    @testset "SW2007: the v5 .mat file and the CSV give the same observations" begin
        sw = joinpath(@__DIR__, "parity", "sw2007")
        varobs = ["dy", "dc", "dinve", "labobs", "pinfobs", "dw", "robs"]
        csv = D.read_datafile(joinpath(sw, "usmodel_data.csv"), varobs)
        mat = D.read_datafile(joinpath(@__DIR__, "models", "DSGE_mod", "Smets_Wouters_2007", "usmodel_data.mat"), varobs)
        @test D.column_labels(mat) == Symbol.(varobs)
        @test size(columns(mat, varobs)) == (230, 7)
        @test columns(mat, varobs) == columns(csv, varobs)
        # without variables, all the series of the .mat file
        all_series = D.read_datafile(joinpath(@__DIR__, "models", "DSGE_mod", "Smets_Wouters_2007", "usmodel_data.mat"))
        @test issubset(Symbol.(varobs), Set(D.column_labels(all_series)))
    end
end
