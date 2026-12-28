# Parity test: the command data(file = ...) against MATLAB Dynare 7.2 (README.md here). The .mod files of this folder and the
# cases of cases.txt run unchanged through dynare(); the sample, the log likelihood on it and what the commands after the
# estimation give are compared with make_fixtures.m's values, and with the run that has the options datafile, first_obs,
# nobs in the estimation command. The cases with calib_smoother are in test_data_command_calib_smoother.jl.
using Dynare
using Dynare.Printf: @printf
using Test

include("data_command_testlib.jl")
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))

@testset verbose = true "data command parity (MATLAB Dynare 7.2)" begin
    fx = dc_fixtures()
    D = Dynare
    tmp = mktempdir()
    dc_inputs(tmp)
    contexts = Dict{String, Any}()

    @testset "$run" for run in ("dc_sw_options", "dc_sw_file", "dc_sw_dated", "dc_sw_ignored", "dc_sw_mat", "dc_sw_datafile_dated",
                                "dc_nkm_options", "dc_nkm_file", "dc_nkm_dated", "dc_nkm_m")
        c = contexts[run] = dc_dynare(tmp, run)
        dc_compare_sample(c, fx, run)
        if haskey(fx, (run, "shock_decomposition", "y:smoothed"))
            sd = c.results.model_results[1].estimation.shock_decomposition
            dc_compare_decomposition(sd, sd.shock_decomposition, fx, run, "shock_decomposition")
        end
        if haskey(fx, (run, "smoothed_variables", "yg"))
            s = c.results.model_results[1].estimation.smoother
            m = dc_numbers(fx, run, "smoothed_variables", "yg")
            j = s.smoothed_variables[:, findfirst(==("yg"), s.endogenous_names)]
            @test length(j) == length(m) && maximum(dc_gaps(j, m)) <= DC_TOL
        end
    end

    @testset "the data command gives the results of the options (bit for bit)" begin
        for (reference, runs) in ("dc_sw_options" => ("dc_sw_file", "dc_sw_dated", "dc_sw_ignored", "dc_sw_datafile_dated"),
                                  "dc_nkm_options" => ("dc_nkm_file", "dc_nkm_dated", "dc_nkm_m")), run in runs
            @test dc_loglik(contexts[run]) == dc_loglik(contexts[reference])
        end
        # conditional_forecast (from the last smoothed values; its draws are random, from the same seed in every run), in
        # MATLAB and in Dynare.jl; its parity test is ../conditional_forecast
        reference = D.conditional_forecast_results(contexts["dc_sw_options"])
        for run in ("dc_sw_file", "dc_sw_dated", "dc_sw_datafile_dated"), v in ("y", "robs", "pinfobs")
            @test fx[(run, "conditional_forecast", v)] == fx[("dc_sw_options", "conditional_forecast", v)]
            @test D.conditional_forecast_results(contexts[run]).cond_mean[v] == reference.cond_mean[v]
        end
    end

    @testset "realtime_shock_decomposition" begin
        # the vintages of the run with the options are MATLAB's
        c = dc_dynare(tmp, "dc_sw_rt_options")
        sd = c.results.model_results[1].estimation.shock_decomposition
        dc_compare_decomposition(sd, sd.realtime_shock_decomposition["pool"], fx, "dc_sw_rt_options", "realtime_pool")
        # after a data command, MATLAB runs the smoother of every vintage on the whole sample (makedataset.m doesn't read
        # options_.nobs then): its pool isn't that of the options. Dynare.jl gives the vintages.
        cd = dc_dynare(tmp, "dc_sw_rt")
        sdd = cd.results.model_results[1].estimation.shock_decomposition
        @test sdd.realtime_shock_decomposition["pool"] == sd.realtime_shock_decomposition["pool"]
        @test sdd.realtime_shock_decomposition["time_39"] == sd.realtime_shock_decomposition["time_39"]
        matlab = dc_numbers(fx, "dc_sw_rt", "realtime_pool", "y:ea")
        @test maximum(dc_gaps(matlab, dc_numbers(fx, "dc_sw_rt_options", "realtime_pool", "y:ea"))) > 1e-3
    end

    @testset "options and errors (cases.txt)" begin
        for (name, statements) in dc_cases()
            occursin("calib_smoother", name) && continue
            # dates in the periods of a heteroskedastic_shocks block: new in Dynare 7.2's preprocessor
            name == "toy_het" && !PP_72 && continue
            @testset "$name" begin
                dc_write_case(tmp, name, statements)
                if haskey(DC_JULIA_ERRORS, name)
                    # MATLAB runs or stops elsewhere: README.md, "Where Dynare.jl differs"
                    @test occursin(DC_JULIA_ERRORS[name], dc_error(tmp, name))
                elseif haskey(fx, (name, "error", ""))
                    @test occursin(DC_ERRORS[name], dc_error(tmp, name))
                elseif name == "toy_unused"
                    # the file is read by the commands that need it
                    @test dc_error(tmp, name) == ""
                else
                    dc_compare_sample(dc_dynare(tmp, name), fx, name)
                end
            end
        end
        # MATLAB stops with an undefined variable when last_obs and nobs are both given (its check of their consistency
        # follows): Dynare.jl uses them
        @test occursin("lastobs", only(fx[("toy_last_and_nobs", "error", "")]))
        c = dc_dynare(tmp, "toy_last_and_nobs")
        @test dc_dates(c) == ["11Y", "20Y", "10"]
    end

    @testset "dates of a data file (date_formats.txt)" begin
        for (name, labels...) in dc_table("date_formats.txt")
            file = joinpath(tmp, "dates_$name.csv")
            write(file, "date,x\n" * join(["$(l),$i\n" for (i, l) in enumerate(labels)]))
            table() = D.read_datafile(file, ["x"])
            if haskey(fx, (name, "file_dates", "x"))
                t = name == "not_contiguous" ? (@test_logs (:warn, r"numbered from the first date") table()) : table()
                @test dc_dates(t) == fx[(name, "file_dates", "x")]
                @test Matrix(t)[:, 1] == [1, 2, 3]
            elseif name in ("word", "monthly_dash")
                @test haskey(fx, (name, "file_error", ""))
                @test_throws "is not a date" table()
            elseif name == "yearly_number"
                # MATLAB: a series named "date" and no dates; Dynare.jl: the years
                @test fx[(name, "file_dates", "date x")] == ["1Y", "3Y", "3"]
                @test dc_dates(table()) == ["1901Y", "1903Y", "3"]
            else
                # MATLAB rejects 1950-Q1; Dynare.jl reads it
                @test name == "quarterly_dash" && haskey(fx, (name, "file_error", ""))
                @test dc_dates(table()) == ["1950Q1", "1950Q3", "3"]
            end
        end
    end
end
