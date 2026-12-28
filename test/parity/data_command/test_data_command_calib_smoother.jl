# Parity test: calib_smoother after the command data(file = ...), against MATLAB Dynare 7.2 (README.md here; the cases
# toy_calib_smoother* of cases.txt).
using Dynare
using Dynare.Printf: @printf
using Test

include("data_command_testlib.jl")

@testset verbose = true "data command and calib_smoother (MATLAB Dynare 7.2)" begin
    fx = dc_fixtures()
    tmp = mktempdir()
    dc_inputs(tmp)
    @testset "$name" for (name, statements) in dc_cases()
        occursin("calib_smoother", name) || continue
        dc_write_case(tmp, name, statements)
        if haskey(fx, (name, "error", ""))
            @test occursin(DC_ERRORS[name], dc_error(tmp, name))
            continue
        end
        c = dc_dynare(tmp, name)
        # the options first_obs and nobs of calib_smoother don't change the sample
        @test dc_dates(c) == ["1911Y", "1960Y", "50"]
        s = c.results.model_results[1].estimation.smoother
        for (quantity, x) in ("smoothed_variables" => s.smoothed_variables[:, findfirst(==("yg"), s.endogenous_names)],
                              "smoothed_shocks" => s.smoothed_shocks[:, 1])
            m = dc_numbers(fx, name, quantity, quantity == "smoothed_shocks" ? "e" : "yg")
            @test length(x) == length(m)
            g = length(x) == length(m) ? maximum(dc_gaps(x, m)) : Inf
            @printf("  %-32s %s: largest gap %.1e\n", name, quantity, g)
            @test g <= DC_TOL
        end
    end
end
