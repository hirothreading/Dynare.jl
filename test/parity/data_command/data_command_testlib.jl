# Helpers of test_data_command.jl and test_data_command_calib_smoother.jl.
if !@isdefined(DC_DIR)     # both test files may run in one session
const DC_DIR = @__DIR__
const DC_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

# part of Dynare.jl's message in the cases that are errors in both programs
const DC_ERRORS = Dict(
    "toy_last_and_nobs_inconsistent" => "Options last_obs (0020), first_obs (0011) and nobs (12) are not consistent!",
    "toy_last_beyond" => "cannot be greater than the last date in the dataset",
    "toy_nobs_beyond" => "cannot be greater than the last date in the dataset",
    "toy_first_before" => "cannot be less than the first date in the dataset",
    "toy_last_before_first" => "is before first_obs",
    "toy_frequency" => "doesn't have the frequency of the dates of the file",
    "toy_no_file" => "I can't find file no_such_file.csv",
    "toy_no_file_no_extension" => "I can't find a datafile no_such_file (with allowed extension m, mat, csv, xls or xlsx)",
    "toy_datafile_too" => "You cannot simultaneously use the data command and the datafile option",
    "toy_datafile_before" => "You cannot simultaneously use the data command and the datafile option",
    "toy_series_unknown" => "option series = no_such_series is not supported",
    "toy_calib_smoother_datafile" => "You cannot simultaneously use the data command and the datafile option",
    "toy_bvar" => "the datafile option is missing",
)
# the cases that MATLAB runs and Dynare.jl refuses, and the reverse (last_obs with nobs: tested on its own)
const DC_JULIA_ERRORS = Dict(
    "toy_xls_options" => "is not supported yet",
    "toy_trend_first_obs" => "first_obs after a data command, with trends or heteroskedastic_filter, is not supported yet",
    "toy_trend_datafile_dated" => "with deterministic or observation trends and a data file with dates",
    "toy_last_and_nobs" => "",
)
end

dc_table(file) = [split(l, '|') for l in eachline(joinpath(DC_DIR, file)) if !isempty(l) && !startswith(l, "#")]
dc_cases() = [String(r[1]) => String(r[2]) for r in dc_table("cases.txt")]
dc_write_case(tmp, name, statements) =
    write(joinpath(tmp, name * ".mod"), "@#include \"toy_common.inc\"\n" *
          replace(statements, "EST" => "mode_compute=0, mh_replic=0, plot_priors=0, nograph") * "\n")

# fixtures.csv: (run, quantity, name) => values (text)
function dc_fixtures()
    fx = Dict{Tuple{String, String, String}, Vector{String}}()
    for line in eachline(joinpath(DC_DIR, "fixtures.csv"))
        startswith(line, "#") && continue
        f = String.(split(line, ','))
        fx[(f[1], f[2], f[3])] = f[4:end]
    end
    return fx
end
dc_numbers(fx, run, quantity, name) = parse.(Float64, fx[(run, quantity, name)])
dc_gaps(julia, matlab) = abs.(julia .- matlab) ./ max.(1.0, abs.(matlab))

# the inputs that run_matlab.sh copies
function dc_inputs(tmp)
    for f in readdir(DC_DIR)
        (splitext(f)[2] in (".mod", ".inc") || f in ("usmodel_dated.csv", "nkm_dated.csv", "nkm_dseries.m")) &&
            cp(joinpath(DC_DIR, f), joinpath(tmp, f))
    end
    parity = joinpath(DC_DIR, "..")
    for f in (joinpath("sw2007", "sw2007_common.inc"), joinpath("sw2007", "usmodel_data.csv"), joinpath("sw2007", "usmodel_mode.mat"),
              joinpath("..", "models", "DSGE_mod", "Smets_Wouters_2007", "usmodel_data.mat"),
              joinpath("occbin_nkm", "NKM_common.inc"), joinpath("occbin_nkm", "nkm_data.csv"))
        cp(joinpath(parity, f), joinpath(tmp, basename(f)))
    end
end

dc_dynare(tmp, name) = cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp)
# the message of the error of a run ("" if there is none)
function dc_error(tmp, name)
    try
        dc_dynare(tmp, name)
        return ""
    catch e
        return sprint(showerror, e)
    end
end

# a period as MATLAB writes it
function dc_date(d)
    d isa Int && return "$(d)Y"     # undated data: MATLAB's dates are 1Y, 2Y, ...
    d isa Dynare.ExtendedDates.DaySE && return string(d)
    letter = Dict(Dynare.ExtendedDates.YearSE => "Y", Dynare.ExtendedDates.SemesterSE => "S", Dynare.ExtendedDates.QuarterSE => "Q",
                  Dynare.ExtendedDates.MonthSE => "M", Dynare.ExtendedDates.WeekSE => "W")[typeof(d)]
    y = Dynare.ExtendedDates.Dates.year(d)
    return letter == "Y" ? "$(y)Y" : "$y$letter$(Dynare.ExtendedDates.subperiod(d))"
end
dc_dates(t::Dynare.AxisArrayTable) = (l = Dynare.row_labels(t); [dc_date(l[1]), dc_date(l[end]), string(length(l))])
dc_dates(c) = dc_dates(c.work.data)

# the parameters of the fixture, in Dynare.jl's order
function dc_point(c, fx, run)
    names = Dynare.matlab_parameter_name.(Dynare.get_parameter_names(c.work.estimated_parameters))
    return [only(dc_numbers(fx, run, "param", n)) for n in names]
end

# the observations of the run, variable × period
function dc_observations(c)
    varobs = c.work.observed_variables
    e = Dynare.EstimationOptions()
    return Dynare.get_transposed_data!(c, "", c.work.data, varobs, e.first_obs, e.last_obs, 0)
end

function dc_loglik(c, θ = Dynare.get_initial_value_or_mean(context = c))
    D = Dynare
    observations = dc_observations(c)
    isempty(c.work.occbin.constraints) || return D.occbin_pkf_loglikelihood(θ, c, observations)
    return D.loglikelihood(θ, c, observations, D.SSWs(c, observations, c.work.observed_variables))
end

# the sample and the log likelihood of a run
function dc_compare_sample(c, fx, run)
    @test dc_dates(c) == fx[(run, "dates", "")]
    m = only(dc_numbers(fx, run, "loglik", ""))
    j = dc_loglik(c, dc_point(c, fx, run))
    g = only(dc_gaps(j, m))
    @printf("  %-24s %s to %s, log likelihood gap %.1e\n", run, dc_dates(c)[1:2]..., g)
    @test g <= DC_TOL
end

# the decomposition of y
function dc_compare_decomposition(sd, z, fx, run, quantity)
    i = findfirst(==("y"), isempty(sd.i_var) ? sd.endogenous_names : sd.endogenous_names[sd.i_var])
    g = 0.0
    for (k, name) in enumerate(vcat(sd.exogenous_names, ["initial_values", "smoothed"]))
        m = dc_numbers(fx, run, quantity, "y:" * name)
        @test length(m) == size(z, 3)
        length(m) == size(z, 3) && (g = max(g, maximum(dc_gaps(z[i, k, :], m))))
    end
    @printf("  %-24s %s: largest gap %.1e\n", run, quantity, g)
    @test g <= DC_TOL
end
