function display_data(;context=context,
                      datafile = "",  
                      data = AxisArrayTable(AxisArrayTables.AxisArray(Matrix(undef, 0, 0))),
                      detrend = false,
                      first_obs = 1,
                      last_obs =0,
                      moments = true,
                      plot = true,
                      table = false)
    varobs = context.work.observed_variables
    Yorig = get_data(datafile, varobs, start = first_obs, last = last_obs)
    title = "Moments of observed variables"
    data = vcat("Name", varobs)
    data = hcat(data, vcat("Mean", mean(Yorig, dims=2)))
    data = hcat(data, vcat("Stdev", std(Yorig, dims=2)))
    data = hcat(data, vcat("AC", [autocor(Vector{Float64}(Yorig[i, :]), [1]) for i in axes(Yorig, 1)]...))
    dynare_table(data, title, columnheader = true) 
    title = "Observed variables correlation"
    data = reshape(vcat("", varobs), 1, length(varobs) + 1)
    data = vcat(data, hcat(varobs, cor(Yorig', Yorig')))
    dynare_table(data, title, columnheader = true)
    plot_data(Yorig, varobs, context.modfileinfo.modfilepath)
end

function plot_data(data, varobs, modfilepath)
    mkpath("$(modfilepath)/graphs")
    (nbplt, nr, nc, lr, lc, nstar) = pltorg(length(varobs))

    sp = [Plots.plot(showaxis = false, ticks = false, grid = false) for i = 1:nr*nc]

    k = 1
    nfig = 1
    for (i, p) in enumerate(varobs)
        @views sp[k] = Plots.plot(data[i, :], title = p, labels = false)
        k += 1
        if k > nr*nc || i == length(varobs)
            plottitle = "Observed variables"
            nbplt > 1 && (plotttitle = "$plottitle ($nfig)")
            pl = Plots.plot(sp..., layout = (nr, nc), size = (900, 900), plot_title = plottitle)
            graph_display(pl)
            savefig("$(modfilepath)/graphs/ObservedVariables$(nfig).png")
            k = 1
            nfig += 1
            sp = [Plots.plot(showaxis = false, ticks = false, grid = false) for i = 1:nr*nc]
        end
    end
end

"""
    DataCommand

What the `data` commands have set (MATLAB's `options_.dataset`), in `context.workspaces[:data_command]`: the file, the
first and last observations (dates; `nothing` if not given) and their number (0 if not given).
"""
Base.@kwdef mutable struct DataCommand
    file::String = ""
    first_obs::Union{Nothing, PeriodsSinceEpoch} = nothing
    last_obs::Union{Nothing, PeriodsSinceEpoch} = nothing
    nobs::Int = 0
end

"""
    data_command!(context, field)

Handles `data(file = FILENAME, first_obs = DATE, last_obs = DATE, nobs = INTEGER)` (statement `estimation_data` of the
preprocessor's JSON): the data of the commands that follow, in the place of the options `datafile`, `first_obs` and `nobs`
of `estimation`. As in MATLAB, the command only records its options, which add to those of an earlier `data` command;
the file is read by the commands that need the data ([`data_command_sample`](@ref)). Raise an error:
`series` (the name of a MATLAB `dseries` object), `xls_sheet` and `xls_range` (Dynare.jl reads no spreadsheet; MATLAB
Dynare 7.2 ignores the two options here).
"""
function data_command!(context::Context, field::Dict{String, Any})
    command = get!(() -> DataCommand(), context.workspaces, :data_command)::DataCommand
    # a date in the preprocessor's JSON: "dates('1950Q1')"
    function option_date(v)
        m = match(r"^dates\('([^']*)'\)$", strip(String(v)))
        return datafile_date(m === nothing ? String(v) : m.captures[1])
    end
    for (k, v) in get(field, "options", Dict{String, Any}())
        if k == "file"
            command.file = String(v)
        elseif k == "first_obs"
            command.first_obs = option_date(v)
        elseif k == "last_obs"
            command.last_obs = option_date(v)
        elseif k == "nobs"
            command.nobs = Int(v)
        elseif k == "series"
            error("data: option series = $v is not supported: it names a dseries object of the MATLAB workspace; " *
                  "save the series in a file (.csv) and use data(file = ...)")
        else
            error("data: option $k is not supported yet")
        end
    end
    return nothing
end

"""
    data_command_sample(context) -> AxisArrayTable or nothing

The sample of the `data` command: the observed variables (columns) in the periods from `first_obs` to `last_obs` (or
`nobs` periods from `first_obs`), `missing` where not observed; `nothing` if there was no `data` command. The file
(.csv, .m or .mat, or a name without extension: [`resolve_datafile`](@ref)) is read as MATLAB's dseries does
([`MyAxisArrayTable`](@ref), [`read_dseries_file`](@ref)). A file without dates has MATLAB's dates 1Y, 2Y, .... Ported from
matlab/utilities/dataset/makedataset.m (Dynare 7.2), which stops with an undefined variable when both `last_obs` and `nobs`
are given: here they are used if they agree, and are an error otherwise, as its message says.
"""
function data_command_sample(context::Context)
    command = get(context.workspaces, :data_command, nothing)
    command === nothing && return nothing
    varobs = context.work.observed_variables
    isempty(varobs) && error("data: no observed variables (varobs)")
    path = resolve_datafile(command.file; readable = (".csv", ".mat", ".m"))
    isfile(path) || error("data: I can't find file $path")
    if lowercase(splitext(path)[2]) == ".csv"
        table = MyAxisArrayTable(path)
        names, values = String.(column_labels(table)), Matrix{Float64}(coalesce.(Matrix(table), NaN))
        first_date = row_labels(table)[1] isa Undated ? nothing : row_labels(table)[1]
    else
        names, values, first_date = read_dseries_file(path, "data")
    end
    first_date === nothing && (first_date = YearSE(1))
    columns = [findfirst(==(String(v)), names) for v in varobs]
    any(isnothing, columns) &&
        error("data: the observed variable(s) $(join(varobs[isnothing.(columns)], ", ")) are not in the file $path")
    T = typeof(first_date).parameters[1]
    date(row) = first_date + T(row - 1)
    nrows = size(values, 1)
    function row(d, option)
        typeof(d) == typeof(first_date) ||
            error("data: $option ($d) doesn't have the frequency of the dates of the file $path (from $first_date)")
        return ExtendedDates.value(d) - ExtendedDates.value(first_date) + 1
    end
    row1 = command.first_obs === nothing ? 1 : row(command.first_obs, "first_obs")
    row2 = command.last_obs !== nothing ? row(command.last_obs, "last_obs") :
           command.nobs > 0 ? row1 + command.nobs - 1 : nrows
    command.last_obs !== nothing && command.nobs > 0 && row2 != row1 + command.nobs - 1 &&
        error("data: Options last_obs ($(date(row2))), first_obs ($(date(row1))) and nobs ($(command.nobs)) are not consistent!")
    row1 < 1 &&
        error("data: first_obs ($(date(row1))) cannot be less than the first date in the dataset ($first_date)!")
    row2 > nrows &&
        error("data: last_obs ($(date(row2))) cannot be greater than the last date in the dataset ($(date(nrows)))!")
    row2 < row1 && error("data: last_obs ($(date(row2))) is before first_obs ($(date(row1)))")
    sample = Matrix{Union{Float64, Missing}}(values[row1:row2, columns])
    sample[isnan.(sample)] .= missing
    return AxisArrayTable(sample, [date(r) for r in row1:row2], Symbol.(varobs))
end

# makedataset.m: the data command and a datafile option (of this command or of an earlier one: MATLAB's
# options_.datafile stays) exclude each other
function check_data_command_datafile(context::Context, datafile::AbstractString, command::AbstractString)
    isempty(datafile) && isempty(context.work.datafile) ||
        error("$command: You cannot simultaneously use the data command and the datafile option" *
              (isempty(datafile) ? " (of an earlier command)!" : "!"))
    return nothing
end

"Whether the model has a deterministic_trends or an observation_trends block."
has_measurement_trends(context::Context) =
    context.modfileinfo.has_trends ||
    (haskey(context.workspaces, :observation_trends) && !isempty(context.workspaces[:observation_trends]))

"""
    data_command_options!(context, opt)

The options of `estimation` (keyword arguments of [`EstimationOptions`](@ref)) after a `data` command: its sample in
`data`. As in MATLAB (makedataset.m), the options `first_obs` and `nobs` of `estimation` don't change the sample (a warning
says so). In MATLAB `first_obs` still dates the trends and the rows of the `heteroskedastic_shocks` block: an error here.
"""
function data_command_options!(context::Context, opt::Dict{String, Any})
    sample = data_command_sample(context)
    sample === nothing && return opt
    check_data_command_datafile(context, get(opt, "datafile", ""), "estimation")
    if get(opt, "first_obs", 1) != 1 &&
       (has_measurement_trends(context) || get(opt, "heteroskedastic_filter", false) || heteroskedastic_filter(context))
        error("estimation: first_obs after a data command, with trends or heteroskedastic_filter, is not supported yet")
    end
    for k in ("first_obs", "nobs")
        haskey(opt, k) || continue
        @warn "estimation: the option $k is ignored: the data command gives the sample (as in MATLAB Dynare)"
        delete!(opt, k)
    end
    opt["data"] = sample
    return opt
end

"""
    data_command_dataset(context, opts, command) -> NamedTuple or nothing

The observations of `calib_smoother` and of the shock decompositions after a `data` command, in the form of
[`smoother_dataset`](@ref); `nothing` if there was none. As in MATLAB, the options `first_obs` and `nobs` of the command
don't change the sample (a warning says so): `first_obs` (1 by default) only dates the trends and the rows of the
`heteroskedastic_shocks` block.
"""
function data_command_dataset(context::Context, opts, command::AbstractString)
    sample = data_command_sample(context)
    sample === nothing && return nothing
    check_data_command_datafile(context, opts.datafile, command)
    for (k, v) in (("first_obs", opts.first_obs), ("nobs", opts.nobs))
        v > 0 && @warn "$command: the option $k doesn't change the sample: the data command gives it (as in MATLAB Dynare)"
    end
    periods = row_labels(sample)
    first_obs = max(1, opts.first_obs)
    # the date of row 1, where the first observation is row first_obs
    T = typeof(periods[1]).parameters[1]
    set_heteroskedastic_filter!(context, opts.heteroskedastic_filter, periods[1] - T(first_obs - 1))
    Y = Matrix{Union{Missing, Float64}}(permutedims(Matrix(sample)))
    return (Y = Y, periods = periods, first_obs = first_obs, nobs = length(periods), datafile = "")
end
