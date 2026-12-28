import AxisArrays
import MAT
using AxisArrayTables
using ExtendedDates

function data!(datafile::AbstractString;
               context::Context = context,
               variables::Vector{<:Union{String,Symbol}} = [],
               start::PeriodsSinceEpoch = Undated(typemin(Int)),
               last::PeriodsSinceEpoch = Undated(typemin(Int)),
               nobs::Integer = 0,
               )
    aat, startperiod, lastperiod = data_(datafile,
                                         context,
                                         variables,
                                         start,
                                         last,
                                         nobs
                                         )
    context.work.data = data_periods(aat, startperiod, lastperiod, variables)
    return context.work.data
end

# the rows of `aat` from period `start` to period `last` (by their labels, whatever the first label is) and the columns
# `variables` (all if empty)
function data_periods(aat::AxisArrayTable, start, last, variables)
    labels = row_labels(aat)
    row1, row2 = findfirst(==(start), labels), findfirst(==(last), labels)
    (row1 === nothing || row2 === nothing) &&
        error("the periods $start to $last are not all in the data ($(labels[1]) to $(labels[end]))")
    names = column_labels(aat)
    columns = isempty(variables) ? collect(eachindex(names)) : [findfirst(==(Symbol(v)), names) for v in variables]
    any(isnothing, columns) &&
        error("the variable(s) $(join(variables[isnothing.(columns)], ", ")) are not in the data")
    return AxisArrayTable(Matrix(aat)[row1:row2, columns], labels[row1:row2], names[columns])
end

function data_(datafile::AbstractString,
               context::Context,
               variables::Vector{<:Union{String,Symbol}},
               start::PeriodsSinceEpoch,
               last::PeriodsSinceEpoch,
               nobs::Integer               
               )
    aat = read_datafile(datafile, variables)
    Ta = typeof(row_labels(aat)[1])
    if Ta <: Dates.UTInstant
        T = Ta.parameters[1]
    elseif Ta == Int
        T = Int
    else
        error("Unrecognized type")
    end 
    if Ta != Int && start isa Int && start > typemin(Int)
        # a data file with dates and the option first_obs = INTEGER: the row of the file (makedataset.m:
        # dataset_.dates(options_.first_obs))
        1 <= start <= size(aat, 1) ||
            error("first_obs = $start is not a row of the data file $datafile ($(size(aat, 1)) observations)")
        # the trends are counted from the first row of the file, but the sample doesn't keep the row number
        # when it has dates (likelihood_first_period)
        start > 1 && has_measurement_trends(context) &&
            error("first_obs = $start with deterministic or observation trends and a data file with dates ($datafile) is not supported yet")
        start = row_labels(aat)[start]
    end
    Ts = typeof(start)
    Tl = typeof(last)
    ny = length(variables)
    if typeof(start) != Int || start > typemin(Int)
        # start option is used
        @assert Ts == Ta "error in data!(): start must have the same frequency as the datafile"
        startperiod = start
        if typeof(last) != Int || last > typemin(Int)
            # start option and last option are used
            @assert Tl == Ta "error in data!(): last must have the same frequency as the datafile"
            lastperiod = last
        elseif nobs > 0
            lastperiod = startperiod + T(nobs) - T(1)
        else
            lastperiod = row_labels(aat)[end]
        end
    elseif typeof(last) != Int || last > typemin(Int)
        # start option isn't used but last option is used
        @assert Tl == Ta "error in data!(): last must have the same frequency as the datafile"
        lastperiod = last
        if nobs > 0
            startperiod = last - T(nobs) + T(1)
        else
            startperiod = row_labels(aat)[1]
        end
    else
        # neither start option nor last option are used
        startperiod = row_labels(aat)[1]
        if nobs > 0
            lastperiod = startperiod + T(nobs) - T(1)
        else
            lastperiod = row_labels(aat)[end]
        end
    end
    return (aat, startperiod, lastperiod)
end

function get_data!(context::Context,
                   datafile::String,
                   data::AxisArrayTable,
                   variables::Vector{<:Union{String, Symbol}},
                   first_obs::PeriodsSinceEpoch,
                   last_obs::PeriodsSinceEpoch,
                   nobs::Int
                   )
    @assert isempty(datafile) || isempty(data) "datafile and data can't be used at the same time"
    
    if !isempty(datafile)
        data!(datafile, 
              context = context,
              variables = variables,
              start = first_obs,
              last = last_obs,
              nobs = nobs)
    elseif !isempty(data)
        first_obs == Undated(typemin(Int)) && (first_obs = row_labels(data)[1])
        last_obs == Undated(typemin(Int)) && (last_obs = row_labels(data)[end])
        context.work.data = data_periods(data, first_obs, last_obs, variables)
    else
        error("needs datafile or data argument")
    end
    return Matrix(context.work.data)
end 

function get_transposed_data!(context::Context,
                   datafile::String,
                   data::AxisArrayTable,
                   variables::Vector{<:Union{String, Symbol}},
                   first_obs::PeriodsSinceEpoch,
                   last_obs::PeriodsSinceEpoch,
                   nobs::Int
                   )
    @assert isempty(datafile) || isempty(data) "datafile and data can't be used at the same time"
    
    if !isempty(datafile)
        data!(datafile, 
              context = context,
              variables = variables,
              start = first_obs,
              last = last_obs,
              nobs = nobs)
    elseif !isempty(data)
        first_obs == Undated(typemin(Int)) && (first_obs = row_labels(data)[1])
        last_obs == Undated(typemin(Int)) && (last_obs = row_labels(data)[end])
        context.work.data = data_periods(data, first_obs, last_obs, variables)
    else
        error("needs datafile or data argument")
    end
    m, n = size(context.work.data)
    transposeddatamatrix = Matrix{Union{Float64, Missing}}(undef, n, m)
    for i = 1:n
        c = findfirst(x -> x == Symbol(variables[i]), column_labels(context.work.data))
        for j = 1:m
            # NaN in the data is a missing observation, as in MATLAB
            x = context.work.data[j, c]
            transposeddatamatrix[i, j] = x isa AbstractFloat && isnan(x) ? missing : x
        end
    end
    return transposeddatamatrix
end 

function get_detrended_data(context::Context,
    datafile::String,
    data::AxisArrayTable,
    variables::Vector{<:Union{String, Symbol}},
    first_obs::PeriodsSinceEpoch,
    last_obs::PeriodsSinceEpoch,
    nobs::Int
    )

    get_data!(context,
              datafile,
              data,
              variables,
              first_obs,
              last_obs,
              nobs
              )
    aat = detrend_data(context, variables)
    return aat
end 

"""
    detrend_data(context, variables)

The observations of `variables` in `context.work.data` (period × variable) without their steady
state and deterministic trends (see [`detrend_data!`](@ref)).
"""
function detrend_data(context::Context, variables::Vector{<:Union{String, Symbol}})
    names = column_labels(context.work.data)
    columns = [findfirst(==(Symbol(v)), names) for v in variables]
    any(isnothing, columns) && error("detrend_data: $(variables[isnothing.(columns)]) not in the data")
    data = Matrix(context.work.data)
    aat = Matrix{Union{Missing, Float64}}(data[:, columns])
    detrend_data!(aat, context, variables, dim = 2)
    return aat
end

"""
    detrend_data!(data, context, variables; dim = 2, first_period = 1)

Removes from the observations of `variables` their steady state and, with a `deterministic_trends`
or an `observation_trends` block, their linear (and quadratic) trend: `y - ys - g*τ - q*τ^2` with `τ = first_period + t - 1`
in period `t` of the data (MATLAB's observation trends: τ is the row of the period in the data
file, `first_obs + t - 1`, compute_trend_coefficients.m). `dim` is the dimension of the
variables in `data`: 1, variable × period; 2, period × variable.
"""
function detrend_data!(dtdata, context::Context,
                       variables::Vector{<:Union{String, Symbol}};
                       dim = 2,
                       first_period::Integer = 1
                       )
    dim in (1, 2) || error("detrend_data!: dim must be 1 or 2")
    st = context.symboltable
    trends = context.results.model_results[1].trends
    ids = [st[String(v)].orderintype for v in variables]
    pick(x) = isempty(x) ? zeros(length(ids)) : Float64[x[i] for i in ids]
    steady_state = pick(trends.endogenous_steady_state)
    # deterministic_trends block, and observation_trends block (MATLAB's options_.trend_coeffs)
    has_trends = context.modfileinfo.has_trends
    linear_trend = pick(has_trends ? trends.endogenous_linear_trend : Float64[]) .+
                   pick(observation_trend_coeffs(context))
    quadratic_trend = pick(has_trends ? trends.endogenous_quadratic_trend : Float64[])
    remove_quadratic_trend!(dtdata, steady_state, linear_trend, quadratic_trend; dim = dim,
                            first_period = first_period)
    return dtdata
end

function find_letter_in_period(period::AbstractString)
    for c in period
        if 'A' <= c <= 'z'
            return uppercase(c)
        end
    end
    return nothing
end

function identify_period_type(period::Union{AbstractString, Number, Date})
    if typeof(period) <: Date
        return Date
    elseif typeof(period) <: Number
        if isinteger(period)
            if period == 1
                return Undated
            else
                return YearSE
            end
        else
            throw(ErrorException)
        end
    else
        c = find_letter_in_period(period)
        let period_type
            if isnothing(c)
                if (cdash = count("-", period)) == 2
                    period_type = DaySE
                elseif cdash == 1
                    period_type = MonthSE
                elseif tryparse(Int64, period) !== nothing
                    period_type = Undated
                else
                    throw(ErrorException)
                end
            else
                if c == 'Y'
                    period_type = YearSE
                elseif c == 'A'
                    period_type = YearSE
                elseif c == 'S'
                    period_type = ExtendedDates.SemesterSE
                elseif c == 'H'
                    period_type = ExtendedDates.SemesterSE
                elseif c == 'Q'
                    period_type = QuarterSE
                elseif c == 'M'
                    period_type = MonthSE
                elseif c == 'W'
                    period_type = WeekSE
                elseif c == 'D'  # day of the year: 1980D364
                    period_type = DaySE
                else
                    throw(ErrorException)
                end
            end
            return period_type
        end
    end
end

function periodparse(period::Union{AbstractString, Number, Date})::ExtendedDates.PeriodsSinceEpoch
    period_type = identify_period_type(period)
    if period_type == YearSE
        if typeof(period) <: Number
            return(YearSE(Int(period)))
        else
            return parse(period_type, period)
        end
    elseif period_type == SemesterSE
        return parse(period_type, period)
    elseif period_type == QuarterSE
        return parse(period_type, period)
    elseif period_type == MonthSE
        return parse(period_type, period)
    elseif period_type == WeekSE
        return parse(period_type, period)
    elseif period_type == DaySE
        return parse(period_type, period)
    elseif period_type == Date
        return DaySE(period)
    elseif period_type == Undated
        return Undated(period)
    else
        throw(ErrorException)
    end
end

"""
    resolve_datafile(datafile; readable = (".csv", ".mat"))

The file that MATLAB Dynare 7.2 reads for the `datafile` option (matlab/utilities/dataset/
makedataset.m): `datafile` itself if it has an extension; otherwise the only file of its folder
(the current folder for a bare name) named `datafile` plus one of the extensions m, mat, csv,
xls, xlsx, with an error if there is none or more than one. The files with an extension outside
`readable` raise an error (Dynare.jl reads .csv and .mat files, and .m files in the `data` command).
"""
function resolve_datafile(datafile::AbstractString; readable = (".csv", ".mat"))
    allowed = ("m", "mat", "csv", "xls", "xlsx")
    path = datafile
    if isempty(splitext(datafile)[2])
        dir, name = splitdir(datafile)
        folder = isempty(dir) ? "." : dir
        content = isdir(folder) ? readdir(folder) : String[]
        available = [e for e in allowed if "$name.$e" in content]
        isempty(available) &&
            error("datafile: I can't find a datafile $datafile (with allowed extension m, mat, csv, xls or xlsx)")
        length(available) > 1 &&
            error("datafile: you did not specify an extension for the datafile $datafile, but more than one candidate " *
                  "is available in the designated folder ($(join(available, ", "))); add an extension to the datafile")
        path = "$datafile.$(only(available))"
    end
    ext = lowercase(splitext(path)[2])
    ext in readable ||
        error("datafile: $path: only $(join(readable, ", ", " and ")) data files are supported yet (not $ext)")
    return path
end

"""
    read_datafile(datafile, variables)

The data of `datafile` (see [`resolve_datafile`](@ref)) as an AxisArrayTable. A .mat file is
read as MATLAB's matlab/utilities/dataset/load_mat_file_data_legacy.m does: one variable of the
file per observed variable in `variables`, matched by name (all of them must be there), each
as a vector, periods 1, 2, ... (undated); NaN marks a missing observation. With no `variables`,
all the vectors of the file are read. MAT v5 and v7.3 (HDF5) files are supported.
"""
function read_datafile(datafile::AbstractString, variables::AbstractVector = String[])
    path = resolve_datafile(datafile)
    lowercase(splitext(path)[2]) == ".csv" && return MyAxisArrayTable(path)
    vars = MAT.matread(path)
    names = isempty(variables) ? sort([k for (k, v) in vars if v isa AbstractArray{<:Real} && count(>(1), size(v)) <= 1]) :
            String.(variables)
    missing_names = [n for n in names if !haskey(vars, n)]
    isempty(missing_names) ||
        error("datafile: the variable(s) $(join(missing_names, ", ")) listed in varobs are not contained in the dataset $path")
    columns = [v isa Number ? [Float64(v)] : Float64.(vec(v)) for v in (vars[n] for n in names)]
    nobs = isempty(columns) ? 0 : length(columns[1])
    all(length(c) == nobs for c in columns) ||
        error("datafile: the variables of $path don't have conformable dimensions")
    data = Matrix{Union{Float64, Missing}}(undef, nobs, length(names))
    for (j, c) in enumerate(columns), i in 1:nobs
        data[i, j] = isnan(c[i]) ? missing : c[i]
    end
    return AxisArrayTable(data, Undated(1):Undated(nobs), Symbol.(names))
end

"""
    MyAxisArrayTable(filename)

The data of a CSV file. The dates of the observations are in a column named date, dates, period, periods or time, or
in the first column if it has no name or holds text, as in MATLAB (dseries/src/read/load_csv_file_data.m, Dynare 7.2,
takes a first column of text for dates). They are written as Dynare writes them ([`datafile_date`](@ref): `1901Y`, `1901A`,
`1950S1` or `1950H1`, `1950Q1`, `1950M1`, `1950W1`, in capitals or not, `1950-01-31`), or `1901`, `1950-Q1`, `1950-M01`, which
MATLAB doesn't accept. As MATLAB, the first date dates the first row and the next rows follow it (with a warning if
the dates of the file say otherwise). Without dates, the rows are 1, 2, ... (undated).
"""
function MyAxisArrayTable(filename)
    table = CSV.File(filename; stringtype = String)
    cols = AxisArrayTables.Tables.columnnames(table)
    data = (AxisArrayTables.Tables.matrix((;ntuple(i -> Symbol(i) => Tables.getcolumn(table, i), length(cols))...)))
    for (icol, name) in enumerate(cols)
        if uppercase(String(name)) in ["DATE", "DATES", "PERIOD", "PERIODS", "TIME", "COLUMN1"] ||
           (icol == 1 && !isempty(data) && data[1, 1] isa Union{AbstractString, Date})
            labels = data[:, icol]
            # the text of the file: CSV reads 1950-01 as the day 1950-01-01
            any(x -> x isa Date, labels) &&
                (labels = collect(Tables.getcolumn(CSV.File(filename; stringtype = String, types = String, select = [icol]), 1)))
            rows = datafile_periods(labels, filename)
            k = union(1:icol-1, icol+1:size(data,2))
            aat = AxisArrayTable(Matrix{Union{Float64, Missing}}(data[:, k]), rows, cols[k])
            return aat
        end
    end
    rows = Undated(1):Undated(size(data,1))
    aat = AxisArrayTable(data, rows, cols)
    return aat
end

# a date written as MATLAB's dates class accepts it: dseries_date, and the letters A (year) and H (half-year)
function datafile_date(s::AbstractString)
    m = match(r"^(-?\d+)(?:([Aa])|[Hh]([12]))$", strip(s))
    m === nothing && return dseries_date(s)
    y = parse(Int, m.captures[1])
    return m.captures[2] !== nothing ? YearSE(y) : SemesterSE(y, parse(Int, m.captures[3]))
end

# the periods of the rows of a data file from its column of dates
function datafile_periods(labels, filename)
    period(x::AbstractString) = datafile_date(x)
    period(x) = periodparse(x)
    first_period = try
        period(labels[1])
    catch
        error("$filename: $(labels[1]) in the column of dates is not a date")
    end
    # (Undated is Int)
    step(i) = first_period isa Int ? i : typeof(first_period).parameters[1](i)
    rows = [first_period + step(i - 1) for i in eachindex(labels)]
    same(i) = try
        x = labels[i]
        (x isa Number && !(first_period isa Int) ? typeof(first_period)(Int(x)) : x isa Number ? Int(x) : period(x)) == rows[i]
    catch
        false
    end
    i = findfirst(!same, eachindex(labels))
    i === nothing ||
        @warn "$filename: row $i is dated $(labels[i]) in the file, but the rows are numbered from the first date ($(labels[1])), as in MATLAB Dynare: $(rows[i])"
    return rows
end

function is_continuous(periods::Vector{ExtendedDates.DatePeriod})
    i = periods[1]
    for j = 2:length(periods)
        if periods[j] != i + 1
            return false
        else
            i += 1
        end
    end
end

# data[i, t] (dim = 1) or data[t, i] (dim = 2) -= ys[i] + g[i]*τ + q[i]*τ^2, τ = first_period + t - 1
function remove_quadratic_trend!(data::AbstractMatrix, steadystate::AbstractVector, linear_trend::AbstractVector,
                                 quadratic_trend::AbstractVector; dim = 1, first_period::Integer = 1)
    nv = dim == 1 ? size(data, 1) : size(data, 2)
    np = dim == 1 ? size(data, 2) : size(data, 1)
    for c in 1:nv, t in 1:np
        τ = first_period + t - 1
        x = steadystate[c] + linear_trend[c]*τ + quadratic_trend[c]*τ^2
        if dim == 1
            data[c, t] -= x
        else
            data[t, c] -= x
        end
    end
    return data
end

function remove_linear_trend!(data::AbstractMatrix, steadystate::AbstractVector, linear_trend::AbstractVector;
                              dim = 1, first_period::Integer = 1)
    return remove_quadratic_trend!(data, steadystate, linear_trend, zeros(length(linear_trend));
                                   dim = dim, first_period = first_period)
end

function remove_steadystate!(data::AbstractMatrix, steadystate::AbstractVector; dim = 1)
    z = zeros(length(steadystate))
    return remove_quadratic_trend!(data, steadystate, z, z; dim = dim)
end
