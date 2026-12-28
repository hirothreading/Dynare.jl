"""
    histval!(context, field)

The `histval` block. As MATLAB Dynare 7.2 (the preprocessor builds `M_.histval_dseries`, then
`M_.endo_histval` and `M_.exo_histval`), the variables and lags the block doesn't set are 0 **in
levels** (not the steady state); auxiliary lag variables are computed from the values given
(`x(-2)` sets the auxiliary variable of `x(-1)` at the last lag). The table is
`context.work.histval` (`orig_maximum_lag` rows, the last one being period 0; endogenous then
exogenous columns); see [`endo_histval`](@ref).
"""
function histval!(context::Context, field::Dict{String,Any})
    symboltable = context.symboltable
    m = context.models[1]
    histval = Matrix{Union{Float64, Missing}}(missing, m.orig_maximum_lag, m.endogenous_nbr + m.exogenous_nbr)

    for v in field["vals"]
        k = symboltable[v["name"]::String].orderintype::Int64
        is_exogenous(v["name"], symboltable) && (k += m.endogenous_nbr)
        l = m.orig_maximum_lag + v["lag"]::Int64
        histval[l, k] = dynare_parse_eval(v["value"]::String, context)
    end
    set_histval_table!(context, histval)
end

# fills the auxiliary variables of a histval table (rows = periods, endogenous then exogenous
# columns) and stores it in context.work.histval, with 0 for the endogenous values not given
# (MATLAB 7.2: NaN -> 0 in M_.endo_histval). Exogenous values not given stay `missing` (older
# consumers of the table skip missing values and index the endogenous variables only); they are 0 in
# exo_histval, as MATLAB's M_.exo_histval.
function set_histval_table!(context::Context, histval::Matrix{Union{Float64, Missing}})
    ensure_model_functions!(context)
    symboltable = context.symboltable
    aat = AxisArrayTable(
        histval,
        Undated(1):Undated(size(histval,1)),
        [Symbol(s) for s in vcat(get_endogenous(symboltable),
            get_exogenous(symboltable))],
    )
    DFunctions.dynamic_auxiliary_variables!(aat, context.work.params)
    hv = Matrix{Union{Float64, Missing}}(Matrix(aat))
    n = context.models[1].endogenous_nbr
    hv[:, 1:n] .= coalesce.(hv[:, 1:n], 0.0)
    context.work.histval = hv
end

"""
    endo_histval(context) -> Matrix{Float64}

MATLAB's `M_.endo_histval` after `histval` or `histval_file`: `endo_nbr x maximum_lag` (the last
`maximum_lag` periods of the histval table; auxiliary variables included), 0 for values not given.
Empty without `histval`.
"""
function endo_histval(context::Context)
    m = context.models[1]
    hv = context.work.histval
    (isempty(hv) || !context.modfileinfo.has_histval) && return zeros(0, 0)
    rows = (size(hv, 1) - m.maximum_lag + 1):size(hv, 1)
    return Matrix{Float64}(coalesce.(permutedims(hv[rows, 1:m.endogenous_nbr]), 0.0))
end

"""
    exo_histval(context) -> Matrix{Float64}

MATLAB's `M_.exo_histval` after `histval` or `histval_file`: `exo_nbr x maximum_lag`.
"""
function exo_histval(context::Context)
    m = context.models[1]
    hv = context.work.histval
    (isempty(hv) || !context.modfileinfo.has_histval) && return zeros(0, 0)
    rows = (size(hv, 1) - m.maximum_lag + 1):size(hv, 1)
    cols = m.endogenous_nbr .+ (1:m.exogenous_nbr)
    return Matrix{Float64}(coalesce.(permutedims(hv[rows, cols]), 0.0))
end

function get_date(optionname::String, options)
    if haskey(options, optionname)
        return periodparse(options[optionname])
    else
        return nothing
    end
end

"""
   check_predetermined_variables(symboltable, m, datanames)

checks whether the predetermined variables are presents is datanames.
The function raise an exception if it is false. It returns whether
auxiliary variables are in datanames or not. It returns true if there
are no auxiliary variables in the model.
"""
function check_predetermined_variables(symboltable, m, datanames)
    auxiliary_variables_present = true
    for (i, v) in enumerate(get_endogenous(symboltable))
        if i in m.i_bkwrd_b
            if v in datanames
                continue
            elseif i <= m.original_endogenous_nbr
                error("Variable {$v} is missing")
            else
                auxiliary_variables_present = false
                break
            end
        end
    end
    return auxiliary_variables_present
end

Delta(::Type{YearSE}) = Year
Delta(::Type{SemesterSE}) = Semester
Delta(::Type{QuarterSE}) = Quarter
Delta(::Type{MonthSE}) = Month
Delta(::Type{WeekSE}) = Week
Delta(::Type{DaySE}) = Day
Delta(::Type{Undated}) = Undated
"""
    check_periods_options(options::Options; required_lags::Int64=0, required_leads::Int64=0)
checks the following assertions if the fields exist:
    - all periods must have the same frequency
    - first_simulation_period >= first_obs + required_periods
    - last_obs >= last_simulation_periods + required
    - last_obs == first_obs + nobs
"""
function check_periods_options(options; required_lags::Int64 = 0, required_leads::Int64 = 0)
    first_obs = get_date("first_obs", options)
    tf = typeof(first_obs)
    last_obs = get_date("last_obs", options)
    tl = typeof(last_obs)
    first_simulation_period = get_date("first_simulation_period", options)
    tfs = typeof(first_simulation_period)
    last_simulation_period = get_date("last_simulation_period", options)
    tls = typeof(last_simulation_period)
    nobs_str = get(options, "nobs", nothing)
    nobs = !isnothing(nobs_str) ? parse(Int64, nobs_str) : nothing

    common_type = UndatedDate
    for f in [first_obs, last_obs, first_simulation_period, last_simulation_period]
        if !isnothing(f)
            tf = typeof(f)
            if common_type == UndatedDate
                common_type = tf
            else
                @assert tf == common_type "period fields must have the same frequency"
            end
        end
    end

    if !isnothing(first_obs) && !isnothing(first_simulation_period)
        @assert first_simulation_period >= first_obs + Delta(tf)(required_lags) "first_simulation_period should be greater or equal to first_obs + $required_lags."
    end

    if !isnothing(last_obs) && !isnothing(last_simulation_period)
        @assert last_obs >= last_simulation_period + Delta(tf)(required_leads) "last_obs should be greater or equal to first_simulation_period + $required_leads."
    end

    if !isnothing(first_obs) && !isnothing(last_obs) && !isnothing(nobs)
        @assert first_obs + Delta(tf)(nobs - 1) == last_obs "last_obs must equal first_obs + nobs"
    end

    return (
        first_obs,
        last_obs,
        first_simulation_period,
        last_simulation_period,
        nobs,
        common_type,
    )

end

function add_auxiliary_variables(
    aat::AxisArrayTable,
    symboltable::SymbolTable,
    endogenous_nbr::Int64,
    original_endogenous_nbr::Int64,
)
    aa = getfield(aat, :data)
    nrow = size(aa, 1)
    vnames = names(aat)
    for v in get_endogenous(symboltable)[original_endogenous_nbr+1:endogenous_nbr]
        if !(v in vnames)
            insertcols!(df, Symbol(v) => Vector{Union{Float64,Missing}}(missing, nrow))
        end
    end
    for v in get_exogenous(symboltable)
        if !(v in vnames)
            insertcols!(df, Symbol(v) => Vector{Union{Float64,Missing}}(missing, nrow))
        end
    end
end

"""
    histval_file!(context, field)

`histval_file(datafile = FILENAME, ...)` (ported from matlab/histvalf.m and
matlab/histvalf_initvalf.m, Dynare 7.2): reads the initial values of the lagged variables from a
file. Every original endogenous variable and every exogenous variable must be in the file
("HISTVAL_FILE: some variables are missing"); the auxiliary lag variables are computed from them.
`orig_maximum_lag` consecutive observations are used: from `first_obs` (default the first
observation), or ending at `last_obs`, or before `first_simulation_period` (observation numbers or
dates). The result replaces the `histval` table ([`endo_histval`](@ref)).

Files: `.csv` (variables in columns, an optional first column of dates), `.m` (MATLAB assignments
`name = [values];`, as written by dseries), `.mat` (one vector per variable, as dseries saves them);
without extension `.m`, `.mat`, `.xls`, `.xlsx` are tried in this order, as MATLAB. `.xls`/`.xlsx`
raise an error (no spreadsheet reader in Dynare.jl's dependencies); so do `series =` (a MATLAB
workspace dseries) and the options that MATLAB rejects for histval_file (`nobs`,
`last_simulation_period`). `filename =` is accepted with MATLAB's deprecation warning.
"""
function histval_file!(context::Context, field::Dict{String,Any})
    m = context.models[1]
    options = field["options"]
    symboltable = context.symboltable
    caller = "HISTVAL"
    haskey(options, "series") &&
        error("$(caller)_FILE: option SERIES (a dseries of the MATLAB workspace) is not supported by Dynare.jl; use DATAFILE")
    datafile = ""
    if haskey(options, "filename")
        @warn "$(caller)_FILE: option FILENAME is deprecated; please use option DATAFILE"
        haskey(options, "datafile") &&
            error("$(caller)_FILE: you can't use option DATAFILE and option FILENAME at the same time")
        datafile = String(options["filename"])
    end
    haskey(options, "datafile") && (datafile = String(options["datafile"]))
    isempty(datafile) && error("$(caller)_FILE: option DATAFILE must be provided")
    haskey(options, "nobs") && error("$(caller)_FILE: the NOBS option does not make sense with histval_file")
    haskey(options, "last_simulation_period") &&
        error("$(caller)_FILE: the LAST_SIMULATION_PERIOD option does not make sense with histval_file")
    for k in keys(options)
        k in ("datafile", "filename", "first_obs", "last_obs", "first_simulation_period") ||
            error("$(caller)_FILE: option $(k) is not supported")
    end

    table, nobs0, firstperiod = histvalf_initvalf_table(context, datafile, caller)

    # the observations used
    L = m.orig_maximum_lag
    obsindex(name) = dseries_option_index(options[name], firstperiod, caller, name)
    first_obs_ispresent = false
    first_obs = 1
    if haskey(options, "first_obs")
        fo = options["first_obs"]
        first_obs = obsindex("first_obs")
        if fo isa Number || (fo isa AbstractVector && length(fo) == 1)
            first_obs < 1 && error("$(caller)_FILE: first_obs must be a positive number")
            first_obs > nobs0 &&
                error("$(caller)_FILE: first_obs = $first_obs is larger than the number of observations in the data file ($nobs0)")
        end
        if haskey(options, "first_simulation_period")
            fs = obsindex("first_simulation_period")
            first_obs == fs - L ||
                error("$(caller)_FILE: first_obs = $first_obs and first_simulation_period = $fs have values inconsistent with a maximum lag of $L periods")
        end
        first_obs_ispresent = true
    elseif haskey(options, "first_simulation_period")
        fs = obsindex("first_simulation_period")
        fs < L && error("$(caller)_FILE: first_simulation_period = $fs must be larger than the maximum lag ($L)")
        fs > nobs0 &&
            error("$(caller)_FILE: first_simulations_period = $fs is larger than the number of observations in the data file ($nobs0)")
        first_obs = fs - L
        first_obs_ispresent = true
    end
    if haskey(options, "last_obs")
        last_obs = obsindex("last_obs")
        last_obs > nobs0 &&
            error("$(caller)_FILE: last_obs = $last_obs is larger than the number of observations in the dataset ($nobs0)")
        if first_obs_ispresent
            last_obs == first_obs + L - 1 ||
                error("$(caller)_FILE: the number of observations given by FIRST_OBS and LAST_OBS differs from the maximum number of lags in the model ($L).")
        else
            first_obs = last_obs - L + 1
            first_obs < 1 &&
                error("$(caller)_FILE: the number of observations in the file before LAST_OBS is less than the maximum number of lags in the model ($L).")
        end
    else
        last_obs = first_obs + L - 1
        last_obs > nobs0 &&
            error("$(caller)_FILE: the number of observations in the file after FIRST_OBS is less than the maximum number of lags in the model ($L).")
    end
    first_obs < 1 && error("$(caller)_FILE: first_obs must be a positive number")
    set_histval_table!(context, table[first_obs:last_obs, :])
    context.modfileinfo.has_histval = true
    return context.work.histval
end

"""
    histvalf_initvalf_table(context, datafile, caller) -> (table, nobs0, firstperiod)

The part of `histvalf_initvalf.m` (Dynare 7.2) that `histval_file` and `initval_file` share: reads
the data file, checks that every original endogenous, exogenous and exogenous deterministic
variable is in it ("<caller>_FILE: some variables are missing"), and computes the auxiliary
variables (MATLAB: `dynamic_set_auxiliary_series`). `table`: one row per observation of the file,
the columns of the endogenous (auxiliary included) then exogenous variables, `missing` where the
file has NaN or no value.
"""
function histvalf_initvalf_table(context::Context, datafile::AbstractString, caller::AbstractString)
    ensure_model_functions!(context)
    m = context.models[1]
    symboltable = context.symboltable
    names, data, firstperiod = read_dseries_file(datafile, caller)
    nobs0 = size(data, 1)

    # every original endogenous, exogenous and exogenous deterministic variable is required
    endo = get_endogenous(symboltable)
    exo = get_exogenous(symboltable)
    required = vcat(endo[1:m.original_endogenous_nbr], exo, get_exogenousdeterministic(symboltable))
    missing_names = [v for v in required if !(v in names)]
    if !isempty(missing_names)
        for v in missing_names
            println("$(caller)_FILE: variable $v is missing")
        end
        error("$(caller)_FILE: some variables are missing")
    end

    # all rows of the series with the auxiliary variables (MATLAB: dynamic_set_auxiliary_series)
    ncol = m.endogenous_nbr + m.exogenous_nbr
    table = Matrix{Union{Float64, Missing}}(missing, nobs0, ncol)
    for (j, v) in enumerate(vcat(endo, exo))
        c = findfirst(==(v), names)
        c === nothing && continue
        for i in 1:nobs0
            table[i, j] = isnan(data[i, c]) ? missing : data[i, c]
        end
    end
    aat = AxisArrayTable(table, Undated(1):Undated(nobs0), Symbol.(vcat(endo, exo)))
    DFunctions.dynamic_auxiliary_variables!(aat, context.work.params)
    table = Matrix{Union{Float64, Missing}}(Matrix(aat))

    return table, nobs0, firstperiod
end

# observation number of a first_obs/last_obs/first_simulation_period option: an integer, or a date
# ("dates('2000Q1')" in the preprocessor's JSON) counted from the first date of the file
function dseries_option_index(value, firstperiod, caller, name)
    value isa AbstractVector && (value = only(value))
    value isa Number && return Int(value)
    s = String(value)
    mm = match(r"^dates\('([^']*)'\)$", s)
    d = dseries_date(mm === nothing ? s : mm.captures[1])
    firstperiod === nothing &&
        error("$(caller)_FILE: $name is a date ($s) but the data file has no dates")
    typeof(d) == typeof(firstperiod) ||
        error("$(caller)_FILE: the frequency of $name ($s) differs from the frequency of the data file")
    return ExtendedDates.value(d) - ExtendedDates.value(firstperiod) + 1
end

"""
    dseries_date(s) -> period

A date written as MATLAB's dates class does: `2000Y` (or `2000`), `2000S1`, `2000Q1`, `2000M1`,
`2000W1`; other formats through `periodparse`.
"""
function dseries_date(s::AbstractString)
    s = strip(s)
    m = match(r"^(-?\d+)[Yy]?$", s)
    m === nothing || return YearSE(parse(Int, m.captures[1]))
    for (letter, P) in (("S", SemesterSE), ("Q", QuarterSE), ("M", MonthSE), ("W", WeekSE))
        m = match(Regex("^(-?\\d+)[" * letter * lowercase(letter) * "](\\d+)\$"), s)
        m === nothing || return P(parse(Int, m.captures[1]), parse(Int, m.captures[2]))
    end
    return periodparse(s)
end

"""
    read_dseries_file(datafile, caller) -> (names, data, firstperiod)

Reads a data file as MATLAB's dseries constructor does for the `histval_file` and `initval_file`
commands: variable names, a matrix with one column per variable and the first date (`nothing`
when the file has no dates). A name without extension is completed with `.m`, `.mat`, `.xls` or
`.xlsx`, the first that exists (MATLAB's order). `.csv`: an optional first column of dates (a
non-numeric first column); `.m`: assignments `name = [values];` (dseries' `INIT__ = '...'` gives
the first date); `.mat`: one vector per variable, or dseries' `DATA__` matrix with `NAMES__`
(and `INIT__`). Spreadsheets raise an error.
"""
function read_dseries_file(datafile::AbstractString, caller::AbstractString)
    base, ext = splitext(datafile)
    if isempty(ext)
        for e in (".m", ".mat", ".xls", ".xlsx")
            if isfile(base * e)
                ext = e
                break
            end
        end
        isempty(ext) && error("$(caller)_FILE: Can't find datafile: $(base).{m,mat,xls,xlsx}")
    end
    path = base * ext
    isfile(path) || error("$(caller)_FILE: Can't find datafile: $path")
    ext = lowercase(ext)
    if ext == ".csv"
        return read_dseries_csv(path)
    elseif ext == ".m"
        return read_dseries_m(path)
    elseif ext == ".mat"
        return read_dseries_mat(path)
    elseif ext in (".xls", ".xlsx")
        error("$(caller)_FILE: $path: spreadsheet files (.xls, .xlsx) are not supported by Dynare.jl " *
              "(no spreadsheet reader among its dependencies); save the data as .csv")
    end
    error("$(caller)_FILE: $path: unknown file type $ext (.csv, .m and .mat are supported)")
end

function read_dseries_csv(path)
    table = CSV.File(path; stringtype = String)
    cols = [String(c) for c in AxisArrayTables.Tables.columnnames(table)]
    firstperiod = nothing
    first = 1
    c1 = AxisArrayTables.Tables.getcolumn(table, 1)
    if !(eltype(c1) <: Union{Missing, Real}) ||
       uppercase(cols[1]) in ("DATE", "DATES", "PERIOD", "PERIODS", "TIME", "COLUMN1", "")
        # first column: dates (dseries numbers the following observations from the first date)
        firstperiod = dseries_date(string(c1[1]))
        first = 2
    end
    names = cols[first:end]
    nobs = length(c1)
    data = Matrix{Float64}(undef, nobs, length(names))
    for (j, c) in enumerate(first:length(cols))
        col = AxisArrayTables.Tables.getcolumn(table, c)
        for i in 1:nobs
            data[i, j] = ismissing(col[i]) ? NaN : Float64(col[i])
        end
    end
    return names, data, firstperiod
end

function read_dseries_m(path)
    names = String[]
    columns = Vector{Vector{Float64}}()
    firstperiod = nothing
    text = read(path, String)
    # remove comments
    text = join([first(split(l, '%')) for l in split(text, '\n')], '\n')
    for mm in eachmatch(r"([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(\[[^\]]*\]|'[^']*'|[^;\n]+)\s*;?", text)
        name = String(mm.captures[1])
        value = strip(mm.captures[2])
        if name == "INIT__"
            firstperiod = dseries_date(strip(value, ['\'', ' ']))
            continue
        end
        endswith(name, "__") && continue
        startswith(value, "'") && continue
        v = strip(value, ['[', ']'])
        nums = Float64[]
        for t in split(v, r"[\s,;]+"; keepempty = false)
            x = tryparse(Float64, t)
            x === nothing && (t == "NaN" ? (x = NaN) : error("$(path): can't read the value $t of $name"))
            push!(nums, x)
        end
        push!(names, name)
        push!(columns, nums)
    end
    return dseries_columns(path, names, columns, firstperiod)
end

function read_dseries_mat(path)
    vars = MAT.matread(path)
    firstperiod = nothing
    if haskey(vars, "INIT__") && vars["INIT__"] isa AbstractString
        firstperiod = dseries_date(vars["INIT__"])
    end
    if haskey(vars, "DATA__") && haskey(vars, "NAMES__")
        # dseries' save format of recent versions: one matrix (observations x variables) and the names
        data = Matrix{Float64}(vars["DATA__"])
        names = [String(n) for n in vec(vars["NAMES__"])]
        size(data, 2) == length(names) || error("$(path): DATA__ and NAMES__ don't match")
        return names, data, firstperiod
    end
    names = sort([k for (k, v) in vars if !endswith(k, "__") &&
                  (v isa Real || (v isa AbstractArray{<:Real} && count(>(1), size(v)) <= 1))])
    columns = [v isa Real ? [Float64(v)] : Float64.(vec(v)) for v in (vars[n] for n in names)]
    return dseries_columns(path, names, columns, firstperiod)
end

function dseries_columns(path, names, columns, firstperiod)
    nobs = isempty(columns) ? 0 : length(columns[1])
    all(length(c) == nobs for c in columns) ||
        error("$(path): the variables don't have the same number of observations")
    data = Matrix{Float64}(undef, nobs, length(names))
    for (j, c) in enumerate(columns)
        data[:, j] .= c
    end
    return names, data, firstperiod
end

"""
    initval_file!(context, field)

`initval_file(datafile = FILENAME, ...)` (ported from matlab/histvalf_initvalf.m, Dynare 7.2,
which the 7.2 preprocessor calls as `[oo_.initval_series, options_.periods] =
histvalf_initvalf('INITVALF', M_, options_initvalf)`): reads the paths of every variable from a
file, for `perfect_foresight_setup` (MATLAB's `oo_.initval_series`, used by `make_y_.m` and
`make_ex_.m`). Every original endogenous and exogenous variable must be in the file; the auxiliary
variables are computed from them. The observations kept run from `first_obs` (default: the first
one; or `first_simulation_period` minus the maximum lag) to `last_obs` (default: the last one; or
`last_simulation_period` plus the maximum lead), as observation numbers or dates. The number of
simulation periods they leave (`last_obs - maximum lead - (first_obs + maximum lag) + 1`, or up to
`last_simulation_period`) is MATLAB's `options_.periods`, used by `perfect_foresight_setup` when it
has no `periods` option.

`nobs`: MATLAB 7.2 stops with "Assertion failed." (its `assert(strcmp(caller, 'INITVAL'))` is
called with `'INITVALF'`) unless `first_obs` (or `first_simulation_period`), `last_obs` and `nobs`
are all given and consistent; Dynare.jl raises the same error in the same cases. Files: as
`histval_file` (`.csv`, `.m`, `.mat`; spreadsheets and `series =` raise an error). The error
messages are MATLAB's, with its `INITVALF_FILE` prefix.
"""
function initval_file!(context::Context, field::Dict{String,Any})
    m = context.models[1]
    options = field["options"]
    caller = "INITVALF"
    haskey(options, "series") &&
        error("$(caller)_FILE: option SERIES (a dseries of the MATLAB workspace) is not supported by Dynare.jl; use DATAFILE")
    for k in keys(options)
        k in ("datafile", "filename", "first_obs", "last_obs", "nobs", "first_simulation_period",
              "last_simulation_period") || error("$(caller)_FILE: option $(k) is not supported")
    end
    datafile = ""
    if haskey(options, "filename")
        @warn "$(caller)_FILE: option FILENAME is deprecated, please use option DATAFILE"
        haskey(options, "datafile") &&
            error("$(caller)_FILE: you can't use option DATAFILE and option FILENAME at the same time")
        datafile = String(options["filename"])
    end
    haskey(options, "datafile") && (datafile = String(options["datafile"]))
    isempty(datafile) && error("$(caller)_FILE: option DATAFILE must be provided")

    table, nobs0, firstperiod = histvalf_initvalf_table(context, datafile, caller)

    L = m.orig_maximum_lag
    lead = m.orig_maximum_lead
    isnumber(v) = v isa Number || (v isa AbstractVector && length(v) == 1 && only(v) isa Number)
    obsindex(name) = dseries_option_index(options[name], firstperiod, caller, name)
    # an observation as MATLAB prints it (dseries numbers the observations of an undated file 1Y, 2Y, ...)
    obsname(i) = firstperiod === nothing ? "$(i)Y" : string(firstperiod + Delta(typeof(firstperiod))(i - 1))
    assertion() = error("$(caller)_FILE: Assertion failed. (MATLAB Dynare 7.2, histvalf_initvalf.m: the NOBS option of initval_file works only with FIRST_OBS and a consistent LAST_OBS)")
    nobs = 0
    if haskey(options, "nobs")
        v = options["nobs"]
        v isa AbstractVector && (v = only(v))
        nobs = v isa AbstractString ? parse(Int, v) : Int(v)
    end
    first_obs_ispresent = false
    first_obs = 1
    if haskey(options, "first_obs")
        first_obs = obsindex("first_obs")
        if isnumber(options["first_obs"])
            first_obs < 1 && error("$(caller)_FILE: first_obs must be a positive number")
            first_obs > nobs0 &&
                error("$(caller)_FILE: first_obs = $first_obs is larger than the number of observations in the data file ($nobs0)")
        end
        if haskey(options, "first_simulation_period")
            fs = obsindex("first_simulation_period")
            if first_obs != fs - L
                fsname = isnumber(options["first_simulation_period"]) ? string(fs) : obsname(fs)
                error("$(caller)_FILE: first_obs = $(obsname(first_obs)) and first_simulation_period = $fsname have values inconsistent with a maximum lag of $L periods")
            end
        end
        first_obs_ispresent = true
    elseif haskey(options, "first_simulation_period")
        fs = obsindex("first_simulation_period")
        if isnumber(options["first_simulation_period"])
            fs < L && error("$(caller)_FILE: first_simulation_period = $fs must be larger than the maximum lag ($L)")
            fs > nobs0 &&
                error("$(caller)_FILE: first_simulation_period = $fs is larger than the number of observations in the data file ($nobs0)")
        end
        first_obs = fs - L
        first_obs_ispresent = true
    end
    if haskey(options, "last_obs")
        last_obs = obsindex("last_obs")
        if isnumber(options["last_obs"])
            last_obs > nobs0 &&
                error("$(caller)_FILE: last_obs = $last_obs is larger than the number of observations in the dataset ($nobs0)")
        else
            last_obs > nobs0 &&
                error("$(caller)_FILE: last_obs = $(obsname(last_obs)) is larger than the number of observations in the dataset ($(obsname(nobs0)))")
        end
        if first_obs_ispresent
            nobs > 0 && last_obs != first_obs + nobs - 1 && assertion()
        else
            nobs > 0 && assertion()
        end
    elseif nobs > 0
        assertion()
    else
        last_obs = nobs0
    end
    if haskey(options, "last_simulation_period")
        lastsim = obsindex("last_simulation_period")
        lastsim <= last_obs - lead ||
            error("$(caller)_FILE: LAST_SIMULATION_PERIOD is too large compared to the available data.")
        last_obs = lastsim + lead
        p = lastsim - (first_obs + L) + 1
    else
        p = (last_obs - lead) - (first_obs + L) + 1
    end
    (first_obs < 1 || last_obs < first_obs) &&
        error("$(caller)_FILE: the observations $(obsname(first_obs)) to $(obsname(last_obs)) are not in the data file ($(obsname(1)) to $(obsname(nobs0)))")
    series = Matrix{Float64}(coalesce.(table[first_obs:last_obs, :], NaN))
    context.workspaces[:initval_series] = series
    context.workspaces[:initval_file_periods] = p
    return series
end

function param_init!(context::Context, field::Dict{String,Any})
    params = context.work.params
    symboltable::Dict{String,DynareSymbol} = context.symboltable
    s = symboltable[field["name"]::String]
    k = s.orderintype::Int64
    params[k] = Float64(dynare_parse_eval(field["value"]::String, context))
end

function initval!(context::Context, field::Dict{String,Any})
    ensure_model_functions!(context)
    symboltable = context.symboltable
    m = context.models[1]
    work = context.work
    work.initval_endogenous = zeros(m.endogenous_nbr, 1)
    work.initval_exogenous = zeros(m.exogenous_nbr, 1)
    work.initval_exogenous_deterministic = zeros(m.exogenous_deterministic_nbr, 1)
    xs = [Endogenous, Exogenous, ExogenousDeterministic]
    xw = [work.initval_endogenous, work.initval_exogenous, work.initval_exogenous_deterministic]
    for v in field["vals"]
        s = symboltable[v["name"]::String]
        typ = s.symboltype
        k = s.orderintype::Int64
        value = dynare_parse_eval(v["value"]::String, context, xs = xs, xw = xw)
        if typ == Endogenous
            work.initval_endogenous[k, 1] = value
        elseif typ == Exogenous
            work.initval_exogenous[k, 1] = value
        elseif typ == ExogenousDeterministic
            work.initval_exogenous_deterministic[k, 1] = value
        else
            throw(error("$(v["name"]) can't be set in INITVAL"))
        end
    end
    params = context.work.params
    DFunctions.static_auxiliary_variables!(work.initval_endogenous, work.initval_exogenous, params)
    # MATLAB's initval sets oo_.steady_state and oo_.exo_steady_state: the start values of the
    # next steady and the steady state used by perfect_foresight_setup when there is no steady
    trends = context.results.model_results[1].trends
    trends.endogenous_steady_state = Vector{Float64}(vec(work.initval_endogenous))
    trends.exogenous_steady_state = Vector{Float64}(vec(work.initval_exogenous))
    # MATLAB's oo_.exo_det_steady_state (the deterministic exogenous variables of initval)
    trends.exogenous_det_steady_state = Vector{Float64}(vec(work.initval_exogenous_deterministic))
end

function endval!(context::Context, field::Dict{String,Any})
    ensure_model_functions!(context)
    if haskey(field, "learnt_in")
        learnt_endval!(context, field)
        return nothing
    end
    symboltable = context.symboltable
    m = context.models[1]
    work = context.work
    trends = context.results.model_results[1].trends
    # MATLAB's endval: oo_.initial_steady_state = oo_.steady_state (the values or the steady
    # state current at this point); the endval values replace those of the variables they
    # set, the others keep their current value
    if context.modfileinfo.has_endval && !isempty(trends.endogenous_terminal_steady_state)
        initial_y = Vector{Float64}(trends.endogenous_terminal_steady_state)
        initial_x = Vector{Float64}(trends.exogenous_terminal_steady_state)
    else
        initial_y = isempty(trends.endogenous_steady_state) ? zeros(m.endogenous_nbr) :
            Vector{Float64}(trends.endogenous_steady_state)
        initial_x = isempty(trends.exogenous_steady_state) ? zeros(m.exogenous_nbr) :
            Vector{Float64}(trends.exogenous_steady_state)
    end
    work.endval_endogenous = reshape(copy(initial_y), m.endogenous_nbr, 1)
    work.endval_exogenous = reshape(copy(initial_x), m.exogenous_nbr, 1)
    work.endval_exogenous_deterministic = zeros(m.exogenous_deterministic_nbr,1)
    xs = [Endogenous, Exogenous, ExogenousDeterministic]
    xw = [work.endval_endogenous, work.endval_exogenous, work.endval_exogenous_deterministic]
    for v in field["vals"]
        s = symboltable[v["name"]::String]
        typ = s.symboltype
        k = s.orderintype::Int64
        value = dynare_parse_eval(v["value"]::String, context, xs = xs, xw = xw)
        if typ == Endogenous
            work.endval_endogenous[k] = value
        elseif typ == Exogenous
            work.endval_exogenous[k] = value
        elseif typ == ExogenousDeterministic
            work.endval_exogenous_deterministic[k] = value
        else
            throw(error("$(v["name"]) can't be set in ENDVAL"))
        end
    end
    params = context.work.params
    DFunctions.static_auxiliary_variables!(work.endval_endogenous, work.endval_exogenous, params)
    trends.endogenous_steady_state = initial_y
    trends.exogenous_steady_state = initial_x
    trends.endogenous_terminal_steady_state = Vector{Float64}(vec(work.endval_endogenous))
    trends.exogenous_terminal_steady_state = Vector{Float64}(vec(work.endval_exogenous))
    context.modfileinfo.initval_is_reset = false
    return nothing
end

"""
    learnt_endval!(context, field)

`endval(learnt_in=...)` block: stored for `perfect_foresight_with_expectation_errors_setup`
(MATLAB's `oo_.pfwee.terminal_info`): a list of `(learnt_in, exo_id, type, value)`.
"""
function learnt_endval!(context::Context, field::Dict{String,Any})
    if !haskey(context.workspaces, :learnt_endval)
        context.workspaces[:learnt_endval] = Tuple{Any,Int,Symbol,Float64}[]
    end
    list = context.workspaces[:learnt_endval]::Vector{Tuple{Any,Int,Symbol,Float64}}
    learnt_in = learnt_in_value(field["learnt_in"])
    for v in field["vals"]
        s = context.symboltable[v["name"]::String]
        s.symboltype == Exogenous ||
            error("endval(learnt_in=...): only exogenous variables can be set ($(v["name"]))")
        push!(list, (learnt_in, s.orderintype, Symbol(get(v, "type", "level")),
                     Float64(dynare_parse_eval(v["value"]::String, context))))
    end
    return nothing
end

"""
    DeterministicShock

A deterministic shock of a `shocks` or `mshocks` block, kept as declared (MATLAB's
`M_.det_shocks`) and applied by `perfect_foresight_setup`: `periods` are integers or dates
(strings `dates('...')` as given by the preprocessor), `type` is `:level`,
`:multiply_steady_state` or `:multiply_initial_steady_state`, `learnt_in` the informational
period (1 for an ordinary `shocks` block) and `learnt_type` `:level`, `:add` or `:multiply`
for `shocks(learnt_in=...)`. `exo_det` is true for a deterministic exogenous variable (`varexo_det`;
`exo_id` is then its index among them), as MATLAB's `M_.det_shocks(i).exo_det`.
"""
struct DeterministicShock
    exo_id::Int
    periods::Vector{Any}
    value::Float64
    type::Symbol
    learnt_in::Any    # an Int (period) or a date (learnt_in_value)
    learnt_type::Symbol
    exo_det::Bool
end
DeterministicShock(exo_id, periods, value, type, learnt_in, learnt_type) =
    DeterministicShock(exo_id, periods, value, type, learnt_in, learnt_type, false)

function deterministic_shocks(context::Context)
    if !haskey(context.workspaces, :deterministic_shocks)
        context.workspaces[:deterministic_shocks] = DeterministicShock[]
    end
    return context.workspaces[:deterministic_shocks]::Vector{DeterministicShock}
end

shock_period_list(p1::Integer, p2::Integer) = collect(Any, p1:p2)
function shock_period_list(p1, p2)
    # simulation_date (perfectforesight/deterministic_simulation.jl) also reads annual dates and the sum of a date and an
    # integer (2000Q1+2, which the preprocessor writes dates('2000Q1')+2)
    d1 = simulation_date(p1)
    d2 = simulation_date(p2)
    return Any[shift_date(d1, k) for k in 0:date_index(d2)-date_index(d1)]
end

# dates as ExtendedDates periods (Dates.UTInstant): integer index and shift
date_index(d) = Dates.value(d.periods)
shift_date(d, k::Integer) = typeof(d)(typeof(d.periods)(date_index(d) + k))

"""
    parse_dynare_date(s)

A date of the preprocessor's JSON (`dates('2020Q1')`, or `2020Q1`) as an ExtendedDates period.
"""
function parse_dynare_date(s)
    s isa AbstractString || return s
    m = match(r"dates\('([^']*)'\)", s)
    str = isnothing(m) ? s : m.captures[1]
    # Dynare's 2020Q1, 2020M3 are written 2020-Q1, 2020-M3 for ExtendedDates
    m2 = match(r"^(-?\d+)([QqMmWwSsHh])(\d+)$", str)
    isnothing(m2) || (str = m2.captures[1] * "-" * uppercase(m2.captures[2]) * m2.captures[3])
    return periodparse(str)
end

function store_deterministic_shocks!(context::Context, list, type::Symbol; learnt_in = 1,
                                     overwrite = false)
    shocks = deterministic_shocks(context)
    symboltable = context.symboltable
    for s in list
        i = symboltable[s["var"]].orderintype
        exo_det = symboltable[s["var"]].symboltype == ExogenousDeterministic
        overwrite && filter!(d -> !(d.exo_id == i && d.exo_det == exo_det && d.learnt_in == learnt_in), shocks)
        for v in s["values"]
            val = Float64(dynare_parse_eval(v["value"], context))
            lt = Symbol(get(v, "type", "level"))
            push!(shocks, DeterministicShock(i, shock_period_list(v["period1"], v["period2"]),
                                             val, type, learnt_in, lt, exo_det))
        end
    end
end

function shocks!(context::Context, field::Dict{String,Any})
    if haskey(field, "learnt_in")
        # shocks(learnt_in=...): only used by perfect_foresight_with_expectation_errors
        store_deterministic_shocks!(context, field["learnt_shocks"], :level,
                                    learnt_in = learnt_in_value(field["learnt_in"]),
                                    overwrite = get(field, "overwrite", false))
        return nothing
    end
    # skew (Dynare 7.0 and later; the preprocessor of DynarePreprocessor_jll rejects it, the 7.2
    # one writes a `skewness` list): MATLAB keeps the nonzero entries in M_.Skew_e and then draws
    # skew-normal shocks (simult.m, stoch_simul.m, csn_update_specification.m). Not ported.
    for s in get(field, "skewness", Any[])
        v = s["skewness"]
        value = v isa Number ? Float64(v) : Float64(dynare_parse_eval(string(v), context))
        value == 0 ||
            error("shocks: skew is not supported by Dynare.jl (skew $(s["name"]) = $value; MATLAB Dynare 7.2 " *
                  "draws skew-normal shocks from M_.Skew_e)")
    end
    observed_variables = context.work.observed_variables
    Sigma = context.models[1].Sigma_e
    Sigma_m = context.work.Sigma_m
    shocks = context.work.shocks
    symboltable = context.symboltable
    if get(field, "overwrite", false)
        # shocks(overwrite): what the preprocessor writes before the statements of the block
        # (Dynare 7.2's ShocksStatement: M_.det_shocks = struct([]); M_.Sigma_e = zeros;
        # M_.Correlation_matrix = eye; M_.H = zeros; M_.Correlation_matrix_ME = eye), also for a
        # block with deterministic shocks only. (M_.sigma_e_is_diagonal, set to 1 there, has no
        # counterpart: Dynare.jl tests isdiag(Sigma_e) where MATLAB reads it)
        reset_covariances!(context)
        empty!(deterministic_shocks(context))
    end
    set_variance!(Sigma, Sigma_m, field["variance"], symboltable, observed_variables)
    set_stderr!(Sigma, Sigma_m, field["stderr"], symboltable, observed_variables)
    set_covariance!(Sigma, Sigma_m, field["covariance"], symboltable, observed_variables)
    set_correlation!(Sigma, Sigma_m, field["correlation"], symboltable, observed_variables;
                     correlation_matrix = context.work.Correlation_matrix,
                     correlation_matrix_ME = context.work.Correlation_matrix_ME)
    # the calibration that estimation starts from (MATLAB's check_for_calibrated_covariances.m
    # reads M_.Sigma_e and M_.H when the estimation starts)
    context.work.calibrated_Sigma_e .= Sigma
    context.work.calibrated_Sigma_m .= Sigma_m
    if haskey(field, "deterministic_shocks")
        store_deterministic_shocks!(context, field["deterministic_shocks"], :level)
        # the shocks on the stochastic exogenous variables (varexo; those on varexo_det are only in
        # deterministic_shocks(context))
        xshocks = filter(s -> symboltable[s["var"]].symboltype == Exogenous, field["deterministic_shocks"])
        if !isempty(xshocks) && all(s -> all(v -> v["period1"] isa Integer, s["values"]), xshocks)
            # former representation, used by the perfect_foresight! keyword interface
            context.work.shocks = 
                set_deterministic_shocks!(
                        xshocks,
                        symboltable,
                        context.models[1].exogenous_nbr,
                        context.results.model_results[1].trends.exogenous_steady_state,
                )
        end
    end
end

"""
    reset_covariances!(context)

The reset of `shocks(overwrite)` (Dynare 7.2's preprocessor writes it at the top of the block): the
covariance matrices of the shocks (`Sigma_e`) and of the measurement errors (`Sigma_m`, MATLAB's
`M_.H`) to zero, the correlation matrices of the `corr` statements (`M_.Correlation_matrix`,
`M_.Correlation_matrix_ME`) to the identity.
"""
function reset_covariances!(context::Context)
    fill!(context.models[1].Sigma_e, 0.0)
    fill!(context.work.Sigma_m, 0.0)
    for C in (context.work.Correlation_matrix, context.work.Correlation_matrix_ME)
        fill!(C, 0.0)
        for i in 1:min(size(C)...)
            C[i, i] = 1.0
        end
    end
    return context
end

"""
    mshocks!(context, field)

`mshocks` block: deterministic shocks given as multiples of the steady state of the exogenous
variables (with `relative_to_initval`, of the initial steady state), applied by
`perfect_foresight_setup` (MATLAB's `make_ex_.m`).
"""
function mshocks!(context::Context, field::Dict{String,Any})
    if get(field, "overwrite", false)
        empty!(deterministic_shocks(context))
    end
    type = get(field, "relative_to_initval", false) ? :multiply_initial_steady_state : :multiply_steady_state
    store_deterministic_shocks!(context, field["deterministic_shocks"], type)
    return nothing
end

"""
    scenario!(; name=Symbol, period::PeriodSinceEpoch, value<:Number, context::Context=context,
      exogenous::Symbol=Symbol(), infoperiod::PeriodSinceEpoch=Undated(1)) 

# Keyword arguments

- `name::Symbol`: the name of an endogenous or exogenous variable [required]
- `period::PeriodSinceEpoch`: the period in which the value is set
- `value<:PeriodSinceEpoch`: the value of the endogenous or exogenous variables
- context: the context is which the function operates (optional,
  default = context)
- exogenous: when an endogenous variable is set, the name of the
  exogenous that must be freed (required when an endogenous variables
  is set)
- infoperiod: the period in which the information is learned
  (optional, default = Undated(1))
"""
function scenario!(; 
                   name::Symbol,
                   period::PeriodsSinceEpoch,
                   value::Float64,
                   context::Context = context,
                   infoperiod::PeriodsSinceEpoch = Undated(1),
                   exogenous::Symbol = Symbol()
                   )
    scenario = context.work.scenario
    if haskey(scenario, infoperiod)
        if haskey(scenario[infoperiod], period)
            scenario[infoperiod][period][name] = (value => exogenous)
        else
            scenario[infoperiod][period] = Dict(name => (value => exogenous))
        end
    else
        scenario[infoperiod] = Dict(period => Dict(name => (value => exogenous)))
    end
end
               
function set_variance!(
    Sigma::Matrix{Float64},
    Sigma_m::Matrix{Float64},
    variance::Vector{Any},
    symboltable::SymbolTable,
    observed_variables
)
    for v in variance
        value = dynare_parse_eval(v["variance"]::String, context)
        sv = symboltable[v["name"]]
        if sv.symboltype == Exogenous
            k = sv.orderintype
            Sigma[k, k] = value
        elseif sv.symboltype === Endogenous
            k = findfirst(ov -> ov == v["name"], observed_variables)
            Sigma_m[k, k] = value
        end 
    end
end

function set_stderr!(
    Sigma::Matrix{Float64}, 
    Sigma_m::Matrix{Float64},
    stderr::Vector{Any}, 
    symboltable::SymbolTable,
    observed_variables
)
    for s in stderr
        value = dynare_parse_eval(s["stderr"]::String, context)
        sv = symboltable[s["name"]]
        if sv.symboltype == Exogenous
            k = sv.orderintype
            Sigma[k, k] = value * value
        elseif sv.symboltype === Endogenous
            k = findfirst(ov -> ov == s["name"], observed_variables)
            Sigma_m[k, k] = value * value
        end 
    end
end

function set_covariance!(
    Sigma::Matrix{Float64},
    Sigma_m::Matrix{Float64},
    covariance::Vector{Any},
    symboltable::SymbolTable,
    observed_variables
)
    for c in covariance
        sv1 = symboltable[c["name"]]
        sv2 = symboltable[c["name2"]]
        value = dynare_parse_eval(c["covariance"]::String, context)
        if sv1.symboltype == Exogenous
            k1 = sv1.orderintype
            k2 = sv2.orderintype
            Sigma[k1, k2] = value
            Sigma[k2, k1] = value
        elseif sv1.symboltype === Endogenous
            k1 = findfirst(==(c["name"]), observed_variables)
            k2 = findfirst(==(c["name2"]), observed_variables)
            Sigma_m[k1, k2] = value
            Sigma_m[k2, k1] = value
        end 
    end
end

# `corr` in a shocks block: the covariance from the variances set so far, and the correlation
# itself in `correlation_matrix` (shocks) or `correlation_matrix_ME` (measurement errors), as the
# MATLAB code that the preprocessor writes (M_.Correlation_matrix, M_.Correlation_matrix_ME)
function set_correlation!(
    Sigma::Matrix{Float64},
    Sigma_m::Matrix{Float64},
    correlation::Vector{Any},
    symboltable::SymbolTable,
    observed_variables;
    correlation_matrix::Union{Nothing, Matrix{Float64}} = nothing,
    correlation_matrix_ME::Union{Nothing, Matrix{Float64}} = nothing
)
    for c in correlation
        value = dynare_parse_eval(c["correlation"]::String, context)
        sv1 = symboltable[c["name"]]
        sv2 = symboltable[c["name2"]]
        if sv1.symboltype == Exogenous
            k1 = sv1.orderintype
            k2 = sv2.orderintype
            x = sqrt(Sigma[k1, k1] * Sigma[k2, k2]) * value
            Sigma[k1, k2] = x
            Sigma[k2, k1] = x
            if correlation_matrix !== nothing
                correlation_matrix[k1, k2] = value
                correlation_matrix[k2, k1] = value
            end
        elseif sv1.symboltype === Endogenous
            k1 = findfirst(==(c["name"]), observed_variables)
            k2 = findfirst(==(c["name2"]), observed_variables)
            x = sqrt(Sigma_m[k1, k1] * Sigma_m[k2, k2]) * value
            Sigma_m[k1, k2] = x
            Sigma_m[k2, k1] = x
            if correlation_matrix_ME !== nothing
                correlation_matrix_ME[k1, k2] = value
                correlation_matrix_ME[k2, k1] = value
            end
        end 
    end
end

function set_deterministic_shocks!(
    shocks::Vector{Any},
    symboltable::SymbolTable,
    exogenous_nbr::Int64,
    exogenous_steady_state::Vector{Float64},
)
    pmax = maximum((s) -> maximum(p -> p["period2"], s["values"]), shocks)::Int64
    x= Vector{Float64}(undef, pmax * exogenous_nbr)
    x .= repeat(exogenous_steady_state, pmax)
    for s in shocks
        for v in s["values"]
            i = symboltable[s["var"]].orderintype
            d1 = v["period1"]
            d2 = v["period2"]
            val = dynare_parse_eval(v["value"], context)
            set_exogenous(x, i, d1, d2, val, exogenous_nbr)
        end
    end
    return x
end

function set_exogenous(
    x::Vector{Float64},
    i::Int64,
    p1::Int64,
    p2::Int64,
    v::Real,
    exogenous_nbr::Int64,
)
    # period 0 is allowed in a shocks block (evaluate_planner_objective); x starts at period 1
    p1 = max(p1, 1)
    offset = (p1 - 1) * exogenous_nbr
    for p = p1:p2
        x[offset + i] = v
        offset += exogenous_nbr
    end
end

function load_params!(context::Context, filename::String)
    param_nbr = context.models[1].parameter_nbr
    parameters = context.work.params
    symboltable = context.symboltable
    open(filename) do io
        variables = []
        param_names = get
        for line in readlines(io)
            elem = split(line)
            if haskey(symboltable, elem[1])
                s = symboltable[elem[1]]
                if s.symboltype == Parameter
                    k = s.orderintype::Int64
                    parameters[k] = parse(Float64, elem[2])
                end
            end
        end
    end
end

function load_steadystate!(context::Context, filename::String)
    ensure_model_functions!(context)
    endogenous = context.results.model_results[1].trends.endogenous_steady_state
    exogenous = context.results.model_results[1].trends.exogenous_steady_state
    exogenous_det = context.results.model_results[1].trends.exogenous_det_steady_state
    parameters = context.work.params
    symboltable = context.symboltable
    open(filename) do io
        variables = []
        param_names = get
        for line in readlines(io)
            elem = split(line)
            if haskey(symboltable, elem[1])
                s = symboltable[elem[1]]
                k = s.orderintype::Int64
                if s.symboltype == Endogenous
                    endogenous[k] = parse(Float64, elem[2])
                elseif s.symboltype == Exogenous
                    exogenous[k] = parse(Float64, elem[2])
                elseif s.symboltype == ExogenousDeterministic
                    exogenous_det[k] = parse(Float64, elem[2])
                end
            end
        end
    end
    DFunctions.static_auxiliary_variables!(endogenous, exogenous, parameters)
end

"""
    load_params_and_steady_state(context, field)

`load_params_and_steady_state(FILENAME);`: the preprocessor reads the file (lines `name value`, as
`save_params_and_steady_state` writes them; it warns about unknown names) when it processes the
`.mod` file, and writes the values as assignments in MATLAB's driver: parameters (`M_.params`), steady state
of the endogenous and exogenous variables (`oo_.steady_state`, `oo_.exo_steady_state`,
`oo_.exo_det_steady_state`), then the auxiliary variables are completed. Names that the file does not
give keep their values. Ported from the driver code of Dynare 7.2's preprocessor.
"""
function load_params_and_steady_state(context::Context, field)
    ensure_model_functions!(context)
    st = context.symboltable
    work = context.work
    m = context.models[1]
    trends = context.results.model_results[1].trends
    endval = context.modfileinfo.has_endval
    ys, xs = current_steady_state(context)
    xds = isempty(trends.exogenous_det_steady_state) ? zeros(m.exogenous_deterministic_nbr) :
          Vector{Float64}(trends.exogenous_det_steady_state)
    for v in field["values"]
        symb = st[v["name"]]
        value = dynare_parse_eval(v["value"], context)
        if symb.symboltype == Endogenous
            ys[symb.orderintype] = value
        elseif symb.symboltype == Exogenous
            xs[symb.orderintype] = value
        elseif symb.symboltype == ExogenousDeterministic
            xds[symb.orderintype] = value
        elseif symb.symboltype == Parameter
            work.params[symb.orderintype] = value
        end
    end
    DFunctions.static_auxiliary_variables!(ys, xs, work.params)
    if endval
        trends.endogenous_terminal_steady_state = ys
        trends.exogenous_terminal_steady_state = xs
    else
        trends.endogenous_steady_state = ys
        trends.exogenous_steady_state = xs
        work.initval_endogenous = reshape(Vector{Union{Float64,Missing}}(ys), :, 1)
        work.initval_exogenous = reshape(Vector{Union{Float64,Missing}}(xs), :, 1)
    end
    trends.exogenous_det_steady_state = xds
    return nothing
end

"""
    save_params_and_steady_state(context, field)

`save_params_and_steady_state(FILENAME);` (ported from matlab/save_params_and_steady_state.m, Dynare
7.2): writes to `FILENAME` (relative to the current folder) a line `name value` (format `%.16g`) for
each parameter, endogenous (auxiliary ones included), exogenous and deterministic exogenous variable,
each in declaration order. The values are the current parameters and MATLAB's `oo_.steady_state`,
`oo_.exo_steady_state` and `oo_.exo_det_steady_state` (of the last `initval`/`endval` block or
`steady`; the terminal side after an `endval`).
"""
function save_params_and_steady_state(context, field)
    m = context.models[1]
    st = context.symboltable
    trends = context.results.model_results[1].trends
    ys, xs = current_steady_state(context)
    xds = isempty(trends.exogenous_det_steady_state) ? zeros(m.exogenous_deterministic_nbr) :
          trends.exogenous_det_steady_state
    filename = String(field["filename"])
    io = try
        open(filename, "w")
    catch
        error("SAVE_PARAMS_AND_STEADY_STATE: Can't open $filename")
    end
    try
        for (names, values) in ((get_parameter(st), context.work.params), (get_endogenous(st), ys),
                                (get_exogenous(st), xs), (get_exogenousdeterministic(st), xds))
            for (i, name) in enumerate(names)
                @printf(io, "%s %.16g\n", name, coalesce(values[i], NaN))
            end
        end
    finally
        close(io)
    end
    return nothing
end

function homotopy_setup!(context, field)
    st = context.symboltable
    hs = context.work.homotopy_setup
    empty!(hs)
    for v in field["values"]
        sv = v["initial_value"]
        startvalue = (sv  == "NaN") ? missing : dynare_parse_eval(sv, context)
        endvalue = dynare_parse_eval(v["final_value"], context)
        vn = v["name"]
        vt = st[vn].symboltype
        index = st[vn].orderintype
        push!(hs, (name = Symbol(vn), type = vt, index = index, endvalue = endvalue, startvalue = startvalue))
    end
end
                         
"""
    initialize_from_other_models!(sources::String...; context::Context=context)

set parameter values and initval from the symbols found in the results of one or several models.
The first value found is used and following sources in the list are ignored.

# Keyword arguments
- `context::Context = context`: context in which the values are updated
"""
function initialize_from_other_models!(sources::String...; context::Context=context)
    csources = []
    for m in sources
        c = deserialize(joinpath(m, "output", "$(m).jls"))
        push!(csources, c)
    end 

    allocate_initval!(context)
    symboltable = context.symboltable
    work = context.work

    for p in get_parameter(symboltable)
        index = symboltable[p].orderintype
        work.params[index] = get_value(p, csources)
    end
    for v in get_endogenous(symboltable)
        index = symboltable[v].orderintype
        work.initval_endogenous[index] = get_value(v, csources)
    end
    for v in get_exogenous(symboltable)
        index = symboltable[v].orderintype
        work.initval_exogenous[index] = get_value(v, csources)
    end
    for v in get_exogenousdeterministic(symboltable)
        index = symboltable[v].orderintype
        work.initval_exogenous_determinstic[index] = get_value(v, csources)
    end
    return nothing
end

function allocate_initval!(context)
    model = context.models[1]
    work = context.work
    work.initval_endogenous = zeros(model.endogenous_nbr,1)
    work.initval_exogenous = zeros(model.exogenous_nbr,1)
    work.initval_exogenous_deterministic = zeros(model.exogenous_deterministic_nbr, 1)
end

function allocate_endval!(context)
    model = context.models[1]
    work = context.work
    work.endval_endogenous = zeros(model.endogenous_nbr)
    work.endval_exogenous = zeros(model.exogenous_nbr)
    work.endval_exogenous_deterministic = zeros(model.exogenous_deterministic_nbr)
end

"""
    initialize_endval_from_other_models!(sources::String...; context::Context=context)

sets parameter values and endval from the symbols found in results from one or several models.
The first value found is used and following sources in the list are ignored.

# Keyword arguments
- `context::Context = context`: context in which the values are updated
"""
function initialize_endval_from_other_models!(sources::String...; context::Context=context)
    allocate_endval!(contex)
    symboltable = context.symboltable
    work = context.work
    
    for v in get_endogenous(symboltable)
        index = symboltable[v].orderintype
        work.endval_endogenous[index] = get_value(v, csources)
    end
    for v in get_exogenous(symboltable)
        index = symboltable[v].orderintype
        work.endval_exogenous[index] = get_value(v, csources)
    end
    for v in get_exogenousdeterministic(symboltable)
        index = symboltable[v].orderintype
        work.endval_exogenous_deterministic[index] = get_value(v, csources)
    end
    return nothing
end

function get_value(symbol, csources)
    for context in csources
        try
            return get_symbol_value(context, symbol)
        catch e
        end
    end
    error("Symbol $symbol not found")
end

function get_symbol_value(context, s)
    symboltable = context.symboltable
    trends = context.results.model_results[1].trends
    type = symboltable[s].symboltype
    index = symboltable[s].orderintype
    if type == Parameter
        return context.work.params[index]
    elseif type == Endogenous
        return trends.endogenous_steady_state[index]
    elseif type == Exogenous
        return trends.exogenous_steady_state[index]
    elseif type == ExogenousDeterministic
        return trends.exogenous_det_steady_state[index]
    else
        error("Unknown type $type")
    end
end
