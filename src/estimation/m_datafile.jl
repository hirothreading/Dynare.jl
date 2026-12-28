# The datafile option of estimation with a MATLAB script (.m) as data file.
#
# MATLAB runs the script (matlab/load_m_file_data_legacy.m, called by matlab/utilities/dataset/makedataset.m, Dynare 7.2) and takes the vectors named as the
# observed variables. Dynare.jl runs no MATLAB code: it reads a script made of assignments of numbers, and refuses any other statement.

# the statements of a MATLAB script, without comments and continuation marks; a newline inside brackets is kept (it separates rows)
function matlab_statements(text::AbstractString, path::AbstractString)
    statements = String[]
    current = IOBuffer()
    depth = 0
    quoted = false
    block = false
    finish!() = (s = strip(String(take!(current))); isempty(s) || push!(statements, s))
    for line in split(replace(text, "\r" => ""), '\n')
        if block || strip(line) == "%{"
            block = strip(line) != "%}"
            continue
        end
        continued = false
        previous = '\n'
        i = firstindex(line)
        while i <= lastindex(line)
            c = line[i]
            if quoted
                c == '\'' && (quoted = false)
            elseif c == '%'
                break
            elseif startswith(SubString(line, i), "...")
                continued = true
                break
            elseif c == '\'' && !(isletter(previous) || isdigit(previous) || previous in ('_', ')', ']', '}', '.', '\''))
                quoted = true
            elseif c in ('[', '(', '{')
                depth += 1
            elseif c in (']', ')', '}')
                depth -= 1
            elseif depth == 0 && c in (';', ',')
                finish!()
                previous = c
                i = nextind(line, i)
                continue
            end
            print(current, c)
            previous = c
            i = nextind(line, i)
        end
        quoted && error("datafile: $path: a string isn't closed: $line")
        continued ? print(current, ' ') : depth == 0 ? finish!() : print(current, '\n')
    end
    depth == 0 || error("datafile: $path: a bracket isn't closed")
    finish!()
    return statements
end

# a number of MATLAB, or nothing
function matlab_literal(t::AbstractString)
    occursin(r"^[+-]?(\d+\.?\d*|\.\d+)([eEdD][+-]?\d+)?$", t) && return parse(Float64, replace(t, r"[dD]" => "e"))
    m = match(r"^([+-]?)(NaN|nan|NA|Inf|inf)$", t)
    m === nothing && return nothing
    v = lowercase(m[2]) == "inf" ? Inf : NaN
    return m[1] == "-" ? -v : v
end

"""
    read_m_datafile(path) -> Dict{String, Matrix{Float64}}

The numeric variables that the MATLAB script `path` defines, if it only has assignments of a number or of a matrix of numbers (`x = [1 2; 3 4];`, transposed or
not) and of strings, which are skipped (`INIT__ = '1990Q1';`; as in MATLAB, `datafile` doesn't date the sample by it). Any other statement is an error.
"""
function read_m_datafile(path::AbstractString)
    variables = Dict{String, Matrix{Float64}}()
    refuse(s) = error("datafile: $path: Dynare.jl reads only assignments of numbers in a .m file (name = [1; 2; 3];) and can't run this MATLAB statement: " *
                      first(replace(s, '\n' => ' '), 80) * ". Save the data as .csv or .mat")
    for s in matlab_statements(read(path, String), path)
        m = match(r"^([A-Za-z]\w*)\s*=\s*(.*)$"s, s)
        m === nothing && refuse(s)
        name, value = String(m[1]), strip(m[2])
        occursin(r"^'[^']*'$", value) && continue
        x = matlab_literal(value)
        if x !== nothing
            variables[name] = fill(x, 1, 1)
            continue
        end
        b = match(r"^\[([^\[\]]*)\]\s*(\.?'|)$"s, value)
        b === nothing && refuse(s)
        rows = [split(r, r"[\s,]+"; keepempty = false) for r in split(b[1], r"[;\n]")]
        filter!(!isempty, rows)
        values = [matlab_literal(t) for r in rows for t in r]
        any(isnothing, values) && refuse(s)
        allequal(length.(rows)) || error("datafile: $path: the rows of $name have different lengths")
        M = isempty(rows) ? zeros(0, 0) : permutedims(reshape(Float64.(values), length(rows[1]), length(rows)))
        variables[name] = isempty(b[2]) ? M : permutedims(M)
    end
    return variables
end

"""
    estimation_m_datafile!(context, opt)

With a `.m` file as `datafile`, puts its sample (the observed variables from row `first_obs`, `nobs` rows) in `opt["data"]`, the keyword arguments of
[`EstimationOptions`](@ref), in the place of the file. MATLAB's errors: a missing observed variable, one that isn't a vector, vectors of
different lengths.
"""
function estimation_m_datafile!(context::Context, opt::Dict{String, Any})
    datafile = String(get(opt, "datafile", ""))
    isempty(datafile) && return nothing
    ext = lowercase(splitext(datafile)[2])
    isempty(ext) || ext == ".m" || return nothing
    path = resolve_datafile(datafile; readable = (".csv", ".mat", ".m"))
    lowercase(splitext(path)[2]) == ".m" || return nothing
    isfile(path) || error("datafile: I can't find the file $path")
    variables = read_m_datafile(path)
    varobs = String.(context.work.observed_variables)
    missing_names = setdiff(varobs, keys(variables))
    isempty(missing_names) || error("datafile: $path: Some variables are missing ($(join(missing_names, " ")))!")
    matrices = [v for v in varobs if minimum(size(variables[v])) != 1]
    isempty(matrices) || error("datafile: $path: Observed variables should be provided as vectors ($(join(matrices, ", ")) are not vectors)!")
    n = length(variables[varobs[1]])
    for v in varobs
        length(variables[v]) == n ||
            error("datafile: $path: All vectors must have the same number of elements ($(varobs[1]) has $n elements while $v has $(length(variables[v])) elements)!")
    end
    first_obs = get(opt, "first_obs", 1)
    last_obs = haskey(opt, "nobs") ? first_obs + opt["nobs"] - 1 : n
    1 <= first_obs <= last_obs <= n || error("datafile: $path has $n observations: first_obs = $first_obs and the last observation $last_obs aren't in it")
    data = reduce(hcat, [vec(variables[v]) for v in varobs])[first_obs:last_obs, :]
    sample = Matrix{Union{Float64, Missing}}(data)
    sample[isnan.(data)] .= missing
    opt["data"] = AxisArrayTable(sample, Undated(first_obs):Undated(last_obs), Symbol.(varobs))
    delete!(opt, "datafile")
    delete!(opt, "nobs")
    context.work.datafile = path      # the later commands that need the data refuse it (resolve_datafile)
    return nothing
end
