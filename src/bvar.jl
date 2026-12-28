# Bayesian VAR models à la Sims: bvar_density, bvar_irf, bvar_forecast
#
# Ported from MATLAB Dynare 7.2 (GPL-3): matlab/+bvar/toolbox.m, density.m, irf.m, forecast.m and graph_init.m,
# matlab/distributions/rand_inverse_wishart.m and rand_matrix_normal.m. Copyright © 2003-2007 Christopher Sims,
# © 2007-2025 Dynare Team. varprior, rfvar3 and matrictint are Sims' VARtools routines, as +bvar has them.
# Parity test: test/parity/bvar.

#
# The options, which are global in MATLAB
#

"""
    BvarOptions

MATLAB's `options_` fields that the BVAR commands read, with Dynare 7.2's defaults (`nothing`: NaN). They are kept from
one command to the next (`context.workspaces[:bvar_options]`), and a BVAR command takes the ones that the `estimation`,
`calib_smoother` and `stoch_simul` commands before it have set (see [`bvar_command!`](@ref)).
"""
Base.@kwdef mutable struct BvarOptions
    datafile::String = ""
    first_obs::Union{Nothing, Int} = nothing
    nobs::Union{Nothing, Vector{Int}} = nothing
    presample::Int = 0
    prefilter::Bool = false
    noconstant::Bool = false
    loglinear::Bool = false
    logdata::Bool = false
    bvar_prior_tau::Float64 = 3.0
    bvar_prior_decay::Float64 = 0.5
    bvar_prior_lambda::Float64 = 5.0
    bvar_prior_mu::Float64 = 2.0
    bvar_prior_omega::Float64 = 1.0
    bvar_prior_flat::Bool = false
    bvar_prior_train::Int = 0
    bvar_replic::Int = 2000
    conf_sig::Float64 = 0.6        # options_.bvar.conf_sig (the note bvar-a-la-sims.pdf says 0.9)
    forecast::Int = 0
    irf::Int = 40
end

# options_ field (also the key of the preprocessor's JSON) => field of BvarOptions
const BVAR_OPTION_FIELDS = Dict{String, Symbol}(
    "bvar.conf_sig" => :conf_sig,
    (string(f) => f for f in fieldnames(BvarOptions) if f != :conf_sig)...)

# the options of the three statements in the preprocessor's grammar
const BVAR_COMMON_OPTIONS = ("datafile", "first_obs", "nobs", "presample", "prefilter", "noconstant", "bvar_prior_tau",
                             "bvar_prior_decay", "bvar_prior_lambda", "bvar_prior_mu", "bvar_prior_omega",
                             "bvar_prior_flat", "bvar_prior_train")
const BVAR_COMMAND_OPTIONS = Dict("bvar_density" => BVAR_COMMON_OPTIONS,
                                  "bvar_forecast" => (BVAR_COMMON_OPTIONS..., "forecast", "bvar_replic", "bvar.conf_sig"),
                                  "bvar_irf" => ())

# what the other commands leave in the options_ fields that the BVAR commands read
const BVAR_SHARED_ESTIMATION_OPTIONS = ("datafile", "first_obs", "nobs", "presample", "prefilter", "loglinear", "logdata")
const BVAR_SHARED_OPTIONS = Dict("estimation" => (BVAR_SHARED_ESTIMATION_OPTIONS..., "forecast", "irf"),
                                 "calib_smoother" => BVAR_SHARED_ESTIMATION_OPTIONS,
                                 "stoch_simul" => ("irf",), "osr" => ("irf",), "ramsey_policy" => ("irf",),
                                 "discretionary_policy" => ("irf",))

function set_bvar_option!(o::BvarOptions, key::AbstractString, value)
    field = BVAR_OPTION_FIELDS[key]
    v = value isa AbstractVector && field != :nobs && length(value) == 1 ? only(value) : value
    invalid() = error("options_.$key = $value: this value is not supported by the BVAR commands")
    T = fieldtype(BvarOptions, field)
    if T == Bool
        v isa Real || invalid()
        setfield!(o, field, !iszero(v))
    elseif T == Float64
        v isa Real || invalid()
        setfield!(o, field, Float64(v))
    elseif T == String
        v isa AbstractString || invalid()
        setfield!(o, field, String(v))
    elseif v isa Real && isnan(v) && Nothing <: T
        setfield!(o, field, nothing)
    elseif field == :nobs
        all(x -> x isa Real && isinteger(x), v) || invalid()
        o.nobs = Int[x for x in v]
    else
        v isa Real && isinteger(v) || invalid()
        setfield!(o, field, Int(v))
    end
    return o
end

# A line of a .mod file `options_.<field> = <value>;` for the BVAR commands (the only way to give loglinear without an
# estimation, and the length and the confidence level of the IRFs: bvar_irf takes no option)
const BVAR_OPTION_LINE = r"^\s*options_\.([A-Za-z_]+(?:\.conf_sig)?)\s*=\s*('[^']*'|\"[^\"]*\"|[^\s;]+)\s*$"

function parse_bvar_option_line(line::AbstractString)
    settings = Pair{String, Any}[]
    for piece in split(line, ';')
        isempty(strip(piece)) && continue
        m = match(BVAR_OPTION_LINE, piece)
        (m === nothing || !haskey(BVAR_OPTION_FIELDS, m.captures[1])) && return nothing
        s = m.captures[2]
        value = s == "true" ? true : s == "false" ? false : first(s) in ('\'', '"') ? s[2:end-1] : tryparse(Float64, s)
        value === nothing && return nothing
        push!(settings, String(m.captures[1]) => value)
    end
    return isempty(settings) ? nothing : settings
end

"""
    is_bvar_option_line(field, statements) -> Bool

Whether the native statement `field` sets options (`options_.irf = 20;`) for the BVAR commands. Other commands of
Dynare.jl don't read such lines, so it is one only if BVAR commands, and no other command, follow it in the `.mod` file.
The line is then read by [`bvar_command!`](@ref).
"""
function is_bvar_option_line(field::AbstractDict, statements::AbstractVector)
    parse_bvar_option_line(field["string"]) === nothing && return false
    k = findfirst(s -> s === field, statements)
    k === nothing && return false
    names = [s["statementName"] for s in statements[(k + 1):end]]
    return any(n -> haskey(BVAR_COMMAND_OPTIONS, n), names) &&
           all(n -> haskey(BVAR_COMMAND_OPTIONS, n) || n in ("native", "verbatim"), names)
end

# nobs and first_obs after an estimation or a calib_smoother command, whose dynare_estimation_init.m sets options_.nobs to
# the size of the sample and options_.noconstant to 0; estimation (not calib_smoother) sets a missing first_obs to NaN again
function bvar_options_after_estimation!(o::BvarOptions, name::AbstractString, varobs::Vector{String})
    first_obs = something(o.first_obs, 1)
    if o.nobs === nothing && !isempty(o.datafile)
        o.nobs = [size(bvar_dataset(o.datafile, varobs), 1) - first_obs + 1]
    end
    name == "calib_smoother" && (o.first_obs = first_obs)
    o.noconstant = false
    return o
end

"""
    update_bvar_options!(context, field, statements) -> BvarOptions

The options in force at the BVAR statement `field`: those of the last BVAR command, changed by the statements between it and
`field`, then by the options of `field`.
"""
function update_bvar_options!(context::Context, field::AbstractDict, statements::AbstractVector)
    o = get!(() -> BvarOptions(), context.workspaces, :bvar_options)::BvarOptions
    varobs = context.work.observed_variables
    last = findfirst(s -> s === field, statements)
    first = get(context.workspaces, :bvar_last_statement, 0)::Int + 1
    for s in statements[first:(last - 1)]
        name = s["statementName"]
        if name == "native"
            settings = parse_bvar_option_line(s["string"])
            settings === nothing || foreach(p -> set_bvar_option!(o, p.first, p.second), settings)
        elseif haskey(BVAR_SHARED_OPTIONS, name)
            for (k, v) in get(s, "options", Dict{String, Any}())
                k in BVAR_SHARED_OPTIONS[name] && set_bvar_option!(o, k, v)
            end
            name in ("estimation", "calib_smoother") && bvar_options_after_estimation!(o, name, varobs)
        end
    end
    context.workspaces[:bvar_last_statement] = last
    command = field["statementName"]
    for (k, v) in get(field, "options", Dict{String, Any}())
        k in ("xls_sheet", "xls_range") &&
            error("$command: option $k is not supported: Dynare.jl reads .csv and .mat data files")
        k in BVAR_COMMAND_OPTIONS[command] || error("$command: option $k is not supported")
        set_bvar_option!(o, k, v)
    end
    return o
end

#
# The number of lags and the identification scheme, which the preprocessor's JSON leaves out
#

"""
    bvar_arguments(modfilepath, commands) -> Vector{Tuple{String, Int, String}}

The command, the number of lags and the identification scheme (`bvar_irf`) of each BVAR statement of the model file
`<modfilepath>.mod`, in the file's order. The preprocessor (the one of DynarePreprocessor_jll and Dynare 7.2's) parses them
but doesn't write them in its JSON output, only in MATLAB's driver (`bvar.density(3);`): the preprocessor runs a second time,
in MATLAB mode and in a temporary folder, and they are read from the lines of the driver. `commands` are the BVAR
statements of the JSON output, which the driver must agree with.

The `-D` and `-I` arguments of the `dynare` call that preprocessed the file are given to the second run. If they are not known
(`nopreprocessing`), a file that tests whether a macro variable is defined is refused: it could read another branch.
"""
function bvar_arguments(modfilepath::AbstractString, commands::AbstractVector)
    modfile = abspath(modfilepath * ".mod")
    hint = "Call bvar_density!, bvar_irf! or bvar_forecast! with the number of lags instead"
    isfile(modfile) ||
        error("bvar: the number of lags is read from $modfile, which doesn't exist. $hint")
    known = LAST_PREPROCESSOR_ARGUMENTS[][1] == modfile
    # (a relative -I folder is relative to the folder of the .mod file, where the preprocessor ran)
    extra = known ? [startswith(a, "-I") ? "-I" * joinpath(dirname(modfile), a[3:end]) : a for a in LAST_PREPROCESSOR_ARGUMENTS[][2]] : String[]
    !known && bvar_tests_macro_definitions(modfile) &&
        error("bvar: $modfile (or a file it includes) tests whether a macro variable is defined (@#ifdef, @#ifndef, " *
              "defined()). The number of lags of the BVAR commands needs a second run of the preprocessor, which doesn't " *
              "know the arguments given to dynare (-D). $hint")
    driver = mktempdir() do folder
        name = basename(modfile)
        copy = joinpath(folder, name)
        cp(modfile, copy)
        chmod(copy, 0o644)
        args = String[name, "notmpterms", "-I" * dirname(modfile), extra...]
        # the function of the first run (DynarePreprocessor.jl), without its messages
        message = try
            run_dynare(copy, args; echo = false)
            ""
        catch e
            e isa DynarePreprocessorError || rethrow()
            sprint(showerror, e)
        end
        file = joinpath(folder, "+" * splitext(name)[1], "driver.m")
        isempty(message) && isfile(file) ||
            error("bvar: the second run of the preprocessor, which gives the number of lags of the BVAR commands, " *
                  "failed. $hint.\n" * message)
        readlines(file)
    end
    arguments = parse_bvar_driver(driver)
    [a[1] for a in arguments] == commands ||
        error("bvar: the BVAR commands of the preprocessor's MATLAB driver ($(join((a[1] for a in arguments), ", "))) are " *
              "not those of its JSON output ($(join(commands, ", "))). $hint")
    return arguments
end

function parse_bvar_driver(lines)
    arguments = Tuple{String, Int, String}[]
    for l in lines
        m = match(r"^bvar\.(density|forecast|irf)\((\d+)(?:,'([^']*)')?\);$", l)
        m === nothing && continue
        push!(arguments, ("bvar_" * m.captures[1], parse(Int, m.captures[2]), something(m.captures[3], "Cholesky")))
    end
    return arguments
end

# whether a macro directive or expression of the file, or of a file it includes, depends on a variable being defined
function bvar_tests_macro_definitions(file::AbstractString, seen::Set{String} = Set{String}())
    file in seen && return false
    push!(seen, file)
    text = read(file, String)
    occursin(r"@#\s*if(n)?def\b", text) && return true
    occursin(r"@(#|\{)[^\n]*\bdefined\s*\(", text) && return true
    # an included file whose name isn't found (a macro expression, another folder) can't be checked
    for m in eachmatch(r"@#\s*include\s+([^\n]*)", text)
        q = match(r"^\"([^\"]*)\"\s*(//.*)?$", strip(m.captures[1]))
        q === nothing && return true
        path = joinpath(dirname(file), q.captures[1])
        isfile(path) || return true
        bvar_tests_macro_definitions(path, seen) && return true
    end
    return false
end

"""
    bvar_command!(context, field, statements)

A `bvar_density`, `bvar_irf` or `bvar_forecast` statement (`field`, one of the `statements` of the `.mod` file): the options in
force, as MATLAB's global `options_` keeps them ([`update_bvar_options!`](@ref)), and the number of lags
([`bvar_arguments`](@ref)); then [`bvar_density!`](@ref), [`bvar_irf!`](@ref) or [`bvar_forecast!`](@ref). `normal`: the
source of their draws.
"""
function bvar_command!(context::Context, field::AbstractDict, statements::AbstractVector; normal = nothing)
    command = field["statementName"]
    positions = findall(s -> haskey(BVAR_COMMAND_OPTIONS, s["statementName"]), statements)
    options = update_bvar_options!(context, field, statements)
    arguments = get!(context.workspaces, :bvar_arguments) do
        bvar_arguments(context.modfileinfo.modfilepath, [statements[k]["statementName"] for k in positions])
    end
    _, nlags, identification = arguments[findfirst(k -> statements[k] === field, positions)]
    if command == "bvar_density"
        bvar_density!(context, nlags; options = options)
    elseif command == "bvar_irf"
        bvar_irf!(context, nlags, identification; options = options, normal = normal)
    else
        bvar_forecast!(context, nlags; options = options, normal = normal)
    end
    return nothing
end

#
# The results
#

"""
    BvarDistribution

A normal-inverse-Wishart distribution of the parameters of a BVAR: `df` and `S`, the degrees of freedom and the matrix of
the inverse-Wishart distribution of the covariance matrix of the residuals; `PhiHat`, the mean of the coefficients (rows: the
variables at lag 1, at lag 2, ..., the constant; columns: the equations), and `XXi`, the first component of their variance.
"""
struct BvarDistribution
    df::Int
    S::Matrix{Float64}
    XXi::Matrix{Float64}
    PhiHat::Matrix{Float64}
end

"""
    BvarResults

MATLAB's `oo_.bvar`. `log_marginal_data_density[p]`, `posterior[p]` and `prior[p]` are those of the model with `p` lags
([`bvar_density!`](@ref)). `irf[statistic][variable][shock]` ([`bvar_irf!`](@ref)), with the statistics `Mean`, `Median`,
`Var`, `Upper_bound` and `Lower_bound`; `with_shocks[statistic][variable]` and `no_shock[statistic][variable]`
([`bvar_forecast!`](@ref)), with `Mean`, `Median`, `Var`, `HPDsup` and `HPDinf`; `rmse[variable]`, empty if the data end with
the sample. `sampled_irfs`, `sims_no_shock` and `sims_with_shocks` are the draws, which MATLAB saves in
`<model>/bvar_irf/simulations.mat` and `<model>/bvar_forecast/simulations.mat` (Dynare.jl too); `irf_explosive` and
`forecast_explosive` the numbers of explosive models among them. A command replaces its own results only.
"""
Base.@kwdef mutable struct BvarResults
    log_marginal_data_density::Vector{Float64} = Float64[]
    posterior::Vector{BvarDistribution} = BvarDistribution[]
    prior::Vector{BvarDistribution} = BvarDistribution[]
    irf::Dict{String, Dict{String, Dict{String, Vector{Float64}}}} = Dict{String, Dict{String, Dict{String, Vector{Float64}}}}()
    with_shocks::Dict{String, Dict{String, Vector{Float64}}} = Dict{String, Dict{String, Vector{Float64}}}()
    no_shock::Dict{String, Dict{String, Vector{Float64}}} = Dict{String, Dict{String, Vector{Float64}}}()
    rmse::Dict{String, Float64} = Dict{String, Float64}()
    sampled_irfs::Array{Float64, 4} = zeros(0, 0, 0, 0)
    sims_no_shock::Array{Float64, 3} = zeros(0, 0, 0)
    sims_with_shocks::Array{Float64, 3} = zeros(0, 0, 0)
    irf_explosive::Int = 0
    forecast_explosive::Int = 0
    irf_graphs::Vector{GraphFigure} = GraphFigure[]
    forecast_graphs::Vector{GraphFigure} = GraphFigure[]
end

"""
    bvar_results(context = context) -> BvarResults

The results of the BVAR commands (MATLAB's `oo_.bvar`), `nothing` if none has run.
"""
bvar_results(context::Context = context) = get(context.workspaces, :bvar, nothing)

bvar_results!(context::Context) = get!(() -> BvarResults(), context.workspaces, :bvar)::BvarResults

#
# toolbox.m
#

# read_variables.m: the observed variables in the file, a column each, in the order of varobs
function bvar_dataset(datafile::AbstractString, varobs::Vector{String})
    isempty(datafile) && error("bvar: the datafile option is missing")
    isempty(varobs) && error("bvar: the variables of the model must be declared with varobs")
    table = read_datafile(datafile, varobs)
    names = String.(collect(AxisArrayTables.Tables.columnnames(table)))
    for v in varobs
        v in names || error("bvar: $v not found in $datafile")
    end
    # by position: indexing the table with a vector of names keeps the order of the file, not the one of the names
    columns = [findfirst(==(v), names) for v in varobs]
    return Float64[ismissing(x) ? NaN : Float64(x) for x in Matrix(table)[:, columns]]
end

"""
    bvar_toolbox(options, varobs, nlags) -> (; ny, nx, posterior, prior, initval, realized)

The prior and the posterior distribution of the BVAR with `nlags` lags of the variables `varobs`
([`BvarDistribution`](@ref)), with `ny` variables and `nx` (0 or 1) constant; `initval`, the last `nlags` observations of the
sample, and `realized`, the observations of the file after the sample. As MATLAB does, sets `options.nobs` to the rest
of the file when it isn't given. Ported from matlab/+bvar/toolbox.m (Dynare 7.2).

As in MATLAB, `prefilter` removes the mean from the sample but not from `realized`. Without `first_obs` MATLAB stops with
an indexing error (its default is NaN): an error here too. With a missing observation in the sample MATLAB's posterior is NaN, and
density.m still prints a finite marginal density: an error here.
"""
function bvar_toolbox(options::BvarOptions, varobs::Vector{String}, nlags::Int)
    nlags >= 1 || error("bvar: the number of lags must be positive")
    dataset = bvar_dataset(options.datafile, varobs)
    options.first_obs === nothing &&
        error("bvar: the first_obs option is needed (MATLAB Dynare 7.2 has no default value for it in the BVAR commands and " *
              "stops too; first_obs = 1 and presample = $nlags start the sample at the beginning of the file)")
    first_obs = options.first_obs
    options.nobs === nothing && (options.nobs = [size(dataset, 1) - first_obs + 1])
    length(options.nobs) == 1 ||
        error("bvar: several values of nobs are not supported by the BVAR commands")
    nobs = only(options.nobs)
    first_obs + nobs - 1 > size(dataset, 1) &&
        error("bvar: Inconsistent number of observations. nobs can be at most $(size(dataset, 1) - first_obs + 1)")
    presample, train = options.presample, options.bvar_prior_train
    first_obs + presample <= nlags && error("first_obs+presample should be > nlags (for initializing the VAR)")
    first_obs + presample - train <= nlags &&
        error("first_obs+presample-train should be > nlags (for initializating the VAR)")
    idx = (first_obs + presample - train - nlags):(first_obs + nobs - 1)
    length(idx) >= train + nlags ||
        error("bvar: the sample (nobs = $nobs, presample = $presample) is shorter than the training sample and the lags")
    if options.loglinear && !options.logdata
        any(<=(0), view(dataset, idx, :)) && error("bvar: loglinear: the data have values that are not positive")
        dataset = [x > 0 ? log(x) : NaN for x in dataset]
    end
    any(isnan, view(dataset, idx, :)) && error("bvar: the sample has missing observations")
    if options.prefilter
        dataset[idx, :] .-= mean(dataset[idx, :], dims = 1)
    end
    # only the initial lags for the prior of the variances
    sig = vec(std(dataset[(first_obs + presample - nlags):(first_obs + presample), :], dims = 1))
    ny = size(dataset, 2)
    nx = options.prefilter || options.noconstant ? 0 : 1
    ydum = varprior(ny, nlags, options.bvar_prior_tau, options.bvar_prior_decay, sig, options.bvar_prior_omega)
    ydata = dataset[idx, :]
    distribution(y) = begin
        r = rfvar3(y, ydum, nlags, nx, options.bvar_prior_lambda, options.bvar_prior_mu)
        df = size(r.u, 1) - ny*nlags - nx - options.bvar_prior_flat*(ny + 1)
        BvarDistribution(df, r.u'*r.u, r.xxi, r.B)
    end
    posterior = distribution(ydata)
    prior = distribution(ydata[1:(train + nlags), :])
    any(isnan, posterior.XXi) &&
        error("bvar: the regressors of the BVAR($nlags) are collinear: the posterior distribution is not determined")
    prior.df < ny &&
        error("Too few degrees of freedom in the inverse-Wishart part of prior distribution. You should increase training sample size.")
    return (ny = ny, nx = nx, posterior = posterior, prior = prior, initval = ydata[(end - nlags + 1):end, :],
            realized = dataset[(first_obs + nobs):end, :])
end

"""
    varprior(nv, lags, tight, decay, sig, w) -> ydum

The dummy observations of the Minnesota prior (tightness `tight`, decay `decay`) and of the prior of the covariance matrix
(weight `w`, rounded down; none if `w <= 0`), scaled by the standard deviations `sig`: blocks of `lags + 1` rows, the first
`lags` of each being the initial conditions of the last. The exogenous variables are zero. Ported from varprior in
matlab/+bvar/toolbox.m (Dynare 7.2).
"""
function varprior(nv::Int, lags::Int, tight::Float64, decay::Float64, sig::Vector{Float64}, w::Float64)
    nw = w > 0 ? floor(Int, w) : 0
    ydum = zeros((lags + 1)*nv*(lags + nw), nv)
    row = 0
    for iv in 1:nv, il in 1:lags
        ydum[row + lags + 1 - il, iv] = tight*il^decay*sig[iv]
        il == 1 && (ydum[row + lags + 1, iv] = tight*sig[iv])
        row += lags + 1
    end
    for _ in 1:nw, iv in 1:nv
        ydum[row + lags + 1, iv] = sig[iv]
        row += lags + 1
    end
    return ydum
end

"""
    rfvar3(ydata, ydum, lags, nx, lambda, mu) -> (; B, u, xxi)

The regression of a VAR with `lags` lags and `nx` (0 or 1) constant on the data `ydata`, the dummy observations `ydum` of
[`varprior`](@ref), a "co-persistence" dummy of weight `lambda` (without the constant if negative; none if 0) and the "own
persistence" dummies of weight `mu` (none if not positive): coefficients, residuals and inverse of the matrix of the
cross-products (all `NaN` if the regressors are collinear). Ported from rfvar3 in matlab/+bvar/toolbox.m (Dynare 7.2).
"""
function rfvar3(ydata::Matrix{Float64}, ydum::Matrix{Float64}, lags::Int, nx::Int, lambda::Float64, mu::Float64)
    T, nvar = size(ydata)
    ndum = size(ydum, 1) ÷ (lags + 1)
    n = T - lags + ndum + (lambda != 0) + (mu > 0 ? nvar : 0)
    y = zeros(n, nvar)
    X = zeros(n, nvar*lags + nx)
    r = 0
    for (data, rows, constant) in ((ydata, (lags + 1):T, 1.0), (ydum, (lags + 1):(lags + 1):size(ydum, 1), 0.0)), t in rows
        r += 1
        y[r, :] .= view(data, t, :)
        for l in 1:lags
            X[r, (l - 1)*nvar .+ (1:nvar)] .= view(data, t - l, :)
        end
        nx == 1 && (X[r, end] = constant)
    end
    ybar = vec(mean(view(ydata, 1:lags, :), dims = 1))
    if lambda != 0
        r += 1
        y[r, :] .= abs(lambda) .* ybar
        X[r, 1:(nvar*lags)] .= abs(lambda) .* repeat(ybar, lags)
        nx == 1 && lambda > 0 && (X[r, end] = lambda)
    end
    if mu > 0
        for i in 1:nvar
            y[r + i, i] = mu*ybar[i]
            X[r + i, i:nvar:(nvar*lags)] .= mu*ybar[i]
        end
    end
    F = svd(X)
    # collinear regressors: MATLAB divides by a singular value that is zero or a rounding error
    if F.S[end] <= maximum(size(X))*eps()*F.S[1]
        k = size(X, 2)
        return (B = fill(NaN, k, nvar), u = fill(NaN, n, nvar), xxi = fill(NaN, k, k))
    end
    V = F.V ./ F.S'
    B = V*(F.U'*y)
    return (B = B, u = y - X*B, xxi = V*V')
end

#
# density.m
#

"""
    matrictint(d) -> Float64

The logarithm of the integral of the kernel of the density of the normal-inverse-Wishart distribution `d`. Ported from
matrictint and ggammaln in matlab/+bvar/density.m (Dynare 7.2).
"""
function matrictint(d::BvarDistribution)
    k, ny = size(d.XXi, 1), size(d.S, 1)
    cx = cholesky(Symmetric(d.XXi), check = false)
    cs = cholesky(Symmetric(d.S), check = false)
    # (a matrix that isn't positive definite: MATLAB goes on with the part of the factor that chol returns)
    issuccess(cx) && all(>=(100*eps()), diag(cx.U)) || error("singular XXi")
    issuccess(cs) && all(>=(100*eps()), diag(cs.U)) || error("singular S")
    d.df <= ny - 1 && error("too few df in ggammaln")
    w1 = 0.5*k*ny*log(2π) + ny*sum(log, diag(cx.U))
    w2 = -d.df*sum(log, diag(cs.U)) + 0.5*d.df*ny*log(2) + logmvgamma(ny, 0.5*d.df)
    return w1 + w2
end

"""
    bvar_density!(context, maxnlags; options = BvarOptions(...)) -> BvarResults

The `bvar_density` command: the logarithm of the marginal density of the BVAR models with 1 to `maxnlags` lags of the
`varobs` variables, their prior and posterior distributions. `options`: [`BvarOptions`](@ref). Results:
[`bvar_results`](@ref). Ported from matlab/+bvar/density.m (Dynare 7.2).

With an improper prior (`bvar_prior_lambda <= 0` with a constant and no training sample: nothing in the prior informs on the
constant) the marginal density is not defined: `NaN` and a message here. MATLAB prints a number that means nothing: its `prior` is NaN,
and matrictint takes the empty factor that `chol` returns for it. The posterior distribution is proper.
"""
function bvar_density!(context::Context, maxnlags::Int; options::BvarOptions)
    varobs = context.work.observed_variables
    res = bvar_results!(context)
    res.log_marginal_data_density = fill(NaN, maxnlags)
    res.posterior = BvarDistribution[]
    res.prior = BvarDistribution[]
    for nlags in 1:maxnlags
        t = bvar_toolbox(options, varobs, nlags)
        push!(res.posterior, t.posterior)
        push!(res.prior, t.prior)
        if any(isnan, t.prior.XXi)
            println("\nThe marginal log density of the BVAR($nlags) model is not defined: the prior distribution is improper (without the ",
                    "dummy observation of a positive\nbvar_prior_lambda and without bvar_prior_train, it has no information on the constant)\n")
            continue
        end
        res.log_marginal_data_density[nlags] = matrictint(t.posterior) - matrictint(t.prior) -
                                               0.5*t.ny*(t.posterior.df - t.prior.df)*log(2π)
        @printf("\nThe marginal log density of the BVAR(%d) model is equal to %10.4f\n\n", nlags,
                res.log_marginal_data_density[nlags])
    end
    return res
end

#
# The draws from the posterior distribution
#

"""
    BvarSampler(posterior, ny, nlags, normal)

Draws from the posterior distribution of a BVAR, as matlab/+bvar/irf.m and forecast.m make them with
matlab/distributions/rand_inverse_wishart.m and rand_matrix_normal.m (Dynare 7.2). `normal(m, n)` returns an `m` × `n` matrix of
standard normal draws, MATLAB's `randn(m, n)`: a call per call of MATLAB, in the same order.
"""
struct BvarSampler{F}
    posterior::BvarDistribution
    ny::Int
    nlags::Int
    normal::F
    S_inv_upper_chol::Matrix{Float64}
    XXi_lower_chol::Matrix{Float64}
    companion::Matrix{Float64}
end

function BvarSampler(d::BvarDistribution, ny::Int, nlags::Int, normal)
    companion = zeros(ny*nlags, ny*nlags)
    for i in 1:(ny*(nlags - 1))
        companion[ny + i, i] = 1.0
    end
    return BvarSampler(d, ny, nlags, normal, Matrix(cholesky(Symmetric(inv(d.S))).U),
                       Matrix(cholesky(Symmetric(d.XXi)).L), companion)
end

# a draw of the covariance matrix of the residuals, its lower Cholesky factor, the coefficients, and whether the VAR is
# explosive
function draw!(s::BvarSampler)
    F = svd(s.normal(s.posterior.df, s.ny)*s.S_inv_upper_chol)
    Sigma = (F.V ./ (F.S .^ 2)')*F.V'
    Sigma_lower_chol = Matrix(cholesky(Symmetric(Sigma)).L)
    k = size(s.posterior.PhiHat, 1)
    # kron(Sigma_lower_chol, XXi_lower_chol)*z
    Phi = s.XXi_lower_chol*reshape(s.normal(k*s.ny, 1), k, s.ny)*Sigma_lower_chol' + s.posterior.PhiHat
    s.companion[1:s.ny, :] .= view(Phi, 1:(s.ny*s.nlags), :)'
    explosive = any(>(1.0000000000001), abs.(eigvals(s.companion)))
    return Sigma, Sigma_lower_chol, Phi, explosive
end

# the ranks in the sorted draws of the bounds of the confidence interval and of the median
# (irf.m, forecast.m: sort_idx)
function bvar_sort_index(conf_sig::Float64, replic::Int, command::String)
    index = map(c -> round(Int, (0.5 + c/2)*replic, RoundNearestTiesAway), (-conf_sig, conf_sig, 0.0))
    all(i -> 1 <= i <= replic, index) ||
        error("$command: bvar_replic = $replic is too small for the confidence interval conf_sig = $conf_sig " *
              "(the bounds are the draws of rank $(index[1]) and $(index[2]))")
    return index
end

function bvar_explosive_message(explosive::Int, draws::Int)
    explosive > 0 && println("\nSome of the VAR models sampled from the posterior distribution\n",
                             "were found to be explosive ($explosive of $draws samples).\n")
    return nothing
end

bvar_folder(context::Context, name::String) = mkpath(joinpath(context.modfileinfo.modfilepath, name))

#
# irf.m
#

"""
    bvar_irf!(context, nlags, identification = "Cholesky"; options, rng = Random.default_rng(), normal = nothing) -> BvarResults

The `bvar_irf` command: the impulse responses of the BVAR with `nlags` lags over `options.irf` periods, from
`options.bvar_replic` draws of the posterior distribution: mean, median, variance, and the bounds of the interval of
probability `options.conf_sig` ([`bvar_results`](@ref)). `identification`: `"Cholesky"` (the lower Cholesky factor of
the covariance matrix of the residuals) or `"SquareRoot"` (its matrix square root). The draws are saved in
`<model>/bvar_irf/simulations.mat`. `normal`: the source of the standard normal draws ([`BvarSampler`](@ref)), by default
`randn(rng, m, n)`. Ported from matlab/+bvar/irf.m (Dynare 7.2).

These are MATLAB's numbers, `irf[statistic][variable][shock]`, and MATLAB's responses after the first period are not those
of the VAR: irf.m propagates the rows of the impact matrix as if they were the shocks, but the shocks are its columns.
With `"SquareRoot"` (a symmetric matrix) `variable` and `shock` are exchanged after the first period; with
`"Cholesky"` the responses after the first period are those to other impulses (PORTING_STATUS.md, Known discrepancies).
"""
function bvar_irf!(context::Context, nlags::Int, identification::AbstractString = "Cholesky"; options::BvarOptions,
                   rng = Random.default_rng(), normal = nothing)
    scheme = lowercase(identification)
    scheme in ("cholesky", "squareroot") ||
        error("Unknown identification option. Valid choices are 'Cholesky' and 'SquareRoot'.")
    H, R = options.irf, options.bvar_replic
    H >= 1 || error("bvar_irf: the number of periods (options_.irf = $H) must be positive")
    down, up, middle = bvar_sort_index(options.conf_sig, R, "bvar_irf")
    varobs = context.work.observed_variables
    t = bvar_toolbox(options, varobs, nlags)
    ny = t.ny
    sampler = BvarSampler(t.posterior, ny, nlags, normal === nothing ? (m, n) -> randn(rng, m, n) : normal)
    irfs = zeros(ny, ny, H, R)
    lags = zeros(ny, ny*nlags)
    explosive = 0
    for draw in 1:R
        Sigma, Sigma_lower_chol, Phi, is_explosive = draw!(sampler)
        explosive += is_explosive
        fill!(lags, 0.0)
        impact = scheme == "cholesky" ? Sigma_lower_chol : Matrix(sqrt(Symmetric(Sigma)))
        irfs[:, :, 1, draw] .= impact
        lags[:, 1:ny] .= impact
        coefficients = Phi[1:(ny*nlags), :]
        for h in 2:H
            response = lags*coefficients
            lags[:, (ny + 1):end] .= lags[:, 1:(end - ny)]
            lags[:, 1:ny] .= response
            irfs[:, :, h, draw] .= response
        end
    end
    bvar_explosive_message(explosive, R)
    res = bvar_results!(context)
    res.irf_explosive = explosive
    res.sampled_irfs = irfs
    res.irf = Dict(s => Dict(v => Dict(shock => zeros(H) for shock in varobs) for v in varobs)
                   for s in ("Mean", "Median", "Var", "Upper_bound", "Lower_bound"))
    x = zeros(R)
    for (i, shock) in enumerate(varobs), (j, v) in enumerate(varobs), h in 1:H
        x .= view(irfs, j, i, h, :)
        res.irf["Mean"][v][shock][h] = mean(x)
        res.irf["Var"][v][shock][h] = var(x, corrected = false)
        sort!(x)
        res.irf["Median"][v][shock][h] = x[middle]
        res.irf["Upper_bound"][v][shock][h] = x[up]
        res.irf["Lower_bound"][v][shock][h] = x[down]
    end
    MAT.matwrite(joinpath(bvar_folder(context, "bvar_irf"), "simulations.mat"), Dict("sampled_irfs" => irfs))
    res.irf_graphs = bvar_draw_graphs!(context, bvar_irf_figures(res.irf, varobs, nlags, scheme == "cholesky" ? "Cholesky" : "SquareRoot"))
    return res
end

#
# forecast.m
#

"""
    bvar_forecast!(context, nlags; options, rng = Random.default_rng(), normal = nothing) -> BvarResults

The `bvar_forecast` command: the forecasts over `options.forecast` periods after the sample of the BVAR with `nlags`
lags, without and with future shocks, from draws of the posterior distribution: mean, median, variance, and the bounds of the
interval of probability `options.conf_sig` ([`bvar_results`](@ref)). If the data file goes on after the sample: also the root
mean squared errors of the forecast at the posterior mean over the rest of the file. The draws are saved in
`<model>/bvar_forecast/simulations.mat`. `normal`: see [`bvar_irf!`](@ref). Ported from matlab/+bvar/forecast.m (Dynare 7.2).

As MATLAB: `options.bvar_replic + 1` models are drawn, the bounds (and the median without shocks) are taken at the ranks of
`bvar_replic` draws; with `prefilter` the root mean squared errors compare forecasts of the demeaned variables with
data that are not. Unlike MATLAB with `forecast = 1`, whose `squeeze` turns the draws into a column (`Mean`, `Median` and `Var`
of `with_shocks` and `Var` of `no_shock` then have a value per draw), these are the statistics of the draws.
"""
function bvar_forecast!(context::Context, nlags::Int; options::BvarOptions, rng = Random.default_rng(), normal = nothing)
    H, R = options.forecast, options.bvar_replic
    H == 0 && error("bvar.forecast: you must specify \"forecast\" option")
    H > 0 || error("bvar_forecast: the number of periods (forecast = $H) must be positive")
    down, up, middle = bvar_sort_index(options.conf_sig, R, "bvar_forecast")
    varobs = context.work.observed_variables
    t = bvar_toolbox(options, varobs, nlags)
    ny = t.ny
    draw_normal = normal === nothing ? (m, n) -> randn(rng, m, n) : normal
    sampler = BvarSampler(t.posterior, ny, nlags, draw_normal)
    no_shock = zeros(H, ny, R + 1)
    with_shocks = zeros(H, ny, R + 1)
    # the regressors of the first period after the sample: lag 1, lag 2, ..., the constant
    x0 = vcat(vec(reverse(t.initval, dims = 1)'), ones(t.nx))
    x = similar(x0)
    advance!(y) = begin
        for i in (ny*nlags):-1:(ny + 1)
            x[i] = x[i - ny]
        end
        x[1:ny] .= y
    end
    explosive = 0
    for d in 1:(R + 1)
        _, Sigma_lower_chol, Phi, is_explosive = draw!(sampler)
        explosive += is_explosive
        x .= x0
        for h in 1:H
            y = Phi'*x
            advance!(y)
            no_shock[h, :, d] .= y
        end
        x .= x0
        for h in 1:H
            y = Phi'*x + Sigma_lower_chol*vec(draw_normal(ny, 1))
            advance!(y)
            with_shocks[h, :, d] .= y
        end
    end
    bvar_explosive_message(explosive, R + 1)
    res = bvar_results!(context)
    res.forecast_explosive = explosive
    res.sims_no_shock = no_shock
    res.sims_with_shocks = with_shocks
    statistics(sims, med) = begin
        r = Dict(s => Dict(v => zeros(H) for v in varobs) for s in ("Mean", "Median", "Var", "HPDsup", "HPDinf"))
        for (i, v) in enumerate(varobs), h in 1:H
            s = sort(sims[h, i, :])
            r["Mean"][v][h] = mean(s)
            r["Median"][v][h] = med(s)
            r["Var"][v][h] = var(s)
            r["HPDsup"][v][h] = s[up]
            r["HPDinf"][v][h] = s[down]
        end
        r
    end
    res.with_shocks = statistics(with_shocks, median)
    res.no_shock = statistics(no_shock, s -> s[middle])
    empty!(res.rmse)
    n = size(t.realized, 1)
    if n > 0
        sq_err = zeros(ny)
        x .= x0
        for h in 1:n
            y = t.posterior.PhiHat'*x
            advance!(y)
            sq_err .+= (y .- view(t.realized, h, :)) .^ 2
        end
        @printf("RMSE of BVAR(%d):\n", nlags)
        for (i, v) in enumerate(varobs)
            res.rmse[v] = sqrt(sq_err[i]/n)
            @printf("%s: %10.4f\n", v, res.rmse[v])
        end
    end
    MAT.matwrite(joinpath(bvar_folder(context, "bvar_forecast"), "simulations.mat"),
                 Dict("sims_no_shock" => no_shock, "sims_with_shocks" => with_shocks))
    res.forecast_graphs = bvar_draw_graphs!(context, bvar_forecast_figures(res, varobs, nlags))
    return res
end

#
# The graphs
#

# the graph options that earlier commands have set (the BVAR commands have none). MATLAB draws whatever options_.nograph is
# (pydynare's DYNARE_BUGS.md #1004, #1005); Dynare.jl doesn't with nograph
function bvar_draw_graphs!(context::Context, figs::Vector{GraphFigure})
    g = persistent_graph_options(context)
    g.nograph && return GraphFigure[]
    return draw_graph_figures!(figs, context, g.graph_format; display = !g.nodisplay && GRAPH_DISPLAY[])
end

# irf.m: a figure per shock, a panel per variable (grey between the bounds, the median), indexed as irf.m propagates the
# responses: responses[variable][shock] of the results is the panel `shock` of the figure `variable`. MATLAB doesn't save them
function bvar_irf_figures(irf, varobs::Vector{String}, nlags::Int, identification::String)
    ny = length(varobs)
    nc = floor(Int, sqrt(ny))
    nr = cld(ny, nc)
    figs = GraphFigure[]
    for (i, row) in enumerate(varobs)
        panels = GraphPanel[]
        for (position, column) in enumerate(varobs)
            up, down = irf["Upper_bound"][row][column], irf["Lower_bound"][row][column]
            x = collect(1.0:length(up))
            base = min(minimum(up), minimum(down))
            series = [graph_area(x, up, base; color = (0.9, 0.9, 0.9)), graph_area(x, down, base; color = (1.0, 1.0, 1.0)),
                      GraphSeries(x, irf["Median"][row][column]; color = MATLAB_BLACK, width = 2)]
            push!(panels, GraphPanel(position, column, series, (1.0, Float64(length(up))), (base, max(maximum(up), maximum(down)))))
        end
        push!(figs, GraphFigure("Posterior BVAR Impulse Responses (shock in equation $i).",
                                "BVAR_irf_$(nlags)_$(identification)_$i", "", nr, nc, panels, String[]))
    end
    return figs
end

# forecast.m with graph_init.m: a panel per variable, the median without shocks (blue), the bounds without shocks (green)
# and with shocks (red). MATLAB saves the first figure only
function bvar_forecast_figures(res::BvarResults, varobs::Vector{String}, nlags::Int)
    ny = length(varobs)
    nr, nc = ny <= 3 ? (ny, 1) : ny == 4 ? (2, 2) : ny <= 6 ? (2, 3) : ny <= 8 ? (2, 4) : (min(cld(ny, 3), 3), 3)
    red = (1.0, 0.0, 0.0)
    figs = GraphFigure[]
    for (k, chunk) in enumerate(Iterators.partition(varobs, nr*nc))
        panels = GraphPanel[]
        for (position, v) in enumerate(chunk)
            x = collect(1.0:length(res.no_shock["Median"][v]))
            series = [GraphSeries(x, res.no_shock["Median"][v]; color = MATLAB_BLUE),
                      GraphSeries(x, res.no_shock["HPDsup"][v]; color = MATLAB_GREEN),
                      GraphSeries(x, res.no_shock["HPDinf"][v]; color = MATLAB_GREEN),
                      GraphSeries(x, res.with_shocks["HPDsup"][v]; color = red),
                      GraphSeries(x, res.with_shocks["HPDinf"][v]; color = red)]
            push!(panels, GraphPanel(position, v, series, nothing, nothing))
        end
        file = "BVAR_forecast_$(nlags)" * (k == 1 ? "" : "_$k")
        push!(figs, GraphFigure("BVAR forecasts (nlags = $nlags)", file, k == 1 ? "graphs/<model>_$file" : "", nr, nc,
                                panels, String[]))
    end
    return figs
end
