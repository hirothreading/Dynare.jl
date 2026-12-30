# The options and the results of the command sensitivity (matlab/+gsa/run.m, Dynare 7.2).

"""
    SensitivityOptions

The options of `sensitivity` that Dynare.jl supports, with the defaults of MATLAB Dynare 7.2 (+gsa/run.m): the sample (`Nsam`, `ilptau`, `pprior`, `prior_range`,
`neighborhood_width`, `mode_file`, `load_stab`), the stability mapping (`stab`, `alpha2_stab`, `pvalue_ks`, `pvalue_corr`), the reduced form (`redform`, `namendo`, `namexo`, `namlagendo`,
`threshold_redform`, `ksstat_redform`, `alpha2_redform`), the fit (`rmse`, `datafile`, `lik_only`, `var_rmse`, `pfilt_rmse`, `istart_rmse`, `alpha_rmse`, `alpha2_rmse`; `estimation`: the options
of the data and of the Kalman filter, with those of an `estimation` command before) and the figures (`nograph`, `nodisplay`, `graph_format`: those of the commands before by default).
"""
Base.@kwdef mutable struct SensitivityOptions
    Nsam::Int = 2048
    ilptau::Int = 1
    pprior::Bool = true
    prior_range::Bool = true
    neighborhood_width::Float64 = 0.0
    mode_file::Union{Nothing, String} = nothing
    stab::Bool = true
    alpha2_stab::Float64 = 0.0
    pvalue_ks::Float64 = 0.001
    pvalue_corr::Float64 = 1e-5
    load_stab::Bool = false
    redform::Bool = false
    namendo::Vector{String} = String[]
    namexo::Vector{String} = String[]
    namlagendo::Vector{String} = String[]
    threshold_redform::Union{Nothing, NTuple{2, Float64}} = nothing
    ksstat_redform::Float64 = 0.001
    alpha2_redform::Float64 = 1e-5
    rmse::Bool = false
    datafile::String = ""
    lik_only::Bool = false
    var_rmse::Vector{String} = String[]
    pfilt_rmse::Float64 = 0.1
    istart_rmse::Union{Nothing, Int} = nothing
    alpha_rmse::Float64 = 0.001
    alpha2_rmse::Float64 = 1e-5
    estimation::Dict{String, Any} = Dict{String, Any}()
    nograph::Bool = false
    nodisplay::Bool = false
    graph_format::Vector{String} = ["eps"]
end

# the options of the parts of the command that are not ported: only their default value, 0, is accepted
const SENSITIVITY_NOT_PORTED = Dict(
    "load_redform" => "a saved mapping of the reduced form", "load_rmse" => "a saved analysis of the fit", "ppost" => "a sample from the posterior distribution",
    "morris" => "the screening analysis", "identification" => "the analysis of identification", "glue" => "the files for GLUE")

# the options of the estimation that the analysis of the fit takes (run.m)
const SENSITIVITY_DATA_OPTIONS = ("first_obs", "nobs", "presample", "prefilter", "lik_init", "diffuse_filter", "kalman_algo", "kalman_tol", "diffuse_kalman_tol",
                                  "use_univariate_filters_if_singularity_is_detected")

"""
    sensitivity_options(options) -> SensitivityOptions

The options of the command from the preprocessor's JSON. An option that isn't supported raises an error.
"""
function sensitivity_options(options::AbstractDict)
    o = SensitivityOptions()
    zero_or_one(k, v) = v in (0, 1) ? v == 1 : error("sensitivity: $k = $v: the values are 0 and 1")
    number(k, v) = v isa Real ? Float64(v) : error("sensitivity: $k = $v: a number is needed")
    for (k, v) in options
        if k == "Nsam"
            v isa Integer && v >= 1 || error("sensitivity: Nsam = $v: a positive integer is needed")
            o.Nsam = Int(v)
        elseif k == "ilptau"
            v in 0:2 || error("sensitivity: ilptau = $v: the values are 0 (Latin hypercube), 1 (Sobol sequence) and 2 (shuffled Sobol sequence)")
            o.ilptau = Int(v)
        elseif k in ("pprior", "prior_range", "stab", "load_stab", "redform", "rmse", "lik_only")
            setfield!(o, Symbol(k), zero_or_one(k, v))
        elseif k in ("namendo", "namexo", "namlagendo", "var_rmse")
            setfield!(o, Symbol(k), String.(v isa AbstractDict ? v["symbol_list"] : v isa AbstractVector ? v : [v]))
        elseif k == "threshold_redform"
            v isa AbstractVector && length(v) in (0, 2) || error("sensitivity: threshold_redform = $v: two numbers are needed")
            isempty(v) || (o.threshold_redform = (Float64(v[1]), Float64(v[2])))
        elseif k == "logtrans_redform"
            zero_or_one(k, v)       # only for the analysis of variance, refused below
        elseif k == "datafile"
            o.datafile = String(v)
        elseif k == "istart_rmse"
            v isa Integer && v >= 1 || error("sensitivity: istart_rmse = $v: a positive integer is needed")
            o.istart_rmse = Int(v)
        elseif k == "loglinear"
            v in (0, false) || error("sensitivity: loglinear is not supported by Dynare.jl yet")
        elseif k in SENSITIVITY_DATA_OPTIONS
            haskey(options, "datafile") || error("sensitivity: the option $k needs the option datafile")
            k == "nobs" && v isa AbstractVector && length(v) != 1 && error("sensitivity does not support recursive estimation. Please specify nobs as a scalar, not a vector.")
            o.estimation[k] = v
        elseif k in ("neighborhood_width", "alpha2_stab", "pvalue_ks", "pvalue_corr", "ksstat_redform", "alpha2_redform", "pfilt_rmse", "alpha_rmse", "alpha2_rmse")
            setfield!(o, Symbol(k), number(k, v))
        elseif k == "mode_file"
            o.mode_file = String(v)
        elseif k in ("nograph", "nodisplay", "graph_format")
            # record_graph_options!
        elseif haskey(SENSITIVITY_NOT_PORTED, k)
            v in (0, false) || error("sensitivity: $k = $v is not supported by Dynare.jl yet ($(SENSITIVITY_NOT_PORTED[k]))")
        else
            error("sensitivity: the option $k is not supported by Dynare.jl yet")
        end
    end
    o.rmse && isempty(o.datafile) &&
        error("sensitivity: the analysis of the fit (rmse = 1) needs the option datafile, and the options of the data and of the filter (first_obs, nobs, presample, prefilter, lik_init, kalman_algo, ...)")
    if o.redform && !isempty(o.namendo) && o.threshold_redform === nothing
        error("sensitivity: the mapping of the reduced form without threshold_redform is an analysis of variance, which is not part of Dynare: MATLAB Dynare needs the toolbox SS-ANOVA-R of the " *
              "Joint Research Centre of the European Commission for it, and Dynare.jl does not support it. With threshold_redform = [a b] the mapping is by Monte Carlo filtering.")
    end
    if o.neighborhood_width != 0
        # run.m
        get(options, "pprior", 0) == 1 && error("sensitivity:: neighborhood_width is incompatible with prior sampling")
        o.neighborhood_width > 0 || error("sensitivity: neighborhood_width = $(o.neighborhood_width): a positive number is needed")
        o.pprior = false
    elseif o.redform && o.threshold_redform === nothing
        # run.m
        o.pprior = true
    elseif !o.pprior && o.mode_file === nothing
        error("sensitivity: with pprior = 0 the option mode_file is needed (the posterior mode and the Hessian there), or neighborhood_width")
    end
    return o
end

"""
    SensitivityDraws

Where the random numbers of `sensitivity` come from: the generator `rng`, unless numbers are given (taken in order, for a comparison with another program): `permutations` of
the draws, one for each shuffled column of the sample (first those of the Sobol sequence or of the Latin hypercube of the parameters, then those of the shocks), and
`normals`, the standard normal numbers of the sample around the posterior mode (`2Nsam` rows, a column for each parameter).
"""
Base.@kwdef struct SensitivityDraws
    rng::Random.AbstractRNG = Random.Xoshiro(20261230)
    permutations::Vector{Vector{Int}} = Vector{Int}[]
    normals::Vector{Matrix{Float64}} = Matrix{Float64}[]
end
next_permutation(draws::SensitivityDraws, n::Int) = isempty(draws.permutations) ? randperm(draws.rng, n) : popfirst!(draws.permutations)
next_normals(draws::SensitivityDraws, n::Int, m::Int) = isempty(draws.normals) ? randn(draws.rng, n, m) : popfirst!(draws.normals)

"""
    SensitivityFilter

Which parameters separate two groups of draws (Monte Carlo filtering, [`monte_carlo_filtering`](@ref)): the draws `behaviour` and `nonbehaviour` (row numbers of the sample),
`pvalue` and `statistic` of the Smirnov test for each of the parameters `names`, `selected`: the parameters found (by p-value, then those in a correlated pair), and
`correlations`: for each of the two groups the pairs `(j, i, correlation)`. `name` is that of the figure file, `title` that of the figure, `files` the files written.
"""
struct SensitivityFilter
    name::String
    title::String
    names::Vector{String}
    behaviour::Vector{Int}
    nonbehaviour::Vector{Int}
    pvalue::Vector{Float64}
    statistic::Vector{Float64}
    selected::Vector{Int}
    correlations::NTuple{2, Vector{Tuple{Int, Int, Float64}}}
    files::Vector{String}
end

"""
    SensitivityResults

The results of a `sensitivity` command, what MATLAB Dynare 7.2 saves in `<model>/gsa/<model>_prior.mat` (`_mc.mat` with `pprior = 0`) and `prior_ok.mat`, with its names:

- `names`: the estimated parameters in MATLAB's order, standard errors and correlations first; `shocks`: how many these are;
- `lpmat0`, `lpmat`: the sample, a row for each draw, the standard errors and correlations in `lpmat0`, the parameters of the model in `lpmat`;
- `istable`: the draws with a unique stable solution, `irestriction` those of them that satisfy the restrictions of `irf_calibration` and `moment_calibration`; `iunstable`: the others, made up of
  `ixun` (explosive), `iindeterm` (indeterminacy), `iwrong` (no solution found) and the draws that violate a restriction;
- `infox`: the error code of each draw (0: none); `egg`: its generalized eigenvalues, by modulus (`NaN` where there are none); `yys`: its steady state (`NaN` where it could
  not be computed; MATLAB keeps the numbers of the failed attempt);
- `x0`: a parameter vector with a unique stable solution, empty if there is none;
- `filters`: the [`SensitivityFilter`](@ref)s of the stability mapping, in MATLAB's order;
- with `redform = 1`, `T`: the decision rule at each draw with a solution (variables x states and shocks x draws), with the variables in the order `order_var`; `reduced_form`: a
  [`ReducedFormMapping`](@ref) for each coefficient that varies;
- with restrictions, `restricted`: the responses and the moments for each draw with a solution; `calibration`: the [`CalibrationMapping`](@ref);
- with `rmse = 1`, `fit`: the [`FitMapping`](@ref).
"""
Base.@kwdef mutable struct SensitivityResults
    options::SensitivityOptions
    names::Vector{String}
    shocks::Int
    lpmat0::Matrix{Float64}
    lpmat::Matrix{Float64}
    istable::Vector{Int}
    irestriction::Vector{Int}
    iunstable::Vector{Int}
    ixun::Vector{Int}
    iindeterm::Vector{Int}
    iwrong::Vector{Int}
    infox::Vector{Int}
    egg::Matrix{ComplexF64}
    yys::Matrix{Float64}
    x0::Vector{Float64}
    filters::Vector{SensitivityFilter}
    order_var::Vector{Int} = Int[]
    T::Array{Float64, 3} = zeros(0, 0, 0)
    restrictions::EndogenousPriorRestrictions = EndogenousPriorRestrictions()
    restricted::Vector{NTuple{2, Vector{Vector{Float64}}}} = NTuple{2, Vector{Vector{Float64}}}[]
    reduced_form::Vector{Any} = []
    calibration::Any = nothing
    fit::Any = nothing
end
Base.show(io::IO, r::SensitivityResults) =
    print(io, "SensitivityResults: $(size(r.lpmat, 1)) draws of $(length(r.names)) parameters, $(length(r.istable)) with a unique stable solution, $(length(r.ixun)) explosive, ",
          "$(length(r.iindeterm)) indeterminate, $(length(r.iwrong)) without solution")

"""
    sensitivity_results(context = context; command = nothing) -> SensitivityResults

The results of the last `sensitivity` command ([`SensitivityResults`](@ref)), or of the `command`-th one; `nothing` if there is none.
"""
function sensitivity_results(context::Context = context; command::Union{Nothing, Integer} = nothing)
    all_results = get(context.workspaces, :sensitivity, SensitivityResults[])
    isempty(all_results) && return nothing
    return command === nothing ? all_results[end] : all_results[command]
end
