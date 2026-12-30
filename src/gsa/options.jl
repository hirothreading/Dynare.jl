# The options and the results of the command sensitivity (matlab/+gsa/run.m, Dynare 7.2).

"""
    SensitivityOptions

The options of `sensitivity` that Dynare.jl supports, with the defaults of MATLAB Dynare 7.2 (+gsa/run.m): the sample (`Nsam`, `ilptau`, `pprior`, `prior_range`,
`neighborhood_width`, `mode_file`), the stability mapping (`stab`, `alpha2_stab`, `pvalue_ks`, `pvalue_corr`) and the figures (`nograph`, `nodisplay`, `graph_format`:
those of the commands before by default).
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
    nograph::Bool = false
    nodisplay::Bool = false
    graph_format::Vector{String} = ["eps"]
end

# the options of the parts of the command that are not ported: only their default value, 0, is accepted
const SENSITIVITY_NOT_PORTED = Dict(
    "redform" => "the mapping of the reduced form", "load_redform" => "the mapping of the reduced form", "rmse" => "the analysis of the fit",
    "load_rmse" => "the analysis of the fit", "ppost" => "a sample from the posterior distribution", "morris" => "the screening analysis",
    "identification" => "the analysis of identification", "load_stab" => "a saved sample", "glue" => "the files for GLUE")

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
        elseif k in ("pprior", "prior_range", "stab")
            setfield!(o, Symbol(k), zero_or_one(k, v))
        elseif k in ("neighborhood_width", "alpha2_stab", "pvalue_ks", "pvalue_corr")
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
    if o.neighborhood_width != 0
        # run.m
        get(options, "pprior", 0) == 1 && error("sensitivity:: neighborhood_width is incompatible with prior sampling")
        o.neighborhood_width > 0 || error("sensitivity: neighborhood_width = $(o.neighborhood_width): a positive number is needed")
        o.pprior = false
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
- `istable`: the draws with a unique stable solution; `iunstable`: the others, made up of `ixun` (explosive), `iindeterm` (indeterminacy) and `iwrong` (no solution found);
- `infox`: the error code of each draw (0: none); `egg`: its generalized eigenvalues, by modulus (`NaN` where there are none); `yys`: its steady state (`NaN` where it could
  not be computed; MATLAB keeps the numbers of the failed attempt);
- `x0`: a parameter vector with a unique stable solution, empty if there is none;
- `filters`: the [`SensitivityFilter`](@ref)s, in MATLAB's order.
"""
Base.@kwdef struct SensitivityResults
    options::SensitivityOptions
    names::Vector{String}
    shocks::Int
    lpmat0::Matrix{Float64}
    lpmat::Matrix{Float64}
    istable::Vector{Int}
    iunstable::Vector{Int}
    ixun::Vector{Int}
    iindeterm::Vector{Int}
    iwrong::Vector{Int}
    infox::Vector{Int}
    egg::Matrix{ComplexF64}
    yys::Matrix{Float64}
    x0::Vector{Float64}
    filters::Vector{SensitivityFilter}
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
