# The options, the studied parameters and the results of the command identification (matlab/+identification/run.m, Dynare 7.2).

"""
    IdentificationOptions

The options of `identification` that Dynare.jl supports, with the defaults of MATLAB Dynare 7.2 (+identification/run.m). `tol_rank = nothing`
is MATLAB's `'robust'`: the largest dimension of the matrix times `eps` of its norm. `analytic_derivation_mode = nothing`: 0, or -2 when the
`steady_state_model` block changes parameters. `prior_trunc`, `kalman_algo`, `kalman_tol`, `graph_format`: `nothing`, those of
the commands before. `order`: 1, 2 or 3. `max_dim_cova_group = nothing`: 2 at most, `max_dim_subsets_groups = nothing`: 4 at most (less with
fewer parameters).
"""
Base.@kwdef mutable struct IdentificationOptions
    order::Int = 1
    parameter_set::String = "prior_mean"
    ar::Int = 1
    useautocorr::Bool = false
    advanced::Bool = false
    normalize_jacobians::Bool = true
    grid_nbr::Int = 5000
    tol_rank::Union{Nothing, Float64} = nothing
    tol_deriv::Float64 = 1e-8
    tol_sv::Float64 = 1e-3
    schur_vec_tol::Float64 = 1e-11
    analytic_derivation::Bool = true
    analytic_derivation_mode::Union{Nothing, Int} = nothing
    checks_via_subsets::Bool = false
    max_dim_subsets_groups::Union{Nothing, Int} = nothing
    max_dim_cova_group::Union{Nothing, Int} = nothing
    no_identification_strength::Bool = false
    no_identification_reducedform::Bool = false
    no_identification_moments::Bool = false
    no_identification_minimal::Bool = false
    no_identification_spectrum::Bool = false
    diffuse_filter::Bool = false
    lik_init::Int = 1
    prior_trunc::Union{Nothing, Float64} = nothing
    TeX::Bool = false
    prior_mc::Int = 1
    prior_range::Bool = false
    periods::Int = 300
    replic::Int = 100
    kalman_algo::Union{Nothing, Int} = nothing
    kalman_tol::Union{Nothing, Float64} = nothing
    nograph::Bool = false
    nodisplay::Bool = false
    graph_format::Union{Nothing, Vector{String}} = nothing
end

"""
    identification_options(options) -> IdentificationOptions

The options of the command from the preprocessor's JSON. An option that isn't supported raises an error.
"""
function identification_options(options::AbstractDict)
    o = IdentificationOptions()
    flag(v) = v in (true, 1)
    for (k, v) in options
        if k == "order"
            Int(v) in 1:3 || error("identification: order = $v is not supported: the orders are 1, 2 and 3")
            o.order = Int(v)
        elseif k == "gsa_sample_file"
            v in (0, false) || error("identification: gsa_sample_file is not supported by Dynare.jl yet (a sample of parameters of the command sensitivity)")
        elseif k == "load_ident_files"
            v in (0, false) || error("identification: load_ident_files is not supported by Dynare.jl (MATLAB Dynare 7.2 fails with it)")
        elseif k in ("heteroskedastic_filter", "fast_kalman_filter") || startswith(k, "skewed_kalman")
            (flag(v) || startswith(k, "skewed_kalman")) &&
                error("identification: the option $k is not supported by Dynare.jl: the information matrix of the identification strength needs the derivatives of the " *
                      "standard Kalman filter")
        elseif k == "parameter_set"
            o.parameter_set = String(v)
        elseif k in ("diffuse_kalman_tol", "use_univariate_filters_if_singularity_is_detected")
            # about the diffuse filter and the singular variance of the forecast errors, with which the moments are simulated
        elseif k in ("prior_mc", "periods", "replic", "kalman_algo", "ar", "lik_init", "grid_nbr", "max_dim_subsets_groups", "max_dim_cova_group", "analytic_derivation_mode")
            setfield!(o, Symbol(k), Int(v))
        elseif k in ("tol_deriv", "tol_sv", "schur_vec_tol", "prior_trunc", "tol_rank", "kalman_tol")
            setfield!(o, Symbol(k), Float64(v))
        elseif k in ("useautocorr", "advanced", "normalize_jacobians", "checks_via_subsets", "TeX", "nograph", "nodisplay", "prior_range", "analytic_derivation")
            setfield!(o, Symbol(k), flag(v))
        elseif k in ("no_identification_strength", "no_identification_reducedform", "no_identification_moments", "no_identification_minimal",
                     "no_identification_spectrum", "diffuse_filter")
            # as in MATLAB, the option counts whatever its value
            setfield!(o, Symbol(k), true)
        elseif k == "graph_format"
            o.graph_format = String.(v isa AbstractDict ? v["symbol_list"] : v isa AbstractVector ? v : [v])
        else
            error("identification: the option $k is not supported by Dynare.jl")
        end
    end
    o.ar >= 0 || error("identification: ar = $(o.ar): a number of lags is needed")
    o.grid_nbr >= 1 || error("identification: grid_nbr = $(o.grid_nbr): a positive number is needed")
    o.periods >= 1 || error("identification: periods = $(o.periods): a positive number is needed")
    o.replic >= 1 || error("identification: replic = $(o.replic): a positive number is needed")
    o.kalman_algo in (nothing, 0:4...) || error("identification: kalman_algo = $(o.kalman_algo) is not supported: it is a number from 0 to 4")
    o.lik_init in 1:5 || error("identification: lik_init = $(o.lik_init): it is a number from 1 to 5")
    o.analytic_derivation_mode in (nothing, 0, 1, -1, -2) ||
        error("identification: analytic_derivation_mode = $(o.analytic_derivation_mode): the modes are 0, 1, -1 and -2")
    for k in (:max_dim_subsets_groups, :max_dim_cova_group)
        v = getfield(o, k)
        v === nothing || v >= 1 || error("identification: $k = $v: a positive number is needed")
    end
    return o
end

"""
    IdentificationParameters

The parameters whose identification is studied, in MATLAB's order: the standard errors of the shocks `stderr`, their correlations `corr`, the
parameters of the model `parameters` (indices in declaration order, each group in the order of `estimated_params`), with MATLAB's `names`,
the TeX names (empty without the option `tex`), and `perm`, their positions in `context.work.estimated_parameters` (empty without an `estimated_params`
block: then all the standard errors and all the parameters of the model).
"""
struct IdentificationParameters
    stderr::Vector{Int}
    corr::Vector{Tuple{Int, Int}}
    parameters::Vector{Int}
    names::Vector{String}
    names_tex::Vector{String}
    perm::Vector{Int}
end
Base.length(p::IdentificationParameters) = length(p.names)
shocks_nbr(p::IdentificationParameters) = length(p.stderr) + length(p.corr)

function identification_parameters(context::Context, TeX::Bool)
    ep = context.work.estimated_parameters
    if isempty(ep.index)
        m = context.models[1]
        table = context.symboltable
        exo, par = get_exogenous(table), get_parameter(table)
        tex(names) = [table[String(n)].texname for n in names]
        names_tex = TeX ? vcat(["\$ SE_{$t} \$" for t in tex(exo)], ["\$ $t \$" for t in tex(par)]) : String[]
        any(!iszero, context.work.Sigma_m) &&
            println("\nidentification.run:: Identification does not support measurement errors (yet) and will ignore them in the following. To test " *
                    "their identifiability, instead define them explicitly as varexo and provide measurement equations in the model definition.")
        return IdentificationParameters(collect(1:m.exogenous_nbr), Tuple{Int, Int}[], collect(1:m.parameter_nbr), vcat("SE_" .* exo, par), names_tex, Int[])
    end
    types = ep.parametertype
    any(t -> t in (EstSDMeasurement, EstVarMeasurement, EstCorrMeasurement), types) &&
        error("Identification does not (yet) support measurement errors. Instead, define them explicitly as varexo and provide measurement equations in the model definition.")
    any(==(EstVarShock), types) &&
        error("identification: a prior on the variance of a shock is not supported (MATLAB Dynare has none): declare it on the standard deviation")
    perm = matlab_parameter_order(ep)
    of_type(t) = [ep.index[k] for k in perm if types[k] == t]
    return IdentificationParameters([i[1] for i in of_type(EstSDShock)], [(i[1], i[2]) for i in of_type(EstCorrShock)], Vector{Int}(of_type(EstParameter)),
                                    [check_prior_bounds_name(types[k], ep.name[k]) for k in perm],
                                    TeX ? [latex_estimated_name(context, ep.name[k], types[k]) for k in perm] : String[], perm)
end

"""
    IdentificationSample

The analysis of a sample of parameters (`identification(prior_mc = N)`), what MATLAB Dynare 7.2 saves for it:

- `pdraws`: the draws at which the model has a solution (draws x parameters); `tried`: how many draws that took;
- `IDE_MOMENTS`, `IDE_REDUCEDFORM`, `IDE_DYNAMIC`, `IDE_SPECTRUM`, `IDE_MINIMAL`: the checks at each draw, as in [`IdentificationResults`](@ref) with the draws as first
  dimension (`cond`, `rank`, `ino`, `ind0`, `Mco`, `jweak`, `jweak_pair`); the first three with the rows used (`ind_dMOMENTS`...) and `si_dMOMENTSnorm`, `si_dREDUCEDFORMnorm`,
  `si_dDYNAMICnorm`: the norms of the columns of the Jacobian, its rows divided by the standard deviation of the moment (element) over the draws, times that of the
  parameter; the moments also with the singular values `S` and vectors `V`; the minimal system with `minimal_state_space`, whether there is one (`NaN` in the others where not).
  Empty where the options or a condition at the point leave the criterion out;
- `STO_MOMENTS`, `STO_REDUCEDFORM`, `STO_DYNAMIC`: the values of the moments and elements at each draw (last dimension);
- with `advanced`: `filtering` ([`condition_number_filtering`](@ref)), and `analyses`: label => (draw, [`IdentificationResults`](@ref)) at the draws with the largest and the smallest
  condition number of the Jacobian of the moments or, if there are any, at those where it doesn't have full rank;
- `figures`: the figures of the sample.
"""
Base.@kwdef mutable struct IdentificationSample
    pdraws::Matrix{Float64}
    tried::Int
    IDE_MOMENTS::NamedTuple = (;)
    IDE_REDUCEDFORM::NamedTuple = (;)
    IDE_DYNAMIC::NamedTuple = (;)
    IDE_SPECTRUM::NamedTuple = (;)
    IDE_MINIMAL::NamedTuple = (;)
    STO_MOMENTS::Matrix{Float64} = zeros(0, 0)
    STO_REDUCEDFORM::Matrix{Float64} = zeros(0, 0)
    STO_DYNAMIC::Matrix{Float64} = zeros(0, 0)
    filtering::Vector{Any} = []
    analyses::Vector{Pair{String, Any}} = Pair{String, Any}[]
    figures::Vector{IdentificationFigure} = IdentificationFigure[]
end
Base.show(io::IO, s::IdentificationSample) = print(io, "IdentificationSample: $(size(s.pdraws, 1)) draws of $(size(s.pdraws, 2)) parameters")

"""
    IdentificationResults

The results of an `identification` command at one point, what MATLAB Dynare 7.2 saves in `<model>/identification/<model>_identif.mat`, with its field
names. The columns of the Jacobians are the parameters `names` (`SE_x`: a standard error, `CC_x_y`: a correlation), in MATLAB's order: standard
errors, correlations, parameters of the model. `parameters` says which point `params` is (`prior_mean`, `Current_params`...).

- `ide_moments`: the first two moments (Iskrev, 2010); `ide_spectrum`: the spectrum (Qu and Tkachenko, 2012), with `order` 2 or 3 those of the pruned state space (Mutschler,
  2015); `ide_minimal`: the minimal system (Komunjer and Ng, 2011), at any order the one of order 1 with the mean of the order; `ide_reducedform`: steady state and decision rule; `ide_dynamic`: steady state and Jacobian of the model (parameters of
  the model only). Each is a named tuple, empty when the criterion was not computed (an option, or a condition that fails: see `error_indicator`).
- The Jacobian `dMOMENTS`, `dSPECTRUM` (a Gram matrix; `dSPECTRUM_NO_MEAN` without the mean, `tilda_dSPECTRUM` normalized), `dMINIMAL`, `dREDUCEDFORM`,
  `dDYNAMIC`; the rows that are not zero `ind_dMOMENTS`...; the elements `MOMENTS`, `REDUCEDFORM`, `DYNAMIC` of these rows, the rows of the Jacobian
  `si_dMOMENTS`... and what they are divided by, `norm_dMOMENTS`...
- The checks: `cond`, `rank`; `ind0` (0: the parameter is not identified by itself), `indno` (each row a set of parameters that are not identified),
  `ino` (their number); `Mco` and `Pco`, the multicollinearity and pairwise collinearity coefficients; `jweak` and `jweak_pair`, whether they are 1.
  With `checks_via_subsets`: `rank` and `problpars`, for each size the sets of parameters that are not identified.
- `ide_moments` also has the singular values `S` and vectors `V` of `dMOMENTS` (with more than 8 parameters the first and last 4) and, with `advanced`,
  `pars` and `cosndMOMENTS`: for each parameter (rows) and size (columns) the group of other parameters that explains its moments best, and how well.
- `ide_hess`, the identification strength ([`identification_strength`](@ref)), empty with `no_identification_strength`; it adds `si_dMOMENTSnorm`, `si_dREDUCEDFORMnorm` and
  `si_dDYNAMICnorm` to the three criteria, and takes the rows that depend only on parameters without identification out of the reduced form and of the dynamic model.
- `figures`: the figures of the point ([`IdentificationFigure`](@ref)); `sample`: with `prior_mc > 1` the [`IdentificationSample`](@ref), otherwise `nothing`.
"""
Base.@kwdef mutable struct IdentificationResults
    parameters::String
    names::Vector{String}
    params::Vector{Float64}
    options::IdentificationOptions
    error_indicator::NamedTuple
    ide_moments::NamedTuple = (;)
    ide_spectrum::NamedTuple = (;)
    ide_minimal::NamedTuple = (;)
    ide_reducedform::NamedTuple = (;)
    ide_dynamic::NamedTuple = (;)
    ide_hess::NamedTuple = (;)
    figures::Vector{IdentificationFigure} = IdentificationFigure[]
    sample::Union{Nothing, IdentificationSample} = nothing
end
Base.show(io::IO, r::IdentificationResults) =
    print(io, "IdentificationResults at $(r.parameters): $(length(r.names)) parameters, ",
          join(["$k: rank $(x.rank)" for (k, x) in (("moments", r.ide_moments), ("spectrum", r.ide_spectrum), ("minimal system", r.ide_minimal),
                                                   ("reduced form", r.ide_reducedform), ("model", r.ide_dynamic)) if haskey(x, :rank)], ", "))

"""
    identification_results(context = context; command = nothing) -> IdentificationResults

The results of the last `identification` command ([`IdentificationResults`](@ref)), or of the `command`-th one; `nothing` if there is none.
"""
function identification_results(context::Context = context; command::Union{Nothing, Integer} = nothing)
    all_results = get(context.workspaces, :identification, IdentificationResults[])
    isempty(all_results) && return nothing
    return command === nothing ? all_results[end] : all_results[command]
end
