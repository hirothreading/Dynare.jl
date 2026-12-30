# Restrictions on the impulse responses and the moments of the model: the blocks irf_calibration and moment_calibration, and their evaluation for one solution of the model.
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/endogenous_prior_restrictions.m.

"""
    IRFRestriction(endogenous, exogenous, periods, bounds)

A line of the block `irf_calibration`: the response of `endogenous` to `exogenous` is strictly between the `bounds` in at least one of the `periods`.
"""
struct IRFRestriction
    endogenous::String
    exogenous::String
    periods::Vector{Int}
    bounds::NTuple{2, Float64}
end

"""
    MomentRestriction(endogenous1, endogenous2, lags, bounds)

A line of the block `moment_calibration`: the correlation of `endogenous1` with `endogenous2` at one of the `lags` at least (the variance of a variable with itself at lag 0) is
strictly between the `bounds`.
"""
struct MomentRestriction
    endogenous1::String
    endogenous2::String
    lags::Vector{Int}
    bounds::NTuple{2, Float64}
end

"The restrictions of the blocks `irf_calibration` and `moment_calibration`; `relative_irf`: the responses are to a shock of 1, times 100, not to one standard deviation."
Base.@kwdef struct EndogenousPriorRestrictions
    irf::Vector{IRFRestriction} = IRFRestriction[]
    moment::Vector{MomentRestriction} = MomentRestriction[]
    relative_irf::Bool = false
end
Base.isempty(r::EndogenousPriorRestrictions) = isempty(r.irf) && isempty(r.moment)
Base.:(==)(a::EndogenousPriorRestrictions, b::EndogenousPriorRestrictions) = a.relative_irf == b.relative_irf && string(a.irf) == string(b.irf) && string(a.moment) == string(b.moment)
endogenous_prior_restrictions(context::Context) = get(context.workspaces, :endogenous_prior_restrictions, EndogenousPriorRestrictions())::EndogenousPriorRestrictions

# the integers of the preprocessor's texts "3", "1:4", "-(1:4)", "(-2:2)"
function restriction_range(text::AbstractString)
    m = match(r"^([+-]?)\(([+-]?\d+)(?::([+-]?\d+))?\)$|^([+-]?\d+)(?::([+-]?\d+))?$", replace(text, " " => ""))
    m === nothing && error("irf_calibration, moment_calibration: the periods $text are not an integer or a range of integers")
    first_value = parse(Int, something(m[2], m[4]))
    last_value = parse(Int, something(m[3], m[5], string(first_value)))
    first_value <= last_value || error("irf_calibration, moment_calibration: the range $text is empty")
    return (m[1] == "-" ? -1 : 1) .* collect(first_value:last_value)
end
restriction_bounds(context::Context, r) = (Float64(dynare_parse_eval(r["lower_bound"], context)), Float64(dynare_parse_eval(r["upper_bound"], context)))

"The block `irf_calibration`. As in MATLAB, a second block replaces the first one."
function irf_calibration!(context::Context, field::AbstractDict)
    options = get(field, "options", Dict{String, Any}())
    unknown = setdiff(keys(options), ["relative_irf"])
    isempty(unknown) || error("irf_calibration: the option $(first(unknown)) is not supported by Dynare.jl")
    irf = map(field["irf_restrictions"]) do r
        periods = restriction_range(r["periods"])
        all(>(0), periods) || error("irf_calibration: $(r["endogenous"])($(r["periods"])), $(r["exogenous"]): the periods start at 1")
        IRFRestriction(r["endogenous"], r["exogenous"], periods, restriction_bounds(context, r))
    end
    old = endogenous_prior_restrictions(context)
    context.workspaces[:endogenous_prior_restrictions] =
        EndogenousPriorRestrictions(irf = irf, moment = old.moment, relative_irf = old.relative_irf || get(options, "relative_irf", false) in (true, 1))
    return nothing
end

"The block `moment_calibration`. As in MATLAB, a second block replaces the first one."
function moment_calibration!(context::Context, field::AbstractDict)
    isempty(get(field, "options", Dict{String, Any}())) || error("moment_calibration: the option $(first(keys(field["options"]))) is not supported by Dynare.jl")
    moment = [MomentRestriction(r["endogenous1"], r["endogenous2"], restriction_range(r["lags"]), restriction_bounds(context, r)) for r in field["moment_calibration_criteria"]]
    old = endogenous_prior_restrictions(context)
    context.workspaces[:endogenous_prior_restrictions] = EndogenousPriorRestrictions(irf = old.irf, moment = moment, relative_irf = old.relative_irf)
    return nothing
end

# in MATLAB these restrictions are part of the prior of the estimation (dsge_likelihood.m), which is not ported
no_endogenous_prior_restrictions(context::Context, command::String) = isempty(endogenous_prior_restrictions(context)) ||
    error("$command: the restrictions of the blocks irf_calibration and moment_calibration are part of the prior in MATLAB Dynare's $command, which Dynare.jl doesn't support yet: " *
          "only the command sensitivity uses them")

"""
    restricted_values(context, dr, r::EndogenousPriorRestrictions, options) -> (irf, moment)

The responses and moments that the restrictions `r` are about, for the decision rule `dr` of the solution in `context`: a vector for each restriction, in the order of its periods or in
increasing order of its lags. `NaN` for the moments of a variable that is not stationary.
"""
function restricted_values(context::Context, dr::StochSimulDecisionRule, r::EndogenousPriorRestrictions, options::StochSimulOptions)
    table = context.symboltable
    Σ = context.models[1].Sigma_e
    states = dr.nstatic .+ (1:dr.nspred)
    row(name) = dr.inv_order_var[table[name].orderintype]
    irf = map(r.irf) do q
        e = table[q.exogenous].orderintype
        response = dr.ghu[:, e] .* (r.relative_irf ? 100.0 : sqrt(Σ[e, e]))
        path = zeros(maximum(q.periods))
        for t in eachindex(path)
            t > 1 && (response = dr.ghx*response[states])
            path[t] = response[row(q.endogenous)]
        end
        path[q.periods]
    end
    isempty(r.moment) && return irf, Vector{Float64}[]
    names = unique(vcat(([q.endogenous1, q.endogenous2] for q in r.moment)...))
    m = theoretical_moments(context, dr, [table[n].orderintype for n in names], names, options)
    moment = map(r.moment) do q
        i, j = findfirst(==(q.endogenous1), names), findfirst(==(q.endogenous2), names)
        map(sort(q.lags)) do lag
            lag == 0 && return i == j ? m.var[i, i] : m.var[i, j]/(sqrt(m.var[i, i])*sqrt(m.var[j, j]))
            isempty(m.autocorr) && return NaN
            # corr(y1(t), y2(t + lag))
            lag > 0 ? m.autocorr[lag][j, i] : m.autocorr[-lag][i, j]
        end
    end
    return irf, moment
end

# whether at least one of the values is within the bounds (a NaN is not)
satisfied(values::AbstractVector{Float64}, bounds::NTuple{2, Float64}) = any(x -> bounds[1] < x < bounds[2], values)
