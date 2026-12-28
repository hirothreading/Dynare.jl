# The blocks matched_irfs and matched_irfs_weights: the IRFs to match and their weights.

"""
    MatchedIRF

An entry of a `matched_irfs` block (a row of MATLAB's `M_.matched_irfs`): the `variable`, the `shock`, and its periods with their
values and weights, one element of each vector per element of the keyword `periods`. `values[k]` and `weights[k]` have one number,
which holds for all the periods of `periods[k]`, or as many as periods.
"""
struct MatchedIRF
    variable::String
    shock::String
    periods::Vector{UnitRange{Int}}
    values::Vector{Vector{Float64}}
    weights::Vector{Vector{Float64}}
end

"""
    MatchedIRFWeight

An entry of a `matched_irfs_weights` block (a row of MATLAB's `M_.matched_irfs_weights`): the weight of the pair of IRFs
(`variable1` in period `period1` after `shock1`, `variable2` in period `period2` after `shock2`).
"""
struct MatchedIRFWeight
    variable1::String
    period1::Int
    shock1::String
    variable2::String
    period2::Int
    shock2::String
    weight::Float64
end

matched_irfs(context::Context) = get!(() -> MatchedIRF[], context.workspaces, :matched_irfs)::Vector{MatchedIRF}
matched_irfs_weights(context::Context) =
    get!(() -> MatchedIRFWeight[], context.workspaces, :matched_irfs_weights)::Vector{MatchedIRFWeight}

# the number, or the vector of numbers, that an expression of the block stands for. MATLAB evaluates it in its workspace; here it is
# evaluated as Julia code (a vector defined on a line of the .mod file such as `xx = [1.0, 2.0];`)
function matched_irfs_numbers(context::Context, expression, block::AbstractString, what::AbstractString)
    expression isa Real && return [Float64(expression)]
    v = try
        dynare_parse_eval(String(expression), context)
    catch e
        error("$block: $what: Dynare.jl can't evaluate ($expression) (evaluated as Julia code, it raised: " *
              first(sprint(showerror, e), 300) * ")")
    end
    v isa Real && return [Float64(v)]
    v isa AbstractArray && all(x -> x isa Real, v) && !isempty(v) && return Float64.(vec(collect(v)))
    error("$block: $what: ($expression) is not a number or a vector of numbers")
end

"""
    matched_irfs!(context, field)

The block `matched_irfs`: its entries are added to those of the blocks before it, or replace them with the option `overwrite`
(MATLAB's `M_.matched_irfs`, as the preprocessor writes it in the driver).
"""
function matched_irfs!(context::Context, field::AbstractDict)
    entries = matched_irfs(context)
    get(field, "overwrite", false) in (true, 1) && empty!(entries)
    for c in field["contents"]
        what = "$(c["var"]), $(c["varexo"])"
        pvw = c["periods_values_weights"]
        push!(entries, MatchedIRF(c["var"], c["varexo"], [Int(p["period1"]):Int(p["period2"]) for p in pvw],
                                  [matched_irfs_numbers(context, p["value"], "matched_irfs", what) for p in pvw],
                                  [matched_irfs_numbers(context, p["weight"], "matched_irfs", what) for p in pvw]))
    end
    return entries
end

"""
    matched_irfs_weights!(context, field)

The block `matched_irfs_weights`: its entries are added to those of the blocks before it, or replace them with the option `overwrite`
(MATLAB's `M_.matched_irfs_weights`).
"""
function matched_irfs_weights!(context::Context, field::AbstractDict)
    entries = matched_irfs_weights(context)
    get(field, "overwrite", false) in (true, 1) && empty!(entries)
    for c in field["contents"]
        what = "$(c["endo1"]), $(c["exo1"]), $(c["endo2"]), $(c["exo2"])"
        w = matched_irfs_numbers(context, c["weight"], "matched_irfs_weights", what)
        length(w) == 1 ||
            error("method_of_moments: You specified a 'matched_irfs_weights' entry for an IRF matching involving $(c["endo1"])/$(c["exo1"]) " *
                  "and $(c["endo2"])/$(c["exo2"]),\n                   but the horizons do not match the length of 'weights'!")
        push!(entries, MatchedIRFWeight(c["endo1"], parse(Int, string(c["periods1"])), c["exo1"],
                                        c["endo2"], parse(Int, string(c["periods2"])), c["exo2"], only(w)))
    end
    return entries
end

"""
    IRFMatchingData

What `mom_method = irf_matching` matches (the outputs of MATLAB's matched_irfs_blocks.m and what run.m computes from them):
- `data`: the values of the IRFs, in the order of `index` (`oo_.mom.data_moments`);
- `W`, `Winv`, `Winv_logdet`: the weighting matrix, its inverse and the log determinant of the inverse (`oo_.mom.weighting_info`);
- `index`: the positions of the matched IRFs in an array periods × observed variables × shocks (`options_mom_.mom.irfIndex`);
- `horizon`: the last matched period (`options_mom_.irf`);
- `labels`: the variable, the shock and the period of each matched IRF.
"""
struct IRFMatchingData
    data::Vector{Float64}
    W::Matrix{Float64}
    Winv::Matrix{Float64}
    Winv_logdet::Float64
    index::Vector{Int}
    horizon::Int
    labels::Vector{Tuple{String, String, Int}}
end

"""
    matched_irfs_blocks(irfs, irf_weights, varobs, shocks) -> (data, W, index, horizon)

The values of the matched IRFs, their weighting matrix, their positions in an array periods × `varobs` × `shocks` and the
last period. Ported from matlab/+mom/matched_irfs_blocks.m (Dynare 7.2): the weights are 1 on the diagonal and 0 elsewhere unless
the blocks give them; a weight of `matched_irfs_weights` replaces the one of `matched_irfs`, and holds for the pair in both orders; a
second entry for the same variable and shock (from another block) replaces the values of the periods it shares with the first.

Difference from MATLAB: a period given twice for the same variable and shock in one block is an error. MATLAB means to test that
too, but tests each element of `periods` alone, so that there the last value counts.
"""
function matched_irfs_blocks(irfs::Vector{MatchedIRF}, irf_weights::Vector{MatchedIRFWeight}, varobs::Vector{String},
                             shocks::Vector{String})
    horizon = maximum(maximum(p; init = 0) for e in irfs for p in e.periods)
    dims = (horizon, length(varobs), length(shocks))
    position = LinearIndices(dims)
    data = fill(NaN, dims)
    diagonal = ones(prod(dims))
    for e in irfs
        v = findfirst(==(e.variable), varobs)
        v === nothing &&
            error("method_of_moments: You specified an IRF matching involving variable $(e.variable), but it is not declared as a varobs!")
        s = something(findfirst(==(e.shock), shocks))
        what = "method_of_moments: You specified an IRF matching involving variable $(e.variable) and shock $(e.shock)"
        allunique(reduce(vcat, e.periods)) || error("$what, but there were duplicate 'periods' in the specification!")
        for (periods, values, weights) in zip(e.periods, e.values, e.weights)
            n = length(periods)
            length(values) in (1, n) || error("$what, but the length of 'periods' does not match the length of 'values'!")
            length(weights) in (1, n) || error("$what, but the length of 'periods' does not match the length of 'weights'!")
            for (k, p) in enumerate(periods)
                p >= 1 || error("$what, but the period $p is not positive!")
                data[p, v, s] = length(values) == 1 ? values[1] : values[k]
                w = length(weights) == 1 ? weights[1] : weights[k]
                # as MATLAB: a weight of 1 doesn't replace the one of an earlier entry
                w == 1 || (diagonal[position[p, v, s]] = w)
            end
        end
    end
    index = findall(!isnan, vec(data))
    W = Matrix(Diagonal(diagonal[index]))
    # where each IRF is in the matched ones; the weights of the others are dropped (MATLAB: at the end)
    row = zeros(Int, length(data))
    row[index] = eachindex(index)
    for e in irf_weights
        v1 = findfirst(==(e.variable1), varobs)
        v2 = findfirst(==(e.variable2), varobs)
        for (v, name) in ((v1, e.variable1), (v2, e.variable2))
            v === nothing &&
                error("method_of_moments: You specified a weight for an IRF matching involving variable $name, but it is not a varobs!")
        end
        max(e.period1, e.period2) > horizon &&
            error("method_of_moments: You specified a 'matched_irfs_weights' entry for an IRF matching involving $(e.variable1)/$(e.shock1) and " *
                  "$(e.variable2)/$(e.shock2),\n                   but the horizon is larger than the maximum one declared in the 'matched_irfs' block!")
        min(e.period1, e.period2) >= 1 || error("matched_irfs_weights: the periods must be positive")
        i = row[position[e.period1, v1, something(findfirst(==(e.shock1), shocks))]]
        j = row[position[e.period2, v2, something(findfirst(==(e.shock2), shocks))]]
        (i == 0 || j == 0) && continue
        W[i, j] = W[j, i] = e.weight
    end
    return data[index], W, index, horizon
end

# the matched IRFs of `context` with the inverse of the weighting matrix, and the errors of run.m about it
function irf_matching_data(context::Context)
    varobs = context.work.observed_variables
    shocks = String.(get_exogenous(context.symboltable))
    data, W, index, horizon = matched_irfs_blocks(matched_irfs(context), matched_irfs_weights(context), varobs, shocks)
    Winv = try
        inv(W)
    catch e
        e isa Union{SingularException, LinearAlgebra.LAPACKException} || rethrow()
        fill(NaN, size(W))
    end
    all(isfinite, Winv) || error("method_of_moments: There are NaN or Inf values in inv(W), check your weighting matrix!")
    F = cholesky(Symmetric(Winv, :U); check = false)
    issuccess(F) || error("method_of_moments: Something wrong while computing log(det(inv(W))), check your weighting matrix!")
    Winv_logdet = 2 * sum(log, diag(F.U))
    isfinite(Winv_logdet) || error("method_of_moments: There are NaN or Inf values in log(det(inv(W))), check your weighting matrix!")
    positions = CartesianIndices((horizon, length(varobs), length(shocks)))[index]
    labels = [(varobs[p[2]], shocks[p[3]], p[1]) for p in positions]
    return IRFMatchingData(data, W, Winv, Winv_logdet, index, horizon, labels)
end
