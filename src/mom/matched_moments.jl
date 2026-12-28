# The block matched_moments, the moments of the data and the weighting matrix of GMM and SMM: matlab/+mom/matched_moments_block.m,
# get_data_moments.m, optimal_weighting_matrix.m and the data part of run.m (Dynare 7.2).

"""
    MatchedMoment

A line of the block `matched_moments` (a row of MATLAB's `M_.matched_moments`): the mean of the product of the variables `endos` (positions in the
order of declaration) in the periods `t + lags`, each to the power `powers`.
"""
struct MatchedMoment
    endos::Vector{Int}
    lags::Vector{Int}
    powers::Vector{Int}
end

matched_moments(context::Context) = get!(() -> MatchedMoment[], context.workspaces, :matched_moments)::Vector{MatchedMoment}

"""
    matched_moments!(context, field)

The block `matched_moments`. A second block replaces the first (MATLAB's driver assigns `M_.matched_moments` again).
"""
function matched_moments!(context::Context, field::AbstractDict)
    moments = matched_moments(context)
    empty!(moments)
    for m in field["moments"]
        push!(moments, MatchedMoment(Int.(m["endos"]), Int.(m["lags"]), Int.(m["powers"])))
    end
    return moments
end

# the moment with powers written as repeated factors, the last period at 0, the factors from the last period to the first
function canonical_moment(m::MatchedMoment)
    endos = reduce(vcat, (fill(v, p) for (v, p) in zip(m.endos, m.powers)); init = Int[])
    lags = reduce(vcat, (fill(l, p) for (l, p) in zip(m.lags, m.powers)); init = Int[])
    lags = lags .- maximum(lags)
    k = sortperm(lags; rev = true)      # stable, as MATLAB's sort
    return MatchedMoment(endos[k], lags[k], ones(Int, length(k)))
end

"""
    matched_moments_block(moments, method) -> (moments, duplicates)

The moments used by the estimation, each once (two moments that differ by a shift in time are the same), and the numbers of the lines dropped.
GMM uses them in canonical form (powers written as repeated factors, last period 0), SMM as the block gives them.
Ported from matlab/+mom/matched_moments_block.m (Dynare 7.2).
"""
function matched_moments_block(moments::Vector{MatchedMoment}, method::AbstractString)
    method == "GMM" && any(m -> sum(m.powers) > 2, moments) &&
        error("method_of_moments: GMM does not yet support product moments higher than 2. Change your 'matched_moments' block!")
    canonical = canonical_moment.(moments)
    seen = Set{Tuple{Vector{Int}, Vector{Int}}}()
    duplicates = Int[]
    for (k, m) in enumerate(canonical)
        key = (m.endos, m.lags)
        key in seen ? push!(duplicates, k) : push!(seen, key)
    end
    if !isempty(duplicates)
        println("Duplicate declared moments found and removed in 'matched_moments' block in rows:\n $(join(duplicates, "  ")).")
        println("Dynare will continue with remaining moment conditions")
    end
    kept = setdiff(eachindex(moments), duplicates)
    return (method == "GMM" ? canonical : moments)[kept], duplicates
end

is_first_moment(m::MatchedMoment) = sum(m.powers) == 1

# the name of a moment in the table (display_comparison_moments_irfs.m)
function moment_label(m::MatchedMoment, names::Vector{String})
    factors = map(zip(m.endos, m.lags, m.powers)) do (v, l, p)
        names[v] * (l == 0 ? "" : "($l)") * (p > 1 ? "^$p" : "")
    end
    return "E[" * join(factors, "*") * "]"
end

"""
    data_moments!(means, m_data, data, columns, moments)

The product of each moment in each period of `data` (periods × observed variables; `NaN`: missing) in the columns of `m_data` (not computed if it is
`nothing`) and its mean over the periods where it exists in `means`; a period where it doesn't (leads and lags, missing observations) gets the mean.
`columns[v]`: the column of variable `v`. Ported from matlab/+mom/get_data_moments.m (Dynare 7.2).
"""
function data_moments!(means::AbstractVector{Float64}, m_data::Union{Nothing, AbstractMatrix{Float64}}, data::AbstractMatrix{Float64},
                       columns::AbstractVector{Int}, moments::AbstractVector{MatchedMoment})
    T = size(data, 1)
    x = zeros(T)
    for (j, m) in enumerate(moments)
        fill!(x, 1.0)
        for (v, l, p) in zip(m.endos, m.lags, m.powers)
            c = columns[v]
            @inbounds for t in 1:T
                x[t] = 1 <= t + l <= T ? x[t] * data[t + l, c]^p : NaN
            end
        end
        n = count(!isnan, x)
        μ = n == T ? sum(x) / T : sum(z for z in x if !isnan(z); init = 0.0) / n
        means[j] = μ
        if m_data !== nothing
            @inbounds for t in 1:T
                m_data[t, j] = isnan(x[t]) ? μ : x[t]
            end
        end
    end
    return means
end

# the inverse of a symmetric matrix, by its Cholesky factor as MATLAB's backslash if there is one
function moments_inverse(S::AbstractMatrix{Float64})
    n = size(S, 1)
    F = cholesky(Symmetric(S, :U); check = false)
    issuccess(F) && return F \ Matrix{Float64}(I, n, n)
    return try
        S \ Matrix{Float64}(I, n, n)
    catch e
        e isa Union{SingularException, LinearAlgebra.LAPACKException} || rethrow()
        fill(NaN, n, n)
    end
end

"""
    optimal_weighting_matrix(m_data, moments, q_lag)

The inverse of the long-run covariance matrix of the moments (Newey and West's estimator with a Bartlett kernel of `q_lag` lags) around `moments`.
Ported from matlab/+mom/optimal_weighting_matrix.m (Dynare 7.2).
"""
function optimal_weighting_matrix(m_data::AbstractMatrix{Float64}, moments::AbstractVector{Float64}, q_lag::Integer)
    T, n = size(m_data)
    # moments × periods, for sums over the periods in order
    h = permutedims(m_data .- moments')
    Γ = zeros(n, n)
    S = zeros(n, n)
    for v in 0:q_lag
        fill!(Γ, 0.0)
        @inbounds for t in (1 + v):T, j in 1:n
            hj = h[j, t]
            for i in 1:n
                Γ[i, j] += h[i, t - v] * hj
            end
        end
        Γ ./= T
        if v == 0
            S .+= Γ
        else
            S .+= (1 - v / (q_lag + 1)) .* (Γ .+ Γ')
        end
    end
    W = moments_inverse(S)
    return (W .+ W') ./ 2
end

"""
    MomentsData

What GMM and SMM match: the `moments` of the block that are kept ([`matched_moments_block`](@ref)), their `labels`, the numbers of the lines dropped
(`duplicates`), their means in the data (`data`, MATLAB's `oo_.mom.data_moments`), their values in each period (`m_data`, `oo_.mom.m_data`), the number of
observations `nobs`, and `columns[v]`, the position of variable `v` among the observed variables (0: not observed).
"""
struct MomentsData
    moments::Vector{MatchedMoment}
    labels::Vector{String}
    duplicates::Vector{Int}
    data::Vector{Float64}
    m_data::Matrix{Float64}
    nobs::Int
    columns::Vector{Int}
end

# the observed variables in the sample of the option datafile (first_obs, nobs) or of the data command, NaN where missing (makedataset.m)
function moments_sample(context::Context, options)
    varobs = context.work.observed_variables
    sample = data_command_sample(context)
    if sample !== nothing
        check_data_command_datafile(context, options.datafile, "method_of_moments")
        return Matrix{Float64}(coalesce.(Matrix(sample), NaN))
    end
    isempty(options.datafile) && error("method_of_moments: datafile option is missing!")
    splitext(basename(options.datafile))[1] == basename(context.modfileinfo.modfilepath) &&
        error("method_of_moments: 'datafile' and mod file are not allowed to have the same name; change the name of the 'datafile'!")
    table = read_datafile(options.datafile, varobs)
    names = String.(column_labels(table))
    columns = [findfirst(==(v), names) for v in varobs]
    any(isnothing, columns) &&
        error("method_of_moments: the observed variable(s) $(join(varobs[isnothing.(columns)], ", ")) are not in $(options.datafile)")
    n = size(table, 1)
    1 <= options.first_obs <= n || error("method_of_moments: first_obs = $(options.first_obs) is not a row of $(options.datafile) ($n observations)")
    last_obs = options.nobs == 0 ? n : options.first_obs + options.nobs - 1
    last_obs <= n ||
        error("method_of_moments: Given first_obs=$(options.first_obs) and $n total observations in the dataset, the current nobs of $(options.nobs) " *
              "must not be greater than $(n - options.first_obs + 1)!")
    return Matrix{Float64}(coalesce.(Matrix(table)[options.first_obs:last_obs, columns], NaN))
end

# get_filtered_time_series.m with a mean of zero; the periods that the band-pass filter can't compute are missing
function moments_filter(y::Matrix{Float64}, options)
    options.hp_filter > 0 && return hp_filter_cycle(y, options.hp_filter)
    options.one_sided_hp_filter > 0 && return one_sided_hp_filter_cycle(y, options.one_sided_hp_filter)
    if options.bandpass_filter
        K = BANDPASS_K
        size(y, 1) > 2 * K || error("method_of_moments: the band-pass filter needs more than $(2 * K) observations")
        pad = fill(NaN, K, size(y, 2))
        return vcat(pad, baxter_king_filter(y, options.bandpass_passband[1], options.bandpass_passband[2], K), pad)
    end
    return y
end
has_moments_filter(options) = options.hp_filter > 0 || options.one_sided_hp_filter > 0 || options.bandpass_filter

# the mean of each column over the periods without NaN taken out
function moments_demean!(y::Matrix{Float64})
    for c in eachcol(y)
        observed = filter(!isnan, c)
        c .-= sum(observed) / length(observed)
    end
    return y
end

# The means of `moments` in `y` (periods × observed variables): the first moments from the series as they are, the others after `prefilter` and the
# filters (run.m and objective_function.m). Changes `y`.
function sample_moments!(means::Vector{Float64}, m_data::Union{Nothing, Matrix{Float64}}, y::Matrix{Float64}, columns::Vector{Int},
                         moments::Vector{MatchedMoment}, options)
    first_moments = findall(is_first_moment, moments)
    others = findall(!is_first_moment, moments)
    part(k) = m_data === nothing ? nothing : view(m_data, :, k)
    isempty(first_moments) || data_moments!(view(means, first_moments), part(first_moments), y, columns, moments[first_moments])
    if !isempty(others)
        options.prefilter && moments_demean!(y)
        data_moments!(view(means, others), part(others), moments_filter(y, options), columns, moments[others])
    end
    return means
end

# the moments of the block and their values in the data, with the checks of run.m
function moments_data(context::Context, options)
    names = String.(get_endogenous(context.symboltable))
    varobs = context.work.observed_variables
    moments, duplicates = matched_moments_block(matched_moments(context), options.method)
    columns = [something(findfirst(==(n), varobs), 0) for n in names]
    unobserved = sort(unique(v for m in moments for v in m.endos if columns[v] == 0))
    isempty(unobserved) ||
        error("method_of_moments: You specified moments involving $(join(names[unobserved], ", ")), but it is not a varobs!")
    y = moments_sample(context, options)
    T = size(y, 1)
    lags = reduce(vcat, m.lags for m in moments)
    maximum(lags) - minimum(lags) > T + 1 && error("method_of_moments: Dataset is too short to compute higher than first moments!")
    any(isnan, y) && has_moments_filter(options) && error("method_of_moments: missing data is incompatible with filtering data!")
    println("Computing data moments. Note that NaN values in the moments (due to leads and lags or missing data) are replaced by the mean of the " *
            "corresponding moment.")
    data = fill(NaN, length(moments))
    m_data = fill(NaN, T, length(moments))
    sample_moments!(data, m_data, y, columns, moments, options)
    return MomentsData(moments, [moment_label(m, names) for m in moments], duplicates, data, m_data, T, columns)
end
