# The block heteroskedastic_shocks and the option heteroskedastic_filter: standard errors of the shocks that
# change from one period to the next, in the Kalman filters and smoothers.
# Ported from Dynare 7.2 (Dynare Team, GPL-3+): matlab/kalman/get_Qvec_heteroskedastic_filter.m, the section "set
# heteroskedastic shocks" of matlab/estimation/dynare_estimation_init.m, the check of
# matlab/estimation/initial_estimation_checks.m, and the branches with a covariance matrix per period (`isqvec`) of
# matlab/kalman/likelihood/ (kalman_filter_d.m, missing_observations_kalman_filter_d.m, univariate_kalman_filter.m,
# univariate_kalman_filter_d.m) and matlab/kalman/missing_DiffuseKalmanSmootherH3_Z.m.
#
# The convention, MATLAB's `Qvec`: an array shock × shock × (nobs + 1), whose page t is the covariance matrix of the
# shocks that move the state from t - 1 to t. A filter started at the prediction for period 1 uses the pages 2 to
# nobs + 1; page nobs + 1 is that of the prediction made in the last period. KalmanFilterTools' `kalman_smoother!` and
# `diffuse_kalman_smoother!` take a three-dimensional `Q` whose page t moves the state from t to t + 1: `Qvec[:, :, 2:end]`.
# Its likelihood functions and its univariate smoother take one matrix only: the multivariate likelihood calls
# `kalman_likelihood` once per run of periods with the same matrix; the other filters are ported here.
# Parity test: test/parity/heteroskedastic.

# an entry of the block: a standard error (`values`) or a scale (`scales`) of the shock `exo` (declaration order) in the
# periods `first` to `last`, rows of the data file or dates
struct HeteroskedasticShock
    exo::Int
    first::PeriodsSinceEpoch
    last::PeriodsSinceEpoch
    dated::Bool
    value::Float64
end

"""
    HeteroskedasticShocks

The state of the heteroskedastic filter (`context.workspaces[:heteroskedastic_shocks]`): the entries of the blocks
(`values`, `scales`: MATLAB's `M_.heteroskedastic_shocks.Qvalue_orig` and `Qscale_orig`), whether the option
`heteroskedastic_filter` was given (`filter`: MATLAB's `options_.heteroskedastic_filter`, which stays set for the
commands that follow), the date of the first row of the data file (`nothing` for undated data), and for the sample of the
command that runs, shock × (nobs + 1), the variances (`Qvalue`) and the squared scales (`Qscale`), NaN where not set
(MATLAB's `M_.heteroskedastic_shocks.Qvalue` and `Qscale`).
"""
mutable struct HeteroskedasticShocks
    values::Vector{HeteroskedasticShock}
    scales::Vector{HeteroskedasticShock}
    filter::Bool
    first_date::Union{Nothing, PeriodsSinceEpoch}
    Qvalue::Matrix{Float64}
    Qscale::Matrix{Float64}
end
HeteroskedasticShocks() = HeteroskedasticShocks(HeteroskedasticShock[], HeteroskedasticShock[], false, nothing,
                                                zeros(0, 0), zeros(0, 0))

heteroskedastic_state(context::Context) =
    get!(() -> HeteroskedasticShocks(), context.workspaces, :heteroskedastic_shocks)::HeteroskedasticShocks

"Whether the Kalman filters use the heteroskedastic_shocks blocks (MATLAB's `options_.heteroskedastic_filter`)."
heteroskedastic_filter(context::Context) =
    haskey(context.workspaces, :heteroskedastic_shocks) && heteroskedastic_state(context).filter

"""
    heteroskedastic_shocks!(context, field)

Handles a `heteroskedastic_shocks` block: adds its values and scales to those of the blocks before it (`overwrite`: in
their place). Where several entries concern a shock in a period, the last one counts. The expressions are evaluated
here, as in MATLAB's driver.
"""
function heteroskedastic_shocks!(context::Context, field::Dict{String, Any})
    h = heteroskedastic_state(context)
    if get(field, "overwrite", false) == true
        empty!(h.values)
        empty!(h.scales)
    end
    for (list, key, entries) in ((get(field, "shocks_values", []), "values", h.values),
                                 (get(field, "shocks_scales", []), "scales", h.scales))
        for s in list
            name = String(s["var"])
            (haskey(context.symboltable, name) && is_exogenous(name, context.symboltable)) ||
                error("heteroskedastic_shocks: $name is not an exogenous variable")
            exo = context.symboltable[name].orderintype
            for v in s[key]
                value = dynare_parse_eval(String(v["value"]), context)
                value isa Real || error("heteroskedastic_shocks: the $key of $name must be numbers, got $(v["value"])")
                p1, p2 = heteroskedastic_period(v["period1"]), heteroskedastic_period(v["period2"])
                push!(entries, HeteroskedasticShock(exo, p1, p2, !(v["period1"] isa Integer), Float64(value)))
            end
        end
    end
    return nothing
end

# a period of the block in the preprocessor's JSON: a row of the data file, or a date ("dates('1950Q3')")
heteroskedastic_period(p::Integer) = Undated(p)
function heteroskedastic_period(p::AbstractString)
    m = match(r"^dates\('([^']*)'\)$", strip(p))
    return dseries_date(m === nothing ? p : m.captures[1])
end

"""
    prepare_heteroskedastic_filter!(context, first_obs, nobs)

The variances and squared scales of each period of the sample, before a command runs a filter: rows `first_obs` to
`first_obs + nobs - 1` of the data file. Nothing without the option `heteroskedastic_filter`. As in MATLAB, a period
given as a row of the data file may be one period past the sample (it then changes the variance of the last prediction),
a date may not; the periods outside are left out; a value and a scale for the same shock in the same period are an error;
a scale of zero in the first period gives a message (the variance of the state in the first period uses the shock's own
variance). Undated data have MATLAB's dates 1Y, 2Y, ....
Ported from matlab/estimation/dynare_estimation_init.m (lines 580-644, Dynare 7.2).
"""
function prepare_heteroskedastic_filter!(context::Context, first_obs::Int, nobs::Int)
    heteroskedastic_filter(context) || return nothing
    h = heteroskedastic_state(context)
    n = context.models[1].exogenous_nbr
    first_date = h.first_date === nothing ? YearSE(1) : h.first_date
    h.first_date === nothing && any(e -> e.dated, vcat(h.values, h.scales)) &&
        @warn "heteroskedastic_shocks: the block has dates, but the data file has none: its rows are the years 1Y, 2Y, ... (as in MATLAB Dynare)"
    h.Qvalue = fill(NaN, n, nobs + 1)
    h.Qscale = fill(NaN, n, nobs + 1)
    for (entries, Q) in ((h.values, h.Qvalue), (h.scales, h.Qscale)), e in entries
        if e.dated
            typeof(e.first) == typeof(first_date) == typeof(e.last) ||
                error("heteroskedastic_shocks: dates in \"periods\" do not have the same frequency as those in the dataset")
            row1 = ExtendedDates.value(e.first) - ExtendedDates.value(first_date) + 1
            row2 = ExtendedDates.value(e.last) - ExtendedDates.value(first_date) + 1
            last_row = first_obs + nobs - 1
        else
            row1, row2 = Int(e.first), Int(e.last)
            last_row = first_obs + nobs
        end
        for row in max(row1, first_obs):min(row2, last_row)
            Q[e.exo, row - first_obs + 1] = e.value^2
        end
    end
    zero_scale = findall(iszero, view(h.Qscale, :, 1))
    if !isempty(zero_scale)
        names = join(get_exogenous(context.symboltable)[zero_scale], ", ")
        println("\ndynare_estimation_init: WARNING: The scale for shock(s) $names is set to zero in the first period.")
        println("dynare_estimation_init: During Kalman filter initialization, these shocks will still be considered non-zero (using the base variance from M_.Sigma_e).")
        println("dynare_estimation_init: Check whether that is desired behavior.")
    end
    any(.!isnan.(h.Qvalue) .& .!isnan.(h.Qscale)) &&
        error("Scale and value defined for the same shock in the same period with \"heteroskedastic_shocks\".")
    return nothing
end

"""
    set_heteroskedastic_filter!(context, option, first_date)

Before [`prepare_heteroskedastic_filter!`](@ref): the option of the command (`true` or, if not given, `false`: the
option of an earlier command holds, as MATLAB's `options_`) and the date of the first row of its data file (`nothing`:
undated data).
"""
function set_heteroskedastic_filter!(context::Context, option::Bool, first_date)
    option || heteroskedastic_filter(context) || return nothing
    h = heteroskedastic_state(context)
    h.filter = true
    h.first_date = first_date === nothing || first_date isa Undated ? nothing : first_date
    return nothing
end

# the option of the estimation command and its sample (`context.work.data`). The rows of dated data are counted from the
# first date of the data file
function estimation_heteroskedastic_filter!(context::Context, options, nobs::Int)
    options.heteroskedastic_filter || heteroskedastic_filter(context) || return nothing
    label = row_labels(context.work.data)[1]
    first_obs = 1
    first_date = nothing
    if label isa Undated
        first_obs = Int(label)
    else
        table = isempty(options.datafile) ? options.data : read_datafile(options.datafile, context.work.observed_variables)
        first_date = row_labels(table)[1]
        first_obs = ExtendedDates.value(label) - ExtendedDates.value(first_date) + 1
    end
    set_heteroskedastic_filter!(context, options.heteroskedastic_filter, first_date)
    isempty(context.work.occbin.constraints) || !context.work.occbin.inversion_filter ||
        @info "estimation: the inversion filter doesn't use the heteroskedastic_shocks blocks (as in MATLAB Dynare)"
    return prepare_heteroskedastic_filter!(context, first_obs, nobs)
end

"""
    heteroskedastic_covariances(context, Q, nobs) -> Qvec or nothing

The covariance matrix of the shocks in each period (shock × shock × (nobs + 1)) from the one of the parameters, `Q`;
`nothing` without the option `heteroskedastic_filter`. Ported from
matlab/kalman/get_Qvec_heteroskedastic_filter.m (Dynare 7.2): with a diagonal `Q` the variances are replaced (`values`)
or multiplied (`scales`); otherwise the rows and columns are scaled, which keeps the correlations (a shock without
variance gets its value on the diagonal).
"""
function heteroskedastic_covariances(context::Context, Q::AbstractMatrix, nobs::Integer)::Union{Nothing, Array{Float64, 3}}
    heteroskedastic_filter(context) || return nothing
    h = heteroskedastic_state(context)
    size(h.Qvalue) == (size(Q, 1), nobs + 1) ||
        error("heteroskedastic_filter: the variances of the shocks were prepared for $(size(h.Qvalue, 2) - 1) observations, not $nobs")
    n = size(Q, 1)
    Qvec = repeat(Matrix{Float64}(Q), 1, 1, nobs + 1)
    diagonal = all(i == j || abs(Q[i, j]) < 1e-14 for i in 1:n, j in 1:n)
    for t in 1:(nobs + 1)
        Qt = view(Qvec, :, :, t)
        for (V, isvalue) in ((h.Qvalue, true), (h.Qscale, false))
            set = findall(!isnan, view(V, :, t))
            isempty(set) && continue
            if diagonal
                # MATLAB's diag(...) of the shocks concerned: their covariances (below 1e-14) become 0
                for j in set, i in set
                    Qt[i, j] = i != j ? 0.0 : isvalue ? V[i, t] : Qt[i, i] * V[i, t]
                end
            else
                for i in set
                    if isvalue && !(Q[i, i] > 1e-14)
                        Qt[i, i] = V[i, t]
                    else
                        s = sqrt(isvalue ? V[i, t] / Q[i, i] : V[i, t])
                        Qt[i, :] .*= s
                        Qt[:, i] .*= s
                    end
                end
            end
        end
    end
    return Qvec
end

"""
    heteroskedastic_shocks_check(context, observations, nonzero_me)

The check of matlab/estimation/initial_estimation_checks.m (lines 45-59 and 144-147, Dynare 7.2) that replaces, with
`heteroskedastic_filter`, that of the number of shocks with a variance: in each period, the variables observed against
the shocks that are not switched off (or that a value switches on), plus the measurement errors.
"""
function heteroskedastic_shocks_check(context::Context, observations, nonzero_me::Int)
    h = heteroskedastic_state(context)
    has_variance = .!iszero.(diag(context.models[1].Sigma_e))
    for t in axes(observations, 2)
        shocks = count(has_variance)
        for i in eachindex(has_variance)
            if has_variance[i]
                shocks -= (h.Qscale[i, t] == 0) + (h.Qvalue[i, t] == 0)
            else
                shocks += h.Qvalue[i, t] > 0
            end
        end
        count(!ismissing, view(observations, :, t)) > shocks + nonzero_me &&
            error("initial_estimation_checks:: Estimation can't take place because too many shocks have been calibrated with a zero variance: Check heteroskedastic block and shocks calibration!")
    end
    return nothing
end

# the covariance matrix of the shocks of period t: that of `Qvec`, or the same in every period
shock_covariance(Q::AbstractMatrix, t::Integer) = Q
shock_covariance(Q::AbstractArray{Float64, 3}, t::Integer) = Q[:, :, t]

# the shocks followed by the measurement errors (the augmented state vector of the univariate filters)
append_measurement_errors(Q::AbstractMatrix, H::AbstractMatrix) = cat(Q, H; dims = (1, 2))
append_measurement_errors(Q::AbstractArray{Float64, 3}, H::AbstractMatrix) =
    stack_pages([append_measurement_errors(Q[:, :, t], H) for t in axes(Q, 3)])

stack_pages(pages::Vector{Matrix{Float64}}) = reshape(reduce(hcat, pages), size(pages[1])..., length(pages))

"""
    heteroskedastic_multivariate_loglikelihood(Y, Z, H, T, R, Qvec, a, P, start, last, presample, ws, data_pattern,
                                               options, steady_state_start, complex_likelihood; lagged_states)

[`multivariate_loglikelihood`](@ref) with a covariance matrix of the shocks per period: KalmanFilterTools'
`kalman_likelihood` on each run of periods whose next period has the same matrix (it leaves the prediction for the period
after the last one in `a` and `P`). The filter never switches to the steady-state filter (kalman_filter.m,
missing_observations_kalman_filter.m: `~isqvec`).
"""
function heteroskedastic_multivariate_loglikelihood(Y, Z, H, T, R, Qvec::Array{Float64, 3}, a, P, start, last, presample, ws,
                                                    data_pattern::Vector{Vector{Int}}, options::LikelihoodOptions,
                                                    steady_state_start, complex_likelihood; lagged_states = nothing)
    full_filter = LikelihoodOptions(kalman_tol = options.kalman_tol, riccati_tol = -1.0)
    complex_run = Ref(false)
    complex_any = false
    loglik = 0.0
    t1 = start
    while t1 <= last
        t2 = t1
        while t2 < last && same_page(Qvec, t1 + 1, t2 + 2)
            t2 += 1
        end
        skipped = clamp(start + presample - t1, 0, t2 - t1 + 1)
        l = multivariate_loglikelihood(Y, Z, H, T, R, Qvec[:, :, t1 + 1], a, P, t1, t2, skipped, ws, data_pattern,
                                       full_filter, steady_state_start, complex_run; lagged_states = lagged_states)
        l == -Inf && return -Inf
        complex_any |= complex_run[]
        loglik += l
        t1 = t2 + 1
    end
    complex_likelihood[] = complex_any
    steady_state_start[] = last + 1
    return loglik
end

same_page(Q::Array{Float64, 3}, s::Int, t::Int) = all(j -> all(i -> Q[i, j, s] == Q[i, j, t], axes(Q, 1)), axes(Q, 2))

"""
    heteroskedastic_univariate_likelihood(Y, Z, H1, T, R, Qvec, a, P, start, last, presample, kalman_tol, data_pattern)
        -> (loglik, lik)

KalmanFilterTools' `univariate_kalman_likelihood` (the same arguments and results) with a covariance matrix of the shocks
per period, hence without the steady-state filter. Ported from
matlab/kalman/likelihood/univariate_kalman_filter.m (Dynare 7.2).
"""
function heteroskedastic_univariate_likelihood(Y::AbstractMatrix, Z::AbstractMatrix{Float64}, H1::AbstractVector{Float64},
                                               T::AbstractMatrix{Float64}, R::AbstractMatrix{Float64}, Qvec::Array{Float64, 3},
                                               a0::AbstractVector{Float64}, P0::AbstractMatrix{Float64}, start::Integer,
                                               last::Integer, presample::Integer, kalman_tol::Real, data_pattern)
    a = Vector{Float64}(a0)
    P = Matrix{Float64}(P0)
    PZ = similar(a)
    Ta = similar(a)
    TP = similar(P)
    lik = zeros(last - start + 1, size(Y, 1))
    QQ = zeros(0, 0)
    for t in start:last
        s = t - start + 1
        symmetrize!(P)
        for (i, j) in enumerate(data_pattern[t])
            z = view(Z, j, :)
            v = Y[j, t]::Float64 - dot(z, a)
            mul!(PZ, P, z)
            F = dot(z, PZ) + H1[j]
            if F > kalman_tol
                lik[s, i] = log(F) + v * v / F + log(2π)
                a .+= PZ .* (v / F)
                mul!(P, PZ, transpose(PZ), -1 / F, 1.0)
            elseif F < 0
                return NaN, lik
            end
        end
        copyto!(a, mul!(Ta, T, a))
        (t == start || !same_page(Qvec, t, t + 1)) && (QQ = R * Qvec[:, :, t + 1] * transpose(R))
        mul!(P, mul!(TP, T, P), transpose(T))
        P .+= QQ
    end
    lik .*= 0.5
    return -sum(view(lik, (1 + presample):size(lik, 1), :)), lik
end

function symmetrize!(P::Matrix{Float64})
    for j in axes(P, 2), i in 1:(j - 1)
        P[i, j] = P[j, i] = (P[i, j] + P[j, i]) / 2
    end
    return P
end

"""
    heteroskedastic_filter_d_likelihood(Y, Z, H, T, R, Qvec, a, Pinf, Pstar, start, last, presample, kalman_tol,
                                        diffuse_kalman_tol, data_pattern; missing_observations, complex_likelihood)
        -> (dloglik, dlik, a, Pstar, d)

KalmanFilterTools' `kalman_filter_d_likelihood` (the same arguments and results) with a covariance matrix of the shocks
per period. Ported from matlab/kalman/likelihood/kalman_filter_d.m and missing_observations_kalman_filter_d.m
(Dynare 7.2).
"""
function heteroskedastic_filter_d_likelihood(Y::AbstractMatrix, Z::AbstractMatrix{Float64}, H::AbstractMatrix{Float64},
                                             T::AbstractMatrix{Float64}, R::AbstractMatrix{Float64}, Qvec::Array{Float64, 3},
                                             a::AbstractVector{Float64}, Pinf::AbstractMatrix{Float64},
                                             Pstar::AbstractMatrix{Float64}, start::Integer, last::Integer,
                                             presample::Integer, kalman_tol::Real, diffuse_kalman_tol::Real, data_pattern;
                                             missing_observations::Bool = false,
                                             complex_likelihood::Base.RefValue{Bool} = Ref(false))
    dlik = Float64[]
    complex_likelihood[] = false
    stopped = (-Inf, dlik, a, Pstar, 0)
    # kalman_filter_d.m tests the rank of Z*Pinf*Z', missing_observations_kalman_filter_d.m that of Pinf
    diffuse(Pinf) = KalmanFilterTools.matlab_rank(missing_observations ? Pinf : Z * Pinf * transpose(Z), diffuse_kalman_tol) > 0
    t = start
    while diffuse(Pinf) && t <= last
        QQ = R * Qvec[:, :, t + 1] * transpose(R)
        di = data_pattern[t]
        if isempty(di)
            push!(dlik, 0.0)
            a, Pstar, Pinf = T * a, T * Pstar * transpose(T) + QQ, T * Pinf * transpose(T)
            t += 1
            continue
        end
        z = Z[di, :]
        v = Vector{Float64}(Y[di, t]) - z * a
        Finf = z * Pinf * transpose(z)
        Fstar = z * Pstar * transpose(z) + H[di, di]
        constant = length(di) * log(2π)
        if KalmanFilterTools.matlab_rcond(Finf) < diffuse_kalman_tol
            # singular but not zero, or a singular Fstar: the univariate diffuse filter
            all(abs.(Finf) .< diffuse_kalman_tol) || return stopped
            KalmanFilterTools.matlab_rcond(Fstar) < kalman_tol && return stopped
            dFstar = det(Fstar)
            dFstar < 0 && t - start + 1 > presample && (complex_likelihood[] = true)
            iFstar = inv(Fstar)
            Kstar = Pstar * transpose(z) * iFstar
            push!(dlik, 0.5 * (log(abs(dFstar)) + dot(v, iFstar * v) + constant))
            Pinf = T * Pinf * transpose(T)
            Pstar = T * (Pstar - Pstar * transpose(z) * transpose(Kstar)) * transpose(T) + QQ
            a = T * (a + Kstar * v)
        else
            push!(dlik, 0.5 * (log(det(Finf)) + constant))
            iFinf = inv(Finf)
            Kinf = Pinf * transpose(z) * iFinf
            Kstar = (Pstar * transpose(z) - Kinf * Fstar) * iFinf
            Pstar = T * (Pstar - Pstar * transpose(z) * transpose(Kinf) - Pinf * transpose(z) * transpose(Kstar)) * transpose(T) + QQ
            Pinf = T * (Pinf - Pinf * transpose(z) * transpose(Kinf)) * transpose(T)
            a = T * (a + Kinf * v)
        end
        t += 1
    end
    # the filter never left the diffuse periods
    t > last && return NaN, dlik, a, Pstar, length(dlik)
    return -sum(view(dlik, (1 + presample):length(dlik))), dlik, a, Pstar, length(dlik)
end

# the update of the state by one observation in the diffuse periods (Koopman and Durbin (2000), eq. (16) and (17)):
# returns the updated mean and variances, and what the backward pass of the smoother needs
function diffuse_univariate_update(y::Float64, z, h::Float64, a, Pinf, Pstar, kalman_tol, diffuse_kalman_tol)
    v = y - dot(z, a)
    Kstar = Pstar * z
    Fstar = dot(z, Kstar) + h
    Kinf = Pinf * z
    Finf = dot(z, Kinf)
    if Finf > diffuse_kalman_tol
        k = Kinf / Finf
        a = a + k * v
        Pstar = Pstar + Kinf * transpose(k) * (Fstar / Finf) - Kstar * transpose(k) - k * transpose(Kstar)
        Pinf = Pinf - Kinf * transpose(k)
    elseif Fstar > kalman_tol
        a = a + Kstar * (v / Fstar)
        Pstar = Pstar - Kstar * (transpose(Kstar) / Fstar)
    end
    return a, Pinf, Pstar, (v = v, Finf = Finf, Fstar = Fstar, Kinf = Kinf, Kstar = Kstar)
end

"""
    heteroskedastic_univariate_filter_d_likelihood(Y, Z, H1, T, R, Qvec, a, Pinf, Pstar, start, last, presample,
                                                   kalman_tol, diffuse_kalman_tol, data_pattern)
        -> (dloglik, dlik, a, Pstar, d)

KalmanFilterTools' `univariate_kalman_filter_d_likelihood` (the same arguments and results) with a covariance matrix of
the shocks per period. Ported from matlab/kalman/likelihood/univariate_kalman_filter_d.m (Dynare 7.2).
"""
function heteroskedastic_univariate_filter_d_likelihood(Y::AbstractMatrix, Z::AbstractMatrix{Float64},
                                                        H1::AbstractVector{Float64}, T::AbstractMatrix{Float64},
                                                        R::AbstractMatrix{Float64}, Qvec::Array{Float64, 3},
                                                        a::AbstractVector{Float64}, Pinf::AbstractMatrix{Float64},
                                                        Pstar::AbstractMatrix{Float64}, start::Integer, last::Integer,
                                                        presample::Integer, kalman_tol::Real, diffuse_kalman_tol::Real,
                                                        data_pattern)
    llik = zeros(last - start + 1, size(Y, 1))
    newrank = KalmanFilterTools.matlab_rank(Pinf, diffuse_kalman_tol)
    t = start
    d = 0
    while newrank > 0 && t <= last
        d += 1
        for j in data_pattern[t]
            a, Pinf, Pstar, o = diffuse_univariate_update(Y[j, t]::Float64, Z[j, :], H1[j], a, Pinf, Pstar, kalman_tol,
                                                          diffuse_kalman_tol)
            if o.Finf > diffuse_kalman_tol
                llik[d, j] = 0.5 * (log(o.Finf) + log(2π))
            elseif o.Fstar > kalman_tol
                llik[d, j] = 0.5 * (log(o.Fstar) + o.v^2 / o.Fstar + log(2π))
            elseif o.Fstar < 0 || o.Finf < 0
                return NaN, llik[1:d, :], a, Pstar, d
            end
        end
        a = T * a
        Pstar = T * Pstar * transpose(T) + R * Qvec[:, :, t + 1] * transpose(R)
        Pinf = T * Pinf * transpose(T)
        newrank = KalmanFilterTools.matlab_rank(Z * Pinf * transpose(Z), diffuse_kalman_tol)
        t += 1
    end
    t > last && return NaN, llik[1:d, :], a, Pstar, d
    return -sum(view(llik, (1 + presample):d, :)), llik[1:d, :], a, Pstar, d
end

# the likelihoods of the filters of filter_loglikelihood!: KalmanFilterTools' with one covariance matrix of the shocks
filter_d_likelihood(Y, Z, H, T, R, Q::AbstractMatrix, args...; kwargs...) =
    kalman_filter_d_likelihood(Y, Z, H, T, R, Q, args...; kwargs...)
filter_d_likelihood(Y, Z, H, T, R, Q::Array{Float64, 3}, args...; kwargs...) =
    heteroskedastic_filter_d_likelihood(Y, Z, H, T, R, Q, args...; kwargs...)
univariate_filter_d_likelihood(Y, Z, H1, T, R, Q::AbstractMatrix, args...) =
    univariate_kalman_filter_d_likelihood(Y, Z, H1, T, R, Q, args...)
univariate_filter_d_likelihood(Y, Z, H1, T, R, Q::Array{Float64, 3}, args...) =
    heteroskedastic_univariate_filter_d_likelihood(Y, Z, H1, T, R, Q, args...)

"""
    heteroskedastic_univariate_smoother(Y, Z, H1, T, R, Qvec, a1, Pinf, Pstar, kalman_tol, diffuse_kalman_tol,
                                        data_pattern; nk = 1, state_uncertainty = false, redux = false,
                                        filter_covariance = false, decomposition = false)

KalmanFilterTools' `univariate_kalman_smoother` (the same arguments and results) with a covariance matrix of the shocks
per period. Ported from matlab/kalman/missing_DiffuseKalmanSmootherH3_Z.m (Dynare 7.2, without OccBin). As in MATLAB, the
variance of a forecast k periods ahead uses the matrix of the next period at each step, and the decomposition of the
forecasts that of the period after the sample. Unlike MATLAB: `N1` is updated at an observation with `Finf = 0` (as in
KalmanFilterTools), and with `redux` the variance of `[α_t; e_t]` is that of the shocks of period t (MATLAB takes the
matrix of period 1).
"""
function heteroskedastic_univariate_smoother(Y::AbstractMatrix, Z::AbstractMatrix{Float64}, H1::AbstractVector{Float64},
                                             T::AbstractMatrix{Float64}, R::AbstractMatrix{Float64}, Qvec::Array{Float64, 3},
                                             a_initial::AbstractVector{Float64}, Pinf1::AbstractMatrix{Float64},
                                             Pstar1::AbstractMatrix{Float64}, kalman_tol::Real, diffuse_kalman_tol::Real,
                                             data_pattern; nk::Integer = 1, state_uncertainty::Bool = false,
                                             redux::Bool = false, filter_covariance::Bool = false,
                                             decomposition::Bool = false)
    pp, smpl = size(Y)
    mm = size(T, 1)
    rr = size(Qvec, 1)
    QQ(t) = R * Qvec[:, :, t] * transpose(R)
    QRt(t) = Qvec[:, :, t] * transpose(R)
    a = zeros(mm, smpl)
    a1 = zeros(mm, smpl + 1)
    a1[:, 1] = a_initial
    aK = zeros(nk, mm, smpl + nk)
    PK = filter_covariance ? zeros(nk, mm, mm, smpl + nk) : nothing
    # the predicted variances, and the observations of each period: v, F, K of each update
    P1 = zeros(mm, mm, smpl + 1)
    Pinf_1 = zeros(mm, mm, smpl + 1)
    updates = [NamedTuple{(:v, :Finf, :Fstar, :Kinf, :Kstar), Tuple{Float64, Float64, Float64, Vector{Float64}, Vector{Float64}}}[]
               for _ in 1:smpl]
    alphahat = zeros(mm, smpl)
    etahat = zeros(rr, smpl)
    aalphahat = zeros(mm, redux ? smpl : 0)
    eetahat = zeros(rr, redux ? smpl : 0)
    aalphahat0 = zeros(redux ? mm : 0)
    nv = redux ? mm + rr : mm
    V = zeros(nv, nv, state_uncertainty ? smpl : 0)
    full_P(M, t) = redux ? [M R * Qvec[:, :, t]; transpose(R * Qvec[:, :, t]) Qvec[:, :, t]] : M
    padded(M) = redux ? [M zeros(mm, rr); zeros(rr, mm + rr)] : M
    rank_Pinf(M) = KalmanFilterTools.matlab_rank(Z * M * transpose(Z), diffuse_kalman_tol)
    # r_{t,0} from r_{t,p}: the observations of period t from the last to the first (DK (2012), 6.15)
    function backward(r, t)
        for (i, o) in Iterators.reverse(collect(zip(data_pattern[t], updates[t])))
            o.Fstar > kalman_tol || continue
            z = Z[i, :]
            r = z * (o.v / o.Fstar) + r - z * (dot(o.Kstar, r) / o.Fstar)
        end
        return r
    end
    zero_Pinf = zeros(mm, mm)
    P = Matrix{Float64}(Pstar1)
    Pinf = Matrix{Float64}(Pinf1)
    newrank = rank_Pinf(Pinf)
    # with diffuse periods, period 0 is a filter step without observations
    newrank > 0 && (P = T * P * transpose(T) + QQ(1))
    d = 0
    for t in 1:smpl
        diffuse = newrank > 0
        diffuse && (d = t)
        P1[:, :, t] = P
        diffuse && (Pinf_1[:, :, t] = Pinf)
        at = a1[:, t]
        for i in data_pattern[t]
            at, Pinf_t, P, o = diffuse_univariate_update(Y[i, t]::Float64, Z[i, :], H1[i], at, diffuse ? Pinf : zero_Pinf, P,
                                                         kalman_tol, diffuse_kalman_tol)
            diffuse ? (Pinf = Pinf_t) : (P = (P + transpose(P)) / 2)
            push!(updates[t], o)
        end
        a[:, t] = at
        if redux && !diffuse
            # the smoother recursions from t back to t - 1
            r = backward(zeros(mm), t)
            eetahat[:, t] = QRt(t) * r
            r = transpose(T) * r
            if t - 1 >= d + 1
                r = backward(r, t - 1)
                aalphahat[:, t - 1] = a1[:, t - 1] + P1[:, :, t - 1] * r
            end
            t == 1 && (aalphahat0 = P1[:, :, 1] * r)
        end
        a1[:, t + 1] = T * at
        QQt = QQ(t + 1)
        P = T * P * transpose(T) + QQt
        if diffuse
            Pinf = T * Pinf * transpose(T)
            newrank = rank_Pinf(Pinf)
        else
            P = (P + transpose(P)) / 2
        end
        aK[1, :, t + 1] = a1[:, t + 1]
        for j in 2:nk
            aK[j, :, t + j] = T * aK[j - 1, :, t + j - 1]
        end
        if filter_covariance && !diffuse
            Pf = P
            for j in 1:nk
                j > 1 && (Pf = T * Pf * transpose(T) + QQt)
                PK[j, :, :, t + j] = Pf
            end
        end
    end
    P1[:, :, smpl + 1] = P

    # backward pass
    r = zeros(mm)
    N = zeros(mm, mm)
    for t in smpl:-1:(d + 1)
        for (i, o) in Iterators.reverse(collect(zip(data_pattern[t], updates[t])))
            (state_uncertainty && o.Fstar > kalman_tol) || continue
            L = I - o.Kstar * transpose(Z[i, :]) / o.Fstar
            N = Z[i, :] / o.Fstar * transpose(Z[i, :]) + transpose(L) * N * L
        end
        r = backward(r, t)
        alphahat[:, t] = a1[:, t] + P1[:, :, t] * r
        etahat[:, t] = QRt(t) * r
        r = transpose(T) * r
        if state_uncertainty
            Pt = full_P(P1[:, :, t], t)
            V[:, :, t] = Pt - Pt * padded(N) * Pt
            N = transpose(T) * N * T
        end
    end
    if d == 0
        alphahat0 = a_initial + Pstar1 * r
    else
        # Koopman and Durbin (2000), eq. (25) to (27); DK (2012), eq. 5.29 and 5.30
        r0, r1 = r, zeros(mm)
        N0, N1, N2 = N, zeros(mm, mm), zeros(mm, mm)
        for t in d:-1:1
            for (i, o) in Iterators.reverse(collect(zip(data_pattern[t], updates[t])))
                z = Z[i, :]
                if o.Finf > diffuse_kalman_tol
                    Linf = I - o.Kinf * transpose(z) / o.Finf
                    L0 = (o.Kinf * (o.Fstar / o.Finf) - o.Kstar) * transpose(z) / o.Finf
                    r1 = z * (o.v / o.Finf) + transpose(L0) * r0 + transpose(Linf) * r1
                    r0 = transpose(Linf) * r0
                    if state_uncertainty
                        N2 = -z / o.Finf^2 * transpose(z) * o.Fstar + transpose(Linf) * N2 * Linf + transpose(Linf) * N1 * L0 +
                             transpose(L0) * transpose(N1) * Linf + transpose(L0) * N0 * L0
                        N1 = z / o.Finf * transpose(z) + transpose(Linf) * N1 * Linf + transpose(L0) * N0 * Linf
                        N0 = transpose(Linf) * N0 * Linf
                    end
                elseif o.Fstar > kalman_tol
                    L = I - o.Kstar * transpose(z) / o.Fstar
                    r0 = z * (o.v / o.Fstar) + transpose(L) * r0
                    if state_uncertainty
                        N0 = z / o.Fstar * transpose(z) + transpose(L) * N0 * L
                        N1 = N1 * L
                    end
                end
            end
            alphahat[:, t] = a1[:, t] + P1[:, :, t] * r0 + Pinf_1[:, :, t] * r1
            etahat[:, t] = QRt(t) * r0
            if state_uncertainty
                Ps = full_P(P1[:, :, t], t)
                Pi = padded(Pinf_1[:, :, t])
                PNP = Pi * padded(N1) * Ps
                V[:, :, t] = Ps - Ps * padded(N0) * Ps - transpose(PNP) - PNP - Pi * padded(N2) * Pi
                N0, N1, N2 = transpose(T) * N0 * T, transpose(T) * N1 * T, transpose(T) * N2 * T
            end
            r0, r1 = transpose(T) * r0, transpose(T) * r1
        end
        alphahat0 = a_initial + Pstar1 * r0 + Pinf1 * r1
    end
    decomp = nothing
    if decomposition
        decomp = zeros(nk, mm, rr, smpl + nk)
        ZRQinv = inv(Z * QQ(smpl + 1) * transpose(Z))
        for t in max(d, 1):smpl
            eta = QRt(t) * backward(zeros(mm), t)
            B = P1[:, :, t] * transpose(Z) * ZRQinv * Z * R
            for h in 1:nk
                decomp[h, :, :, t + h] = B .* transpose(eta)
                B = T * B
            end
        end
    end
    epsilonhat = coalesce.(Y, NaN) - Z * alphahat
    return (a1 = a1, att = a, alphahat = alphahat, etahat = etahat, epsilonhat = epsilonhat, aK = aK, P1 = P1, V = V,
            alphahat0 = alphahat0, d = d, PK = PK, decomp = decomp, aalphahat = aalphahat, eetahat = eetahat,
            aalphahat0 = aalphahat0)
end

# the univariate smoother of run_univariate_smoother: KalmanFilterTools' with one covariance matrix of the shocks
univariate_smoother(Y, Z, H1, T, R, Q::AbstractMatrix, args...; kwargs...) =
    univariate_kalman_smoother(Y, Z, H1, T, R, Q, args...; kwargs...)
univariate_smoother(Y, Z, H1, T, R, Q::Array{Float64, 3}, args...; kwargs...) =
    heteroskedastic_univariate_smoother(Y, Z, H1, T, R, Q, args...; kwargs...)
