# The MCMC convergence diagnostics of the estimation command.
#
# Ported from MATLAB Dynare 7.2 (Copyright © 2005-2025 Dynare Team, GPL-3 or later):
# matlab/convergence_diagnostics/mcmc_diagnostics.m, mcmc_diagnostics_core.m, mcmc_ifac.m,
# geweke_moments.m, geweke_chi2_test.m, raftery_lewis.m, and the call in
# matlab/estimation/dynare_estimation_1.m (lines 475-479). Behavioural port: the numbers are
# MATLAB's, including those of known bugs of Dynare's code (pydynare's DYNARE_BUGS.md #65, #66, #72),
# see the docstrings.

"""
    GewekeDiagnostics

Geweke (1992) diagnostics of each chain (MATLAB: `oo_.convergence.geweke(b).<parameter>`), parameters
in MATLAB's order. As MATLAB, the posterior mean, standard deviation and numerical standard errors
are those of the whole chain (the burn-in included, the last `mod(draws, 100)` draws left out of the
NSE); the test compares the means of draws `first_obs_begin_sample:last_obs_begin_sample` and
`first_obs_end_sample:number_of_draws`.
- `posterior_mean`, `posterior_std`, `nse_iid`, `rne_iid`: npar × nblck;
- `nse_taper`, `rne_taper`: npar × taper steps × nblck (`nse_taper_<k>`, `rne_taper_<k>`);
- `pooled_mean`, `pooled_nse`, `prob_chi2_test`: npar × (1 + taper steps) × nblck (no taper, then each
  taper step).
`interval` is the `geweke_interval` used (MATLAB replaces an invalid one by `[0.2, 0.5]`).
"""
struct GewekeDiagnostics
    taper_steps::Vector{Int}
    interval::Vector{Float64}
    first_obs_begin_sample::Int
    last_obs_begin_sample::Int
    first_obs_end_sample::Int
    number_of_draws::Int
    posterior_mean::Matrix{Float64}
    posterior_std::Matrix{Float64}
    nse_iid::Matrix{Float64}
    rne_iid::Matrix{Float64}
    nse_taper::Array{Float64,3}
    rne_taper::Array{Float64,3}
    pooled_mean::Array{Float64,3}
    pooled_nse::Array{Float64,3}
    prob_chi2_test::Array{Float64,3}
end

"""
    RafteryLewisDiagnostics

Raftery and Lewis (1992) diagnostics of each chain (MATLAB: `oo_.convergence.raftery_lewis(b)`), for
quantile `q`, precision `r` and probability `s` (`raftery_lewis_qrs`, MATLAB replaces an invalid one
by `[0.025, 0.005, 0.95]`). `M_burn`, `N_prec`, `k_thin`, `k_ind`, `I_stat`, `N_total`: npar × nblck,
parameters in MATLAB's order; `N_min` as MATLAB's scalar. As MATLAB (DYNARE_BUGS.md #65), each
chain's diagnostics use the draws of its last MATLAB file only (rows from
`(files - 1) * max_nruns + 1` on; the whole chain when it fits in one file, the usual case).
"""
struct RafteryLewisDiagnostics
    q::Float64
    r::Float64
    s::Float64
    M_burn::Matrix{Float64}
    N_prec::Matrix{Float64}
    k_thin::Matrix{Float64}
    k_ind::Matrix{Float64}
    I_stat::Matrix{Float64}
    N_total::Matrix{Float64}
    N_min::Float64
end

"""
    BrooksGelmanDiagnostics

Brooks and Gelman (1998) diagnostics (the curves of MATLAB's `<model>_udiag<k>` and `<model>_mdiag`
figures; MATLAB stores them nowhere). At each of the `iterations` (MATLAB's `xx`:
`1000:ceil((draws-1000)/100):draws`), on the draws `ceil(mh_drop*iter):iter` of every chain, the
columns are: 1 the length of the 80% interval of the pooled draws, 2 the mean over the chains of
the length of each chain's interval, 3 the variance of the pooled draws, 4 the mean of the
variances of the chains, 5 and 6 the same for the third absolute moment. `univariate`:
iterations × 6 × npar (parameters in MATLAB's order); `multivariate`: iterations × 6, on the log
posterior kernel.
"""
struct BrooksGelmanDiagnostics
    iterations::Vector{Int}
    univariate::Array{Float64,3}
    multivariate::Matrix{Float64}
end

"""
    MCMCDiagnosticsResults

The MCMC convergence diagnostics of the last `estimation` command
(matlab/convergence_diagnostics/mcmc_diagnostics.m, Dynare 7.2), parameters in MATLAB's order
(`names`, MATLAB's get_the_name.m: `SE_<shock>`, `SE_EOBS_<variable>`, `CC_<shock>_<shock>`, ...;
`order[i]` is the index of parameter `i` among Dynare.jl's estimated parameters):
- `inefficiency_factors`: nblck × npar, on the kept draws (MATLAB:
  `record.InefficiencyFactorsPerBlock` of the mh history file);
- `geweke` ([`GewekeDiagnostics`](@ref)), `raftery_lewis` ([`RafteryLewisDiagnostics`](@ref),
  with `raftery_lewis_diagnostics`), `brooks_gelman` ([`BrooksGelmanDiagnostics`](@ref), with more
  than one chain): `nothing` when not computed (MATLAB computes them only with more than 2000 draws
  per chain).
"""
struct MCMCDiagnosticsResults
    names::Vector{String}
    order::Vector{Int}
    inefficiency_factors::Matrix{Float64}
    geweke::Union{Nothing,GewekeDiagnostics}
    raftery_lewis::Union{Nothing,RafteryLewisDiagnostics}
    brooks_gelman::Union{Nothing,BrooksGelmanDiagnostics}
end

"""
    mcmc_diagnostics_results(context = context)

The MCMC convergence diagnostics of the last `estimation` command ([`MCMCDiagnosticsResults`](@ref)),
`nothing` if there are none (no MCMC, or `nodiagnostic`).
"""
mcmc_diagnostics_results(context::Context = context) = context.results.model_results[1].estimation.convergence

# MATLAB's round (halves away from zero)
matlab_round(x::Real) = round(Int, x, RoundNearestTiesAway)
# MATLAB's max of two numbers, which ignores a NaN
matlab_nanmax(a, b) = isnan(a) ? b : isnan(b) ? a : max(a, b)

"""
    mcmc_ifac(X, Nc)

Inefficiency factor of the draws `X` with `Nc` lags (matlab/convergence_diagnostics/mcmc_ifac.m,
Dynare 7.2): `1 + 2 Σ w_i ρ_{i-1}`, `ρ` the autocorrelations of lags 0 to `Nc` (`Nc` first reduced
to `floor(min(Nc, length(X)/2))`, then to an even number) and `w` the Parzen weights as MATLAB
computes them: at `i/Nc` for lag `i - 1` (shifted by one lag, the last weight negative;
DYNARE_BUGS.md #66). With fewer than 4 draws `Nc = 0` and the result is `-Inf` (#72).
"""
function mcmc_ifac(X::AbstractVector{<:Real}, Nc::Real)
    Nc = floor(Int, min(Nc, length(X) / 2))
    isodd(Nc) && (Nc -= 1)
    acf = mcmc_autocorr(X, Nc)
    parzen = zeros(Nc + 1)
    h = Nc ÷ 2
    for i in 1:(h + 1)
        parzen[i] = 1 - 6 * (i / Nc)^2 + 6 * (i / Nc)^3
    end
    for i in (h + 1):(Nc + 1)
        parzen[i] = 2 * (1 - (i / Nc))^3
    end
    s = 0.0
    for i in eachindex(parzen)
        s += parzen[i] * acf[i]
    end
    return 1 + 2 * s
end

# dyn_autocorr of mcmc_ifac.m: autocorrelations of lags 0 to ar, with the variance of the whole
# series (normalised by n)
function mcmc_autocorr(y::AbstractVector{<:Real}, ar::Integer)
    n = length(y)
    acf = fill(NaN, ar + 1)
    acf[1] = 1.0
    m = sum(y) / n
    sd = sqrt(sum(abs2, y .- m) / n)
    c = y .- m
    for i in 1:ar
        acf[i + 1] = dot(view(c, (i + 1):n), view(c, 1:(n - i))) / (n * sd^2)
    end
    return acf
end

"""
    geweke_moments(draws, taper_steps) -> Vector{Float64}

matlab/convergence_diagnostics/geweke_moments.m (Dynare 7.2): `[mean, std, nse_iid, rne_iid,
nse_taper_k, rne_taper_k, ...]` of `draws` from 100 groups of `floor(length/100)` draws. Where
rounding makes a variance negative (a chain that doesn't move), MATLAB's values are complex; here
the standard deviation or NSE is NaN.
"""
function geweke_moments(draws::AbstractVector{<:Real}, taper_steps::AbstractVector{<:Integer})
    ndraw = length(draws)
    n_groups = 100
    v = zeros(4 + 2 * length(taper_steps))
    ns = ndraw ÷ n_groups
    n_used = ns * n_groups
    window_means = zeros(n_groups)
    window_unc = zeros(n_groups)
    for ig in 1:n_groups
        w = view(draws, ((ig - 1) * ns + 1):(ig * ns))
        window_means[ig] = sum(w) / ns
        window_unc[ig] = sum(abs2, w) / ns
    end
    total_mean = sum(window_means) / n_groups
    total_variance = sum(window_unc) / n_groups - total_mean^2
    v[1] = total_mean
    v[2] = geweke_sqrt(total_variance)
    u = view(draws, 1:n_used)
    mu = sum(u) / n_used
    nse = sqrt(sum(abs2, u .- mu) / n_used) / sqrt(n_used)
    v[3] = nse
    v[4] = total_variance / (n_used * nse^2)
    centered = window_means .- total_mean
    autocov = zeros(n_groups)
    for lag in 0:(n_groups - 1)
        autocov[lag + 1] = dot(view(centered, (lag + 1):n_groups), view(centered, 1:(n_groups - lag))) / n_groups
    end
    for (ti, taper) in enumerate(taper_steps)
        1 <= taper <= n_groups ||
            error("Geweke diagnostics: the taper steps must be integers from 1 to $n_groups (taper_steps contains $taper)")
        s = 0.0
        for lag in 1:(taper - 1)
            s += 2 * (1 - lag / taper) * autocov[1 + lag]
        end
        nse_taper = geweke_sqrt((autocov[1] + s) / n_groups)
        v[4 + 2ti - 1] = nse_taper
        v[4 + 2ti] = total_variance / (n_used * nse_taper^2)
    end
    return v
end

# the square root of a variance that rounding can make slightly negative (a chain that doesn't move):
# MATLAB returns a complex number there, Dynare.jl NaN
geweke_sqrt(x::Real) = x < 0 ? NaN : sqrt(x)

"""
    geweke_chi2_test(results1, results2, ntaper) -> (pooled_mean, pooled_nse, prob_chi2_test)

matlab/convergence_diagnostics/geweke_chi2_test.m (Dynare 7.2): the χ²(1) test of equal means of
two samples (outputs of [`geweke_moments`](@ref)), with the iid NSE and each tapered one.
"""
function geweke_chi2_test(r1::AbstractVector, r2::AbstractVector, ntaper::Integer)
    pooled_mean = zeros(ntaper + 1)
    pooled_nse = zeros(ntaper + 1)
    p = zeros(ntaper + 1)
    for k in 1:(ntaper + 1)
        nse1 = r1[3 + (k - 1) * 2]
        nse2 = r2[3 + (k - 1) * 2]
        m1, m2 = r1[1], r2[1]
        sum_of_weights = 1 / nse1^2 + 1 / nse2^2
        pooled_mean[k] = (m1 / nse1^2 + m2 / nse2^2) / sum_of_weights
        pooled_nse[k] = 1 / sqrt(sum_of_weights)
        test_stat = (m1 - m2)^2 / (nse1^2 + nse2^2)
        p[k] = isnan(test_stat) ? NaN : 1 - chisqcdf(1, test_stat)
    end
    return pooled_mean, pooled_nse, p
end

# MATLAB R2026a's quantile (prctile's default 'exact' method): the sorted values sit at
# probabilities (i - 0.5)/n, linear interpolation in between, the extreme values outside; a value
# hit exactly, or between two equal values, is copied (raftery_lewis.m compares the draws with it)
function matlab_prctile_quantile(x::AbstractVector{<:Real}, q::Real)
    s = sort(x)
    n = length(s)
    r = ((100 * q) / 100) * n + 0.5
    k = floor(Int, r)
    f = r - k
    kp1 = min(k + 1, n)
    k = max(k, 1)
    k = min(k, n)
    (f == 0 || s[k] == s[kp1]) && return Float64(s[k])
    return f * s[kp1] + (1 - f) * s[k]
end

# raftery_lewis.m's first_vs_second_order_MC_test: the BIC of the second-order against the
# first-order Markov chain. MATLAB takes log(n_obs - 2) of a chain of one draw as complex and
# compares its real part with zero: log(abs(.)) gives that real part.
function rl_first_vs_second_order(d::AbstractVector{Bool})
    n_obs = length(d)
    tran = zeros(Int, 2, 2, 2)
    for t in 3:n_obs
        tran[d[t-2]+1, d[t-1]+1, d[t]+1] += 1
    end
    g2 = 0.0
    for i1 in 1:2, i2 in 1:2, i3 in 1:2
        if tran[i1, i2, i3] != 0
            fitted = (tran[i1, i2, 1] + tran[i1, i2, 2]) * (tran[1, i2, i3] + tran[2, i2, i3]) /
                     (tran[1, i2, 1] + tran[1, i2, 2] + tran[2, i2, 1] + tran[2, i2, 2])
            focus = tran[i1, i2, i3]
            g2 += log(focus / fitted) * focus
        end
    end
    g2 *= 2
    return g2 - log(abs(n_obs - 2)) * 2
end

# raftery_lewis.m's independence_chain_test: the BIC of the first-order Markov chain against
# independence
function rl_independence(d::AbstractVector{Bool})
    n_obs = length(d)
    trans = zeros(Int, 2, 2)
    for i in 2:n_obs
        trans[d[i-1]+1, d[i]+1] += 1
    end
    dcm1 = n_obs - 1
    g2 = 0.0
    for i1 in 1:2, i2 in 1:2
        if trans[i1, i2] != 0
            fitted = ((trans[i1, 1] + trans[i1, 2]) * (trans[1, i2] + trans[2, i2])) / dcm1
            focus = trans[i1, i2]
            g2 += log(focus / fitted) * focus
        end
    end
    g2 *= 2
    return g2 - log(dcm1)
end

"""
    raftery_lewis(runs, q, r, s) -> NamedTuple

matlab/convergence_diagnostics/raftery_lewis.m (Dynare 7.2): for each column of `runs`, the
burn-in `M_burn`, the draws `N_prec`, the thinning `k_thin` and `k_ind`, the dependence factor
`I_stat` and `N_total` needed to estimate the quantile `q` with precision `r` and probability `s`;
`N_min`. The quantile is MATLAB's (prctile's default method). Where MATLAB's search for `k_ind`
never ends (a thinned chain of one draw), an error is raised.
"""
function raftery_lewis(runs::AbstractMatrix{<:Real}, q::Real, r::Real, s::Real)
    n_runs, n_vars = size(runs)
    M_burn = fill(NaN, n_vars)
    N_prec = fill(NaN, n_vars)
    k_thin = fill(NaN, n_vars)
    k_ind = fill(NaN, n_vars)
    I_stat = fill(NaN, n_vars)
    N_total = fill(NaN, n_vars)
    Phi = norminvcdf((s + 1) / 2)
    N_min = trunc(Phi^2 * (1 - q) * q / r^2 + 1)
    epss = 0.001
    for nv in 1:n_vars
        (q > 0 && q < 1) || error("Quantile must be between 0 and 1")
        x = view(runs, :, nv)
        qv = matlab_prctile_quantile(x, q)
        work = x .<= qv
        k = 1
        bic = 1.0
        thinned = work
        while bic > 0
            thinned = work[1:k:n_runs]
            bic = rl_first_vs_second_order(thinned)
            k += 1
        end
        k -= 1
        tm = zeros(2, 2)
        for i in 2:length(thinned)
            tm[thinned[i-1]+1, thinned[i]+1] += 1
        end
        alpha = tm[1, 2] / (tm[1, 1] + tm[1, 2])
        beta = tm[2, 1] / (tm[2, 1] + tm[2, 2])
        kmind = k
        bic = rl_independence(thinned)
        while bic > 0
            thinned = work[1:kmind:n_runs]
            length(thinned) <= 1 &&
                error("raftery_lewis: the thinned chain of parameter $nv has a single draw (MATLAB Dynare's search never ends there)")
            bic = rl_independence(thinned)
            kmind += 1
        end
        m_star = log((alpha + beta) * epss / matlab_nanmax(alpha, beta)) / log(abs(1 - alpha - beta))
        M_burn[nv] = trunc((m_star + 1) * k)
        n_star = (2 - (alpha + beta)) * alpha * beta * (Phi^2) / ((alpha + beta)^3 * r^2)
        N_prec[nv] = trunc(n_star + 1) * k
        I_stat[nv] = (M_burn[nv] + N_prec[nv]) / N_min
        k_ind[nv] = matlab_nanmax(trunc(I_stat[nv] + 1), Float64(kmind))
        k_thin[nv] = k
        N_total[nv] = M_burn[nv] + N_prec[nv]
    end
    return (M_burn = M_burn, N_prec = N_prec, k_thin = k_thin, k_ind = k_ind, I_stat = I_stat,
            N_total = N_total, N_min = N_min)
end

"""
    brooks_gelman(values, mh_drop, iterations) -> Matrix{Float64}

The Brooks and Gelman (1998) statistics of `values` (draws × chains: one parameter, or the log
posterior kernel) at each of `iterations` (matlab/convergence_diagnostics/mcmc_diagnostics_core.m
and the multivariate part of mcmc_diagnostics.m, Dynare 7.2); see
[`BrooksGelmanDiagnostics`](@ref). As MATLAB, the draws are sorted by value (stable sort) and the
interval bounds are order statistics of the draws `ceil(mh_drop*iter):iter`; with `mh_drop = 0`
MATLAB counts `iter + 1` draws per chain where there are `iter`, as here.
"""
function brooks_gelman(values::AbstractMatrix{<:Real}, mh_drop::Real, iterations::AbstractVector{<:Integer})
    N, nblck = size(values)
    ALPHA = 0.2
    v = vec(values)                       # chain 1 first, as MATLAB's tmp
    p = sortperm(v; alg = MergeSort)
    sv = v[p]
    chain = (p .- 1) .÷ N .+ 1
    time = (p .- 1) .% N .+ 1
    out = zeros(length(iterations), 6)
    temp = Float64[]
    tchain = Int[]
    pmet = Float64[]
    for (l, iter) in enumerate(iterations)
        linea = ceil(Int, mh_drop * iter)
        n = iter - linea + 1
        cinf = max(1, matlab_round(n * ALPHA / 2))
        csup = matlab_round(n * (1 - ALPHA / 2))
        CINF = max(1, matlab_round(nblck * n * ALPHA / 2))
        CSUP = matlab_round(nblck * n * (1 - ALPHA / 2))
        empty!(temp)
        empty!(tchain)
        for k in eachindex(sv)
            if linea <= time[k] <= iter
                push!(temp, sv[k])
                push!(tchain, chain[k])
            end
        end
        out[l, 1] = temp[CSUP] - temp[CINF]
        pooled_mean = sum(temp) / length(temp)
        out[l, 3] = sum(x -> (x - pooled_mean)^2, temp) / (nblck * n - 1)
        out[l, 5] = sum(x -> abs(x - pooled_mean)^3, temp) / (nblck * n - 1)
        for i in 1:nblck
            empty!(pmet)
            for k in eachindex(temp)
                tchain[k] == i && push!(pmet, temp[k])
            end
            out[l, 2] += pmet[csup] - pmet[cinf]
            within_mean = sum(pmet) / length(pmet)
            out[l, 4] += sum(x -> (x - within_mean)^2, pmet) / (n - 1)
            out[l, 6] += sum(x -> abs(x - within_mean)^3, pmet) / (n - 1)
        end
    end
    out[:, [2, 4, 6]] ./= nblck
    return out
end

"""
    mcmc_convergence_diagnostics(draws, logpost; names, mh_drop = 0.5, taper_steps = [4, 8, 15],
                                 geweke_interval = [0.2, 0.5], raftery_lewis = false,
                                 raftery_lewis_qrs = [0.025, 0.005, 0.95], max_nruns = typemax(Int),
                                 order = collect(1:npar), display = true) -> MCMCDiagnosticsResults

The convergence diagnostics MATLAB Dynare 7.2 computes after an MCMC
(matlab/convergence_diagnostics/mcmc_diagnostics.m), from all the draws of every chain: `draws`
(draws × parameters × chains, parameters in MATLAB's order, named `names`) and `logpost` (draws ×
chains). In MATLAB's order:
1. the inefficiency factors of each chain and parameter ([`mcmc_ifac`](@ref)) on the kept draws
   (the first `floor(mh_drop * draws)` dropped), with `min(1000, kept/2)` lags; then, with 2000
   draws per chain or fewer, a warning and nothing else;
2. for each chain, Geweke's diagnostics ([`geweke_moments`](@ref), [`geweke_chi2_test`](@ref)) and,
   with `raftery_lewis`, Raftery and Lewis's ([`raftery_lewis`](@ref)) on the draws of the chain's
   last MATLAB file of at most `max_nruns` draws (MATLAB's `MAX_nruns`; DYNARE_BUGS.md #65);
3. with several chains, Brooks and Gelman's ([`brooks_gelman`](@ref)) for each parameter and for
   the log posterior kernel.
Invalid `geweke_interval` and `raftery_lewis_qrs` are replaced by the defaults with MATLAB's
message. Parameters are processed in parallel on Julia's threads (the results don't depend on
their number). With `slice` (the slice sampler) steps 2 and 3 run whatever the number of draws. `display` prints MATLAB's messages and `tables` its tables (dyntable.m prints none with
`noprint`, which persists from the commands before).
"""
function mcmc_convergence_diagnostics(draws::AbstractArray{<:Real,3}, logpost::AbstractMatrix{<:Real};
                                      names::AbstractVector{<:AbstractString},
                                      mh_drop::Real = 0.5, taper_steps::AbstractVector{<:Integer} = [4, 8, 15],
                                      geweke_interval::AbstractVector{<:Real} = [0.2, 0.5],
                                      raftery_lewis::Bool = false,
                                      raftery_lewis_qrs::AbstractVector{<:Real} = [0.025, 0.005, 0.95],
                                      max_nruns::Integer = typemax(Int), order::AbstractVector{<:Integer} = collect(1:size(draws, 2)),
                                      display::Bool = true, tables::Bool = display, slice::Bool = false)
    T, npar, nblck = size(draws)
    length(names) == npar || error("mcmc_convergence_diagnostics: $npar parameters, $(length(names)) names")
    size(logpost) == (T, nblck) || error("mcmc_convergence_diagnostics: the log posterior has size $(size(logpost)), the draws $(size(draws))")
    names = String.(names)
    taper_steps = collect(Int, taper_steps)
    # inefficiency factors (kept draws: CutSample.m, GetAllPosteriorDraws.m)
    first_kept = max(1, floor(Int, mh_drop * T) + 1)
    kept = T - floor(Int, mh_drop * T)
    Nc = min(1000, kept / 2)
    ifac = fill(NaN, nblck, npar)
    Threads.@threads for j in 1:npar
        for b in 1:nblck
            ifac[b, j] = mcmc_ifac(view(draws, first_kept:T, j, b), Nc)
        end
    end
    if tables
        table = Matrix{Any}(undef, npar + 1, nblck + 1)
        table[1, :] = vcat("Parameter", ["Block $b" for b in 1:nblck])
        for j in 1:npar
            table[j+1, :] = vcat(names[j], ifac[:, j])
        end
        dynare_table(table, "MCMC Inefficiency factors per block"; fmt = "%12.3f")
    end
    if T <= 2000 && !slice
        @warn "MCMC convergence diagnostics are not computed because the total number of iterations is not bigger than 2000!"
        return MCMCDiagnosticsResults(names, collect(Int, order), ifac, nothing, nothing, nothing)
    end

    # Geweke (and Raftery-Lewis), chain by chain
    interval = collect(Float64, geweke_interval)
    if any(<(0), interval) || any(>(1), interval) || length(interval) != 2 || interval[2] - interval[1] < 0
        display && println("\nCONVERGENCE DIAGNOSTICS: Invalid option for geweke_interval. Using the default of [0.2 0.5].")
        interval = [0.2, 0.5]
    end
    first_obs_begin_sample = max(1, ceil(Int, mh_drop * T))
    last_obs_begin_sample = first_obs_begin_sample + matlab_round(interval[1] * T * (1 - mh_drop))
    first_obs_end_sample = first_obs_begin_sample + matlab_round(interval[2] * T * (1 - mh_drop))
    nt = length(taper_steps)
    g_moments = zeros(npar, 4 + 2nt, nblck)
    g_pooled_mean = zeros(npar, nt + 1, nblck)
    g_pooled_nse = zeros(npar, nt + 1, nblck)
    g_p = zeros(npar, nt + 1, nblck)
    Threads.@threads for j in 1:npar
        for b in 1:nblck
            x = view(draws, :, j, b)
            g_moments[j, :, b] = geweke_moments(x, taper_steps)
            r1 = geweke_moments(view(x, first_obs_begin_sample:last_obs_begin_sample), taper_steps)
            r2 = geweke_moments(view(x, first_obs_end_sample:T), taper_steps)
            pm, pn, p = geweke_chi2_test(r1, r2, nt)
            g_pooled_mean[j, :, b] = pm
            g_pooled_nse[j, :, b] = pn
            g_p[j, :, b] = p
        end
    end
    geweke = GewekeDiagnostics(taper_steps, interval, first_obs_begin_sample, last_obs_begin_sample,
                               first_obs_end_sample, T, g_moments[:, 1, :], g_moments[:, 2, :],
                               g_moments[:, 3, :], g_moments[:, 4, :], g_moments[:, 5:2:end, :],
                               g_moments[:, 6:2:end, :], g_pooled_mean, g_pooled_nse, g_p)
    rl = nothing
    if raftery_lewis
        qrs = collect(Float64, raftery_lewis_qrs)
        if any(<(0), qrs) || any(>(1), qrs) || length(qrs) != 3 || qrs[1] - qrs[2] <= 0
            display && println("\nInvalid option for raftery_lewis_qrs. Using the default of [0.025 0.005 0.95].")
            qrs = [0.025, 0.005, 0.95]
        end
        # the rows of the last MATLAB file of each chain (MATLAB passes x2, the last file loaded)
        first_row = (cld(T, max_nruns) - 1) * max_nruns + 1
        fields = [zeros(npar, nblck) for _ in 1:6]
        N_min = NaN
        for b in 1:nblck
            res = Dynare.raftery_lewis(view(draws, first_row:T, :, b), qrs...)
            for (f, v) in zip(fields, (res.M_burn, res.N_prec, res.k_thin, res.k_ind, res.I_stat, res.N_total))
                f[:, b] = v
            end
            N_min = res.N_min
        end
        rl = RafteryLewisDiagnostics(qrs..., fields..., N_min)
    end
    if tables
        for b in 1:nblck
            title = "Convergence diagnostics results for chain $b. Geweke (1992) Convergence Tests, based on means " *
                    "of draws $first_obs_begin_sample to $last_obs_begin_sample vs $first_obs_end_sample to $T for " *
                    "chain $b. p-values are for Chi2-test for equality of means."
            table = Matrix{Any}(undef, npar + 1, 4 + nt)
            table[1, :] = vcat("Parameter", "Post. Mean", "Post. Std", "p-val No Taper",
                               ["p-val $(t)% Taper" for t in taper_steps])
            for j in 1:npar
                table[j+1, :] = vcat(names[j], geweke.posterior_mean[j, b], geweke.posterior_std[j, b], g_p[j, :, b])
            end
            dynare_table(table, title; fmt = "%12.3f")
            if rl !== nothing
                title = @sprintf("Raftery/Lewis (1992) Convergence Diagnostics, based on quantile q=%4.3f with precision r=%4.3f with probability s=%4.3f for chain %u.",
                                 rl.q, rl.r, rl.s, b)
                data = hcat(rl.M_burn[:, b], rl.N_prec[:, b], rl.N_total[:, b], rl.k_thin[:, b])
                data = vcat(data, [reduce(matlab_nanmax, data[:, c]) for c in 1:4]')
                table = Matrix{Any}(undef, npar + 2, 5)
                table[1, :] = ["Variables", "M (burn-in)", "N (req. draws)", "N+M (total draws)", "k (thinning)"]
                for j in 1:(npar + 1)
                    table[j+1, :] = vcat(j <= npar ? names[j] : "Maximum", data[j, :])
                end
                dynare_table(table, title; fmt = "%10.0f")
            end
        end
    end
    nblck == 1 && return MCMCDiagnosticsResults(names, collect(Int, order), ifac, geweke, rl, nothing)

    # Brooks and Gelman (origin 1000, at most about 100 iterations; the slice sampler with fewer than 2000 draws: every iteration)
    origin, stepsize = slice && T < 2000 ? (1, 1) : (1000, cld(T - 1000, 100))
    iterations = collect(origin:stepsize:T)
    display && println("Univariate convergence diagnostic, Brooks and Gelman (1998):")
    udiag = zeros(length(iterations), 6, npar)
    Threads.@threads for j in 1:npar
        udiag[:, :, j] = brooks_gelman(view(draws, :, j, :), mh_drop, iterations)
    end
    mdiag = brooks_gelman(logpost, mh_drop, iterations)
    return MCMCDiagnosticsResults(names, collect(Int, order), ifac, geweke, rl,
                                  BrooksGelmanDiagnostics(iterations, udiag, mdiag))
end

"""
    plot_mcmc_diagnostics(d::MCMCDiagnosticsResults, path, fname; plotrows = 3, formats = ["eps"],
                          display = GRAPH_DISPLAY[]) -> Vector{String}

The Brooks and Gelman figures of matlab/convergence_diagnostics/mcmc_diagnostics.m (Dynare 7.2):
`<path>/<fname>_udiag<k>` (`plotrows` parameters per figure, one row per parameter: the interval,
second and third moment criteria, pooled in blue and within chains in red; the last figure with the
remaining parameters, one parameter as one column of three panels) and `<path>/<fname>_mdiag` (the
same on the log posterior kernel). Saved in each format of `formats` (MATLAB's `graph_format`; eps
and fig are saved as png, `none` saves nothing). Returns the files written.
"""
function plot_mcmc_diagnostics(d::MCMCDiagnosticsResults, path::AbstractString, fname::AbstractString;
                               plotrows::Integer = 3, formats = ["eps"], display::Bool = GRAPH_DISPLAY[])
    bg = d.brooks_gelman
    bg === nothing && return String[]
    exts = unique([f in ("eps", "fig") ? "png" : f for f in formats if f != "none"])
    mkpath(path)
    files = String[]
    xx = bg.iterations
    crit = (" (Interval)", " (m2)", " (m3)")
    panel(x, pooled, within, title) =
        Plots.plot(x, [pooled within]; color = [:blue :red], legend = false, title = title,
                   xlims = (first(x), last(x)), titlefontsize = 8, tickfontsize = 6)
    function save(pl, name)
        display && graph_display(pl)
        for ext in exts
            file = joinpath(path, "$(name).$(ext)")
            Plots.savefig(pl, file)
            push!(files, file)
        end
    end
    npar = length(d.names)
    pages = npar ÷ plotrows
    k = 0
    for i in 1:(pages + (npar % plotrows > 0 ? 1 : 0))
        nrow = min(plotrows, npar - k)
        panels = Any[]
        for _ in 1:nrow
            k += 1
            for c in 1:3
                push!(panels, panel(xx, bg.univariate[:, 2c-1, k], bg.univariate[:, 2c, k], d.names[k] * crit[c]))
            end
        end
        if i > pages && nrow == 1
            layout = (3, 1)
        else
            layout = (i > pages ? plotrows : nrow, 3)
            while length(panels) < layout[1] * 3
                push!(panels, Plots.plot(showaxis = false, ticks = false, grid = false))
            end
        end
        pl = Plots.plot(panels...; layout = layout, size = (900, 900),
                        plot_title = "MCMC univariate convergence diagnostic (Brooks and Gelman, 1998)",
                        plot_titlefontsize = 10)
        save(pl, "$(fname)_udiag$(i)")
    end
    panels = [panel(xx, bg.multivariate[:, 2c-1], bg.multivariate[:, 2c], ("Interval", "m2", "m3")[c]) for c in 1:3]
    pl = Plots.plot(panels...; layout = (3, 1), size = (900, 900), plot_title = "Multivariate convergence diagnostic",
                    plot_titlefontsize = 10)
    save(pl, "$(fname)_mdiag")
    return files
end

"""
    estimation_mcmc_diagnostics!(context, options::EstimationOptions)

The convergence diagnostics after the MCMC of the `estimation` command (dynare_estimation_1.m,
lines 475-479, Dynare 7.2: unless `nodiagnostic`, after `mh_replic > 0` or `load_mh_file`), on all
the draws of every chain (`results.estimation.mh_chains`, in MATLAB's order of the parameters):
[`mcmc_convergence_diagnostics`](@ref), stored in `results.estimation.convergence`
([`mcmc_diagnostics_results`](@ref)), and the Brooks and Gelman figures in `<model>/graphs`
([`plot_mcmc_diagnostics`](@ref)). As MATLAB, the figures are drawn whatever `nograph`
(DYNARE_BUGS.md #1000).
"""
function estimation_mcmc_diagnostics!(context::Context, options)
    results = context.results.model_results[1].estimation
    chains = results.mh_chains
    chains === nothing && return nothing
    ep = context.work.estimated_parameters
    perm = matlab_parameter_order(ep)
    names = [check_prior_bounds_name(ep.parametertype[k], ep.name[k]) for k in perm]
    npar = length(perm)
    d = mcmc_convergence_diagnostics(chains.draws[:, perm, :], chains.logpost; names = names,
                                     mh_drop = options.mcmc_drop, taper_steps = options.taper_steps,
                                     geweke_interval = options.geweke_interval,
                                     raftery_lewis = options.raftery_lewis_diagnostics,
                                     raftery_lewis_qrs = options.raftery_lewis_qrs,
                                     max_nruns = mh_max_nruns(npar, MHOptions()), order = perm,
                                     slice = current_posterior_sampler(context) isa SliceOptions,
                                     display = options.display, tables = options.display && !current_noprint(context))
    results.convergence = d
    modfilepath = context.modfileinfo.modfilepath
    plot_mcmc_diagnostics(d, joinpath(modfilepath, "graphs"), basename(modfilepath);
                          plotrows = options.brooks_gelman_plotrows, formats = options.graph_format,
                          display = GRAPH_DISPLAY[] && !options.nodisplay)
    return d
end
