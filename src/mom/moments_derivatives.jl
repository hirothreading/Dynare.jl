# The derivatives of the model's moments of GMM with respect to the estimated parameters: the options analytic_standard_errors and analytic_jacobian of
# method_of_moments, at order 1. Ported from the parts of matlab/+mom/objective_function.m that compute derivatives and matlab/+pruned_SS/pruned_state_space_system.m at order 1
# (Dynare 7.2).

"""
    first_order_moments_derivatives(dr, Σ, dghx, dghu, dΣ, dYss, indy, nlags; qz_criterium, schur_vec_tol, complex_threshold) -> (dE_y, dVar_y, dVar_yi)

The derivatives of [`first_order_moments`](@ref) with respect to parameters, the last dimension: `dE_y[i, k]`, `dVar_y[i, j, k]`, `dVar_yi[i, j, l, k]`, `NaN` for the
nonstationary variables. `dghx`, `dghu` and `dYss` (rows in the order of the decision rule) and `dΣ` are the derivatives of the solution, of the steady state and of the covariance
matrix of the shocks. Ported from matlab/+pruned_SS/pruned_state_space_system.m (Dynare 7.2), `compute_derivs` at order 1.
"""
function first_order_moments_derivatives(dr::StochSimulDecisionRule, Σ::AbstractMatrix{Float64}, dghx::Array{Float64, 3}, dghu::Array{Float64, 3},
                                         dΣ::Array{Float64, 3}, dYss::Matrix{Float64}, indy::Vector{Int}, nlags::Int; qz_criterium::Float64 = 1 + 1e-6,
                                         schur_vec_tol::Float64 = SCHUR_VEC_TOL, complex_threshold::Float64 = 1e-15)
    srows = dr.nstatic .+ (1:dr.nspred)
    A, B = dr.ghx[srows, :], dr.ghu[srows, :]
    ny, n, np = length(indy), size(A, 1), size(dghx, 3)
    ws = n > 0 ? LRE.LyapdWs(n) : nothing
    # the stationary part of the solution of V = A V A' + Q, and the Schur vectors of the unit roots
    function lyapunov(Q)
        n == 0 && return zeros(0, 0), zeros(0, 0)
        X = zeros(n, n)
        nunit = LRE.lyapunov_symm!(X, Matrix(A), Matrix(Q), ws; unit_root_threshold = 2 - qz_criterium, complex_threshold = complex_threshold)
        return (X + X') / 2, Matrix(LRE.unit_root_schur_vectors(ws, nunit))
    end
    V, U = lyapunov(B * Σ * B')
    s = size(U, 2) == 0 ? collect(1:ny) : findall(r -> all(x -> abs(x) < schur_vec_tol, r), eachrow(dr.ghx[indy, :] * U))
    C, D = dr.ghx[indy[s], :], dr.ghu[indy[s], :]
    AV, BΣ, CV, DΣ = A * V, B * Σ, C * V, D * Σ
    x0 = AV * C' + BΣ * D'
    dEy, dVy, dVyi = fill(NaN, ny, np), fill(NaN, ny, ny, np), fill(NaN, ny, ny, nlags, np)
    dEy[s, :] = dYss[indy[s], :]
    for k in 1:np
        dA, dB = dghx[srows, :, k], dghu[srows, :, k]
        dC, dD, dS = dghx[indy[s], :, k], dghu[indy[s], :, k], dΣ[:, :, k]
        a = dA * AV' + dB * BΣ'
        dV = first(lyapunov(a + a' + B * dS * B'))
        b = dC * CV' + dD * DΣ'
        dΓ = b + b' + C * dV * C' + D * dS * D'
        dΓ[abs.(dΓ) .< 1e-12] .= 0
        dVy[s, s, k] = dΓ
        # Var_yi = C x, x = A^(l-1) (A V C' + B Σ D')
        x = x0
        dx = dA * V * C' + A * dV * C' + AV * dC' + dB * DΣ' + B * dS * D' + BΣ * dD'
        for l in 1:nlags
            dVyi[s, s, l, k] = dC * x + C * dx
            dx = dA * x + A * dx
            x = A * x
        end
    end
    return dEy, dVy, dVyi
end

# the derivatives of gmm_model_moments (moments × parameters)
function gmm_model_moments_jacobian(data::MomentsData, Ey, dEy, dVy, dVyi, prefilter::Bool)
    J = zeros(length(data.moments), size(dEy, 2))
    for (r, m) in enumerate(data.moments), k in axes(J, 2)
        i = data.columns[m.endos[1]]
        if length(m.endos) == 1
            J[r, k] = dEy[i, k]
            continue
        end
        j = data.columns[m.endos[2]]
        lag = -m.lags[2]
        v = lag == 0 ? dVy[i, j, k] : dVyi[i, j, lag, k]
        J[r, k] = prefilter ? v : v + dEy[i, k] * Ey[j] + Ey[i] * dEy[j, k]
    end
    return J
end

"""
    moments_jacobian(f, context, data::MomentsData, options::MomOptions; mode = 0, steady_state_start) -> g

`g(x) -> (value, D)`: the objective of GMM `f` ([`moments_objective`](@ref) on `context`) at `x`, a [`MomentsValue`](@ref), and the derivatives `D` of the model's moments with respect to
the estimated parameters (moments × parameters, both in Dynare.jl's order), `NaN` where the objective can't be computed. At order 1. Ported from matlab/+mom/objective_function.m
(Dynare 7.2, `compute_derivs`). `mode`: [`params_derivs`](@ref).

Difference from MATLAB: the derivatives with respect to the standard deviations are those of the covariance matrix that the objective uses, in which a calibrated covariance stays
constant when a correlation is estimated ([`covariance_derivatives`](@ref)); get_perturbation_params_derivs.m holds its correlation constant instead.
"""
function moments_jacobian(f, context::Context, data::MomentsData, options::MomOptions; mode::Integer = 0,
                          steady_state_start::AbstractVector{Float64} = mode_search_steady_state_start(context))
    ep = context.work.estimated_parameters
    types = ep.parametertype
    o = options.solution
    chosen = findall(==(EstParameter), types)
    nlags = maximum(maximum(m.lags) - minimum(m.lags) for m in data.moments)
    obs = [context.symboltable[v].orderintype for v in context.work.observed_variables]
    return function (x::AbstractVector{Float64})
        value = f(x)
        np = length(x)
        value.info1 == 0 || return value, fill(NaN, length(data.moments), np)
        dr = current_decision_rule(context)
        n = size(dr.ghx, 1)
        dghx, dghu, dYss = zeros(n, size(dr.ghx, 2), np), zeros(n, size(dr.ghu, 2), np), zeros(n, np)
        if !isempty(chosen)
            d = params_derivs(context, [Int(ep.index[k]) for k in chosen]; mode = mode, dr = dr, options = o, steady_state_start = steady_state_start)
            dghx[:, :, chosen], dghu[:, :, chosen], dYss[:, chosen] = d.dghx, d.dghu, d.dYss
        end
        dΣ = first(first_covariance_derivatives(context, x))
        for (k, t) in enumerate(types)
            t == EstVarShock && (dΣ[:, :, k] ./= 2 * sqrt(x[k]))
        end
        indy = dr.inv_order_var[obs]
        dEy, dVy, dVyi = first_order_moments_derivatives(dr, context.models[1].Sigma_e, dghx, dghu, dΣ, dYss, indy, nlags;
                                                         qz_criterium = o.LRE_options.generalized_schur.criterium, schur_vec_tol = options.schur_vec_tol,
                                                         complex_threshold = options.lyapunov_complex_threshold)
        return value, gmm_model_moments_jacobian(data, dr.ys[obs], dEy, dVy, dVyi, options.prefilter)
    end
end

"""
    moments_gradient(value, D, x, data, weighting, options, penalty) -> gradient

The gradient of the objective of GMM at `x` from the derivatives `D` of the model's moments: `-2 s D' W d`, `d` the moments of the data less those of the model and `s` the
`weighting_matrix_scaling_factor`, and that of the penalty. Ported from matlab/+mom/objective_function.m (Dynare 7.2, `analytic_jacobian`).
"""
function moments_gradient(value::MomentsValue, D::Matrix{Float64}, x::AbstractVector{Float64}, data::MomentsData, weighting::MomentWeighting, options::MomOptions,
                          penalty::Union{Nothing, MomentsPenalty})
    value.info1 == 0 || return fill(NaN, length(x))
    Sw = weighting.Sw
    g = -2 * options.weighting_matrix_scaling_factor .* (D' * (Sw' * (Sw * (data.data - value.model_moments))))
    penalty === nothing || (g .+= 2 .* (x .- penalty.mean) ./ penalty.std .^ 2)
    return g
end

"""
    moments_derivation_mode(context, options::MomOptions, x0) -> mode

The `analytic_derivation_mode` of `analytic_standard_errors` and `analytic_jacobian`: 0, or -2 (finite differences of the steady state and of the Jacobian of the model) if the
steady state changes parameters, tested at 1.01 times the starting values `x0` (run.m and check_steady_state_changes_parameters.m, Dynare 7.2).

Differences from MATLAB. run.m looks only at the *estimated* parameters: when `steady_state_model` sets another one as a function of them (`chi` in the NKM), it stays in
mode 0, which holds that parameter constant, and the derivatives are not those of the moments. It doesn't look at all with `analytic_jacobian` alone. And where it does switch,
MATLAB stops (`options_mom_` has no `dynatol`).
"""
function moments_derivation_mode(context::Context, options::MomOptions, x0::AbstractVector{Float64})
    options.analytic_standard_errors || options.analytic_jacobian || return 0
    steady_state_changes_parameters(context, x0) || return 0
    println("For the analytic derivatives of the moments, the parameter-Jacobians of the dynamic model and of the steady-state will be computed numerically,\n" *
            "because the steady-state changes parameters. Option 'analytic_derivation_mode' reset to -2.")
    return -2
end
