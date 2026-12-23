# The checks of the covariance matrices of the shocks (`Sigma_e`) and of the measurement errors (MATLAB's
# `M_.H`, Dynare.jl's `work.Sigma_m`): stoch_simul's consistency checks of the calibration, and the
# definiteness checks of the objective of the estimation. Ported from matlab/check_model.m,
# matlab/check_consistency_covariances.m, matlab/ispd.m,
# matlab/estimation/check_bounds_and_definiteness_estimation.m,
# matlab/estimation/get_matrix_entries_for_psd_check.m and
# matlab/estimation/check_for_calibrated_covariances.m (Dynare 7.2), Copyright (C) Dynare Team, GPL-3.
# Parity test: test/parity/covariance_checks.

"""
    check_consistency_covariances(Σ) -> Bool

`false` if an off-diagonal entry of the lower triangle of `Σ` is above `sqrt(Σ_ii)*sqrt(Σ_jj)` in
absolute value (a correlation above 1 in absolute value), `true` otherwise. Ported from
matlab/check_consistency_covariances.m (Dynare 7.2): the bound is `sqrt(Σ_ii)*sqrt(Σ_jj)` (MATLAB's
`diag(sqrt(diag(Σ)))*ones*diag(sqrt(diag(Σ)))`), in complex arithmetic for a negative variance as in
MATLAB, whose comparisons then read the real parts.
"""
function check_consistency_covariances(Σ::AbstractMatrix)
    n = size(Σ, 1)
    n == 0 && return true
    s = sqrt.(complex.(Float64.(diag(Σ))))
    for j in 1:n, i in j+1:n
        bound = real(s[i] * s[j])
        (Σ[i, j] > bound || Σ[i, j] < -bound) && return false
    end
    return true
end

"""
    check_model(context)

The checks of matlab/check_model.m (Dynare 7.2), which MATLAB's `stoch_simul` makes before solving
the model (stochastic_solver/stoch_simul.m; MATLAB's other caller, the `prior` command with
`moments`, has no counterpart in Dynare.jl):

- a warning if some endogenous variable never appears in the current period;
- an error for a negative variance of a shock, then for a covariance of two shocks that implies a
  correlation above 1 in absolute value ([`check_consistency_covariances`](@ref));
- the same for the measurement errors (the covariance is not checked when the matrix is zero, as
  MATLAB's `~isequal(M_.H, 0)`).

MATLAB's bound on the skewness of the shocks (`M_.Skew_e`) is not needed: Dynare.jl has no skewed
shocks (the `skew` statements raise an error).
"""
function check_model(context::Context)
    model = context.models[1]
    model.n_current < model.endogenous_nbr &&
        @warn "Problem in the model specification: some variables don't appear as current. Check whether this is desired."
    Σ = model.Sigma_e
    any(<(0), diag(Σ)) && error("You have specified negative shock variances. That is not allowed.")
    check_consistency_covariances(Σ) ||
        error("The specified covariances for the structural errors are not consistent with the variances as they imply a correlation larger than +-1")
    H = context.work.Sigma_m
    any(<(0), diag(H)) && error("You have specified negative measurement error variances. That is not allowed.")
    if !all(iszero, H)
        check_consistency_covariances(H) ||
            error("The specified covariances for the measurement errors are not consistent with the variances as they imply a correlation larger than +-1")
    end
    return nothing
end

"""
    CovarianceMatrixError(code, penalty)

The rejection of a point by the objective of the estimation because a covariance matrix is not
positive definite (MATLAB's `info(1)` = `code`, 43, 44, 71 or 72, and `info(4)` = `penalty`;
[`check_definiteness_estimation`](@ref)). Thrown by the likelihoods after the parameters are set;
the mode search's objective returns the code and the penalty ([`newrat_objective`](@ref)), the
posterior density `-Inf`.
"""
struct CovarianceMatrixError <: Exception
    code::Int
    penalty::Float64
end

Base.showerror(io::IO, e::CovarianceMatrixError) = print(io, estimation_error_message(e.code))

"""
    ispd(A) -> (test, penalty)

Ported from matlab/ispd.m (Dynare 7.2): `test` is whether the Cholesky decomposition of `A` (its upper
triangle, as MATLAB's `chol`) exists; where it doesn't, `penalty` is minus the sum of the negative
eigenvalues of `A` (0 if there are none).
"""
function ispd(A::AbstractMatrix)
    isempty(A) && return true, 0.0
    issuccess(cholesky(Symmetric(Matrix{Float64}(A), :U); check = false)) && return true, 0.0
    λ = issymmetric(A) ? eigvals(Symmetric(Matrix{Float64}(A))) : real.(eigvals(Matrix{Float64}(A)))
    return false, -sum(filter(<(0), λ); init = 0.0)
end

# get_matrix_entries_for_psd_check.m: the rows of the matrix as the estimation starts (the calibration,
# `calibrated`) that are not zero, and those of the estimated standard deviations (sorted, as MATLAB's
# union)
function psd_check_entries(calibrated::AbstractMatrix, ep::EstimatedParameters, sdtypes)
    entries = Int[j for j in axes(calibrated, 2) if !all(iszero, view(calibrated, :, j))]
    for (k, t) in enumerate(ep.parametertype)
        t in sdtypes && push!(entries, first(ep.index[k]))
    end
    return sort!(unique!(entries))
end

# check_for_calibrated_covariances.m: the (linear) positions of the non-zero off-diagonal entries of
# the calibrated matrix that are not estimated correlations, both triangles (empty: MATLAB's field
# doesn't exist)
function calibrated_covariance_positions(calibrated::AbstractMatrix, ep::EstimatedParameters, corrtype)
    n = size(calibrated, 1)
    estimated = Set{Tuple{Int,Int}}()
    for (k, t) in enumerate(ep.parametertype)
        t == corrtype || continue
        i, j = ep.index[k]
        push!(estimated, (max(i, j), min(i, j)))
    end
    lower = Tuple{Int,Int}[(i, j) for j in 1:n for i in j+1:n if calibrated[i, j] != 0 && !((i, j) in estimated)]
    L = LinearIndices(calibrated)
    return vcat([L[i, j] for (i, j) in lower], [L[j, i] for (i, j) in lower])
end

"""
    check_definiteness_estimation(context) -> (code, penalty)

The checks of the covariance matrices that MATLAB's estimation objectives (dsge_likelihood.m,
+occbin/IVF_posterior.m) make after the bounds, once the parameters are set. Ported from
matlab/estimation/check_bounds_and_definiteness_estimation.m (Dynare 7.2):

- the shocks, when a correlation of the shocks is estimated: `Sigma_e` restricted to the rows that are
  not zero in the calibration or whose standard deviation is estimated
  (get_matrix_entries_for_psd_check.m) must be positive definite (code 43, penalty: minus the sum
  of its negative eigenvalues, [`ispd`](@ref)); then, if some calibrated covariances are kept
  (check_for_calibrated_covariances.m: non-zero calibrated off-diagonal entries that are not
  estimated), they must not imply a correlation above 1 in absolute value (code 71, penalty: the
  sum of their squares, both triangles);
- the measurement errors, when a correlation of the measurement errors is estimated or a
  calibrated covariance of them is kept (MATLAB records these whether or not a correlation is
  estimated): the same for `Sigma_m` (codes 44 and 72).

Returns `(0, 0.0)` if the point passes. MATLAB's test `~issquare(Q)` is always false here.
"""
function check_definiteness_estimation(context::Context)
    ep = context.work.estimated_parameters
    work = context.work
    types = ep.parametertype
    if any(==(EstCorrShock), types)
        Q = context.models[1].Sigma_e
        entries = psd_check_entries(work.calibrated_Sigma_e, ep, (EstSDShock, EstVarShock))
        ok, penalty = ispd(Q[entries, entries])
        ok || return 43, penalty
        pos = calibrated_covariance_positions(work.calibrated_Sigma_e, ep, EstCorrShock)
        if !isempty(pos) && !check_consistency_covariances(Q)
            return 71, sum(abs2, Q[pos])
        end
    end
    pos = calibrated_covariance_positions(work.calibrated_Sigma_m, ep, EstCorrMeasurement)
    if any(==(EstCorrMeasurement), types) || !isempty(pos)
        H = work.Sigma_m
        entries = psd_check_entries(work.calibrated_Sigma_m, ep, (EstSDMeasurement, EstVarMeasurement))
        ok, penalty = ispd(H[entries, entries])
        ok || return 44, penalty
        if !isempty(pos) && !check_consistency_covariances(H)
            return 72, sum(abs2, H[pos])
        end
    end
    return 0, 0.0
end

"""
    check_definiteness_estimation!(context)

Throws a [`CovarianceMatrixError`](@ref) where [`check_definiteness_estimation`](@ref) rejects the
covariance matrices of `context` (the estimated parameters set).
"""
function check_definiteness_estimation!(context::Context)
    code, penalty = check_definiteness_estimation(context)
    code == 0 || throw(CovarianceMatrixError(code, penalty))
    return nothing
end
