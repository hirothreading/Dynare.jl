# The newrat optimizer (mode_compute = 5). Ported from Dynare 7.2's matlab/optimization/
# (Dynare Team, GPL-3+): newrat.m, mr_hessian.m (the outer-product-of-gradients path, hflag = 0,
# which is how newrat calls it), mr_gstep.m (robust = false), csminit1.m (Sims' line search),
# bfgsi1.m and penalty_objective_function.m.
#
# The objective is a function `f(x)` returning `(fval, info1, info4, dlik)` like MATLAB's
# dsge_likelihood: the value (minus log posterior), the error code and its penalty (both 0 when
# the point is feasible), and the vector [-log prior; per-period likelihood contributions], empty
# where the point is infeasible.

"Options of newrat (MATLAB: `options_.newrat`, `options_.gstep`, `options_.gradient_epsilon`)."
Base.@kwdef struct NewratOptions
    tolerance_f::Float64 = 1e-5          # options_.newrat.tolerance.f
    maxiter::Int = 1000                  # options_.newrat.maxiter
    gradient_epsilon::Float64 = 1e-6     # options_.gradient_epsilon
    gstep::Vector{Float64} = [1e-2, 1.0] # options_.gstep
    verbose::Bool = false
    gstep_tolerance::Float64 = NaN       # options_.newrat.tolerance.gstep (NaN: tolerance_f)
end

"State carried between calls of mr_hessian (MATLAB: `hess_info`)."
mutable struct NewratHessInfo
    gstep::Vector{Float64}
    htol::Float64
    htol_rel::Float64
    h1::Vector{Float64}
    robust::Bool
end

newrat_verbose(verbose, s) = verbose && println(s)

# ---------------------------------------------------------------------------------------------
# Parallel finite differences

"""
    FDWorkers(objectives; record = nothing)

Objectives for evaluating independent points of finite differences in parallel (newrat's
mr_hessian and mr_gstep, [`dynare_hessian`](@ref), csminwel's numgrad2): one objective per task,
each with its own mutable state (its own copy of the context and of the likelihood's workspaces,
as the parallel chains of the MCMC), so that no two tasks share anything they write to. The
objectives must give the same value at a point whatever was evaluated before; the values, and the
arithmetic that combines them, are then those of the serial code, bit for bit, for any number of
tasks and threads. Each parallel region runs `min(length(objectives), number of points)` tasks
(`Threads.@spawn`, so up to `Threads.nthreads()` run at the same time) with one BLAS thread.

`record`: `nothing`, or a function `record(x, out)` called with every point evaluated by the
tasks and its output, in the order in which the serial code evaluates them (for tests: with the
same `record` on the serial objective, the two traces must be equal). Points that a speculative
region evaluates but the serial code would not (mr_gstep after a line search) are not recorded.
"""
struct FDWorkers{F}
    objectives::Vector{F}
    record::Any
end
FDWorkers(objectives::AbstractVector; record = nothing) = FDWorkers(collect(objectives), record)

fd_ntasks(workers::FDWorkers) = length(workers.objectives)
fd_parallel(workers, njobs) = workers !== nothing && fd_ntasks(workers) > 1 && njobs > 1

# an objective that logs its evaluations (FDWorkers with `record`)
struct FDRecorder{F}
    f::F
    log::Vector{Any}
end
function (r::FDRecorder)(x)
    out = r.f(x)
    push!(r.log, (copy(x), out))
    return out
end

"""
    fd_run!(job, njobs, workers::FDWorkers)

Runs `job(k, g)` for `k = 1:njobs` on `min(fd_ntasks(workers), njobs)` tasks, each with its own
objective `g`; the tasks take the next `k` as they finish (dynamic scheduling). The jobs must
write their results to separate places (e.g. element `k` of an array). BLAS runs on one thread
inside the region (nested BLAS threading would oversubscribe the cores) and gets its thread count
back afterwards. Returns the per-job evaluation logs when `workers.record` is set (see
[`fd_record!`](@ref)), `nothing` otherwise.
"""
function fd_run!(job, njobs::Integer, workers::FDWorkers)
    logs = workers.record === nothing ? nothing : [Any[] for _ in 1:njobs]
    ntasks = min(fd_ntasks(workers), njobs)
    next = Threads.Atomic{Int}(1)
    nblas = BLAS.get_num_threads()
    nblas == 1 || BLAS.set_num_threads(1)
    # no reload of the generated functions while the tasks evaluate them (with_model_functions_frozen)
    Threads.atomic_add!(DFunctions.parallel_regions, 1)
    try
        tasks = map(1:ntasks) do w
            Threads.@spawn begin
                g = workers.objectives[w]
                while true
                    k = Threads.atomic_add!(next, 1)
                    k > njobs && break
                    job(k, logs === nothing ? g : FDRecorder(g, logs[k]))
                end
            end
        end
        # wait for every task before rethrowing the first error
        failure = nothing
        for t in tasks
            try
                wait(t)
            catch e
                failure === nothing && (failure = e isa TaskFailedException ? e.task.exception : e)
            end
        end
        failure === nothing || throw(failure)
    finally
        Threads.atomic_sub!(DFunctions.parallel_regions, 1)
        nblas == 1 || BLAS.set_num_threads(nblas)
    end
    return logs
end

"Passes the evaluations of job `k` of a parallel region to `workers.record`, in order."
function fd_record!(workers::FDWorkers, logs, k)
    logs === nothing && return nothing
    for (x, out) in logs[k]
        workers.record(x, out)
    end
    return nothing
end
fd_record!(workers::FDWorkers, logs) = (logs === nothing || foreach(k -> fd_record!(workers, logs, k), eachindex(logs)); nothing)

"Ported from matlab/optimization/penalty_objective_function.m: (value or penalty, exit flag, dlik)."
function newrat_penalty_objective(f, x, base_penalty)
    fval, info1, info4, dlik = f(x)
    if info1 != 0
        fval = base_penalty + info4
    end
    return fval, info1 == 0 ? 1 : 0, dlik
end

"newrat's check_bounds (newrat.m): points on or beyond a bound are moved `eps()` inside."
function newrat_check_bounds(x, bounds)
    x = copy(x)
    for i in eachindex(x)
        x[i] >= bounds[i, 2] && (x[i] = bounds[i, 2] - eps())
        x[i] <= bounds[i, 1] && (x[i] = bounds[i, 1] + eps())
    end
    return x
end

"mr_gstep's check_bounds (mr_gstep.m): points on or beyond a bound are moved 1e-10 inside."
function mr_gstep_check_bounds(x, bounds)
    x = copy(x)
    for i in eachindex(x)
        x[i] >= bounds[i, 2] && (x[i] = bounds[i, 2] - 1e-10)
        x[i] <= bounds[i, 1] && (x[i] = bounds[i, 1] + 1e-10)
    end
    return x
end

"""
    csminit1(f, x0, penalty, f0, g0, badg, H0, verbose)

Ported from matlab/optimization/csminit1.m (Dynare 7.2; C. Sims' line search). Returns
`(fhat, xhat, fcount, retcode)`.
"""
function csminit1(f, x0, penalty, f0, g0, badg, H0, verbose)
    ANGLE = 0.005
    THETA = 0.3
    FCHANGE = 1000
    MINLAMB = 1e-9
    MINDFAC = 0.01
    fcount = 0
    lambda = 1.0
    xhat = copy(x0)
    fhat = f0
    g = g0
    gnorm = norm(g)
    retcode = 0
    if gnorm < 1e-12 && !badg
        retcode = 1
        dxnorm = 0.0
    else
        dx = -H0 * g
        dxnorm = norm(dx)
        if dxnorm > 1e12
            newrat_verbose(verbose, "Near-singular H problem.")
            dx = dx * FCHANGE / dxnorm
        end
        dfhat = dot(dx, g0)
        if !badg
            a = -dfhat / (gnorm * dxnorm)
            if a < ANGLE
                dx = dx - (ANGLE * dxnorm / gnorm + dfhat / (gnorm * gnorm)) * g
                dfhat = dot(dx, g)
                dxnorm = norm(dx)
                newrat_verbose(verbose, "Correct for low angle: $a")
            end
        end
        done = false
        factor = 3.0
        shrink = true
        lambdaMax = Inf
        lambdaPeak = 0.0
        fPeak = f0
        while !done
            dxtest = x0 + dx * lambda
            fv, _, _ = newrat_penalty_objective(f, dxtest, penalty)
            if fv < fhat
                fhat = fv
                xhat = dxtest
            end
            fcount += 1
            shrinkSignal = (!badg && (f0 - fv < max(-THETA * dfhat * lambda, 0))) || (badg && (f0 - fv) < 0)
            growSignal = !badg && ((lambda > 0) && (f0 - fv > -(1 - THETA) * dfhat * lambda))
            if shrinkSignal && ((lambda > lambdaPeak) || (lambda < 0))
                if (lambda > 0) && ((!shrink) || (lambda / factor <= lambdaPeak))
                    shrink = true
                    factor = factor^0.6
                    while lambda / factor <= lambdaPeak
                        factor = factor^0.6
                    end
                    if abs(factor - 1) < MINDFAC
                        retcode = abs(lambda) < 4 ? 2 : 7
                        done = true
                    end
                end
                if (lambda < lambdaMax) && (lambda > lambdaPeak)
                    lambdaMax = lambda
                end
                lambda = lambda / factor
                if abs(lambda) < MINLAMB
                    if (lambda > 0) && (f0 <= fhat)
                        lambda = -lambda * factor^6
                    else
                        retcode = lambda < 0 ? 6 : 3
                        done = true
                    end
                end
            elseif (growSignal && lambda > 0) || (shrinkSignal && ((lambda <= lambdaPeak) && (lambda > 0)))
                if shrink
                    shrink = false
                    factor = factor^0.6
                    if abs(factor - 1) < MINDFAC
                        retcode = abs(lambda) < 4 ? 4 : 7
                        done = true
                    end
                end
                if (fv < fPeak) && (lambda > 0)
                    fPeak = fv
                    lambdaPeak = lambda
                    if lambdaMax <= lambdaPeak
                        lambdaMax = lambdaPeak * factor * factor
                    end
                end
                lambda = lambda * factor
                if abs(lambda) > 1e20
                    retcode = 5
                    done = true
                end
            else
                done = true
                retcode = factor < 1.2 ? 7 : 0
            end
        end
    end
    return fhat, xhat, fcount, retcode
end

"""
    bfgsi1(H0, dg, dx)

Ported from matlab/optimization/bfgsi1.m (Dynare 7.2): BFGS update of the inverse Hessian.
"""
function bfgsi1(H0, dg, dx)
    Hdg = H0 * dg
    dgdx = dot(dg, dx)
    if abs(dgdx) > 1e-12
        return H0 + (1 + dot(dg, Hdg) / dgdx) * (dx * dx') / dgdx - (dx * Hdg' + Hdg * dx') / dgdx
    else
        return H0
    end
end

"""
    mr_hessian_parameter!(f, x, xh1, i, penalty, f0, htol_i, h1, hmax, h2, m, outer_product_gradient, ggh)

The body of mr_hessian.m's loop over the parameters, for parameter `i`: the search for a step
`h1[i]` that moves the objective by about `htol_i`, the evaluation at `x - h1[i] e_i`, and the
repetition with a larger `htol_i` when the step got too small (MATLAB's `i = i - 1`). Uses
`xh1` (equal to `x`) as scratch and leaves it equal to `x`; updates `h1[i]` and column `i` of
`ggh` (outer-product path). Depends on no other parameter, so the parameters can be evaluated in
parallel. Returns `(f1[i], f_1[i], htol_i, fcount)`.
"""
function mr_hessian_parameter!(f, x, xh1, i, penalty, f0, htol_i, h1, hmax, h2, m, outer_product_gradient, ggh)
    fcount = 0
    while true
        h10 = h1[i]
        hcheck = false
        xh1[i] = x[i] + h1[i]
        fx, _, ffx = newrat_penalty_objective(f, xh1, penalty)
        fcount += 1
        it = 1
        dx = [fx - f0]
        ic = false
        icount = 0
        h0 = [h1[i]]
        istoobig = [false]
        istoosmall = [false]
        give_it_up = false
        htol = htol_i
        while (abs(dx[it]) < 0.5 * htol || abs(dx[it]) > 3 * htol) && icount < 10 && !ic &&
              hmax[i] > 2 * 1e-10 && !give_it_up
            icount += 1
            # MATLAB grows these arrays by assignment
            length(istoobig) < it && append!(istoobig, falses(it - length(istoobig)))
            length(istoosmall) < it && append!(istoosmall, falses(it - length(istoosmall)))
            istoobig[it] = false
            istoosmall[it] = false
            if abs(dx[it]) < 0.5 * htol
                istoosmall[it] = true
                if h1[i] == 0.9 * hmax[i]
                    give_it_up = true
                end
                htmp = abs(dx[it]) != 0 ? 0.9 * htol / abs(dx[it]) * h1[i] : 2.1 * h1[i]
                htmp = min(htmp, 0.9 * hmax[i])
                if any(h0[istoobig[1:it]] .!= 0)
                    htmp = 0.5 * (minimum(h0[istoobig]) + maximum(h0[istoosmall]))
                end
                h1[i] = max(htmp, 1e-10)
                xh1[i] = x[i] + h1[i]
                fx, _, ffx = newrat_penalty_objective(f, xh1, penalty)
                fcount += 1
            end
            if abs(dx[it]) > 3 * htol
                istoobig[it] = true
                htmp = htol / abs(dx[it]) * h1[i]
                if any(h0[istoosmall[1:it]] .!= 0)
                    htmp = 0.5 * (minimum(h0[istoobig]) + maximum(h0[istoosmall]))
                end
                h1[i] = max(htmp, 1e-10)
                xh1[i] = x[i] + h1[i]
                fx, _, ffx = newrat_penalty_objective(f, xh1, penalty)
                fcount += 1
                iter = 0
                while (fx - f0) == 0 && iter < 50
                    h1[i] = h1[i] * 2
                    xh1[i] = x[i] + h1[i]
                    fx, _, ffx = newrat_penalty_objective(f, xh1, penalty)
                    fcount += 1
                    ic = true
                    iter += 1
                end
            end
            it += 1
            push!(dx, fx - f0)
            push!(h0, h1[i])
            if h1[i] < 1e-12 * min(1, h2[i]) && h1[i] < 0.9 * hmax[i]
                ic = true
                hcheck = true
            end
        end
        if icount == 10 || h1[i] == 1e-10
            length(istoobig) < it && append!(istoobig, falses(it - length(istoobig)))
            length(istoosmall) < it && append!(istoosmall, falses(it - length(istoosmall)))
            istoobig[it] = false
            istoosmall[it] = false
            abs(dx[it]) < 0.5 * htol && (istoosmall[it] = true)
            abs(dx[it]) > 3 * htol && (istoobig[it] = true)
            if any(istoobig) && (istoosmall[it] || istoobig[it])
                # as in MATLAB: the index of the minimum among the too-big steps is used on h0
                ddx, ij = findmin(dx[istoobig])
                fx = f0 + ddx
                h1[i] = h0[ij]
            end
        end
        f1i = fx
        local ff1
        if outer_product_gradient
            ff1 = (isempty(ffx) || any(isnan, ffx)) ? fill(fx / m, m) : ffx
        end
        xh1[i] = x[i] - h1[i]
        fx, _, ffx = newrat_penalty_objective(f, xh1, penalty)
        fcount += 1
        f_1i = fx
        if outer_product_gradient
            ff_1 = (isempty(ffx) || any(isnan, ffx)) ? fill(fx / m, m) : ffx
            ggh[:, i] = (ff1 - ff_1) ./ (2 * h1[i])
        end
        xh1[i] = x[i]
        if hcheck && htol_i < 1
            # MATLAB: i = i - 1, the same parameter again with a larger tolerance
            htol_i = min(1, max(minimum(abs.(dx)) * 2, htol_i * 10))
            h1[i] = h10
            continue
        end
        return f1i, f_1i, htol_i, fcount
    end
end

# the loop over the parameters of mr_hessian, in parallel (a function of its own, so that the
# closure captures no variable that mr_hessian reassigns)
function mr_hessian_parallel!(f1, f_1, hhtol, workers, x, penalty, f0, h1, hmax, h2, m, outer_product_gradient, ggh)
    n = length(x)
    fcounts = zeros(Int, n)
    logs = fd_run!(n, workers) do i, g
        f1[i], f_1[i], hhtol[i], fcounts[i] =
            mr_hessian_parameter!(g, x, copy(x), i, penalty, f0, hhtol[i], h1, hmax, h2, m, outer_product_gradient, ggh)
    end
    fd_record!(workers, logs)
    return sum(fcounts)
end

"""
    mr_hessian(x, f, penalty, hflag, htol0, hess_info, bounds; workers = nothing)

Ported from matlab/optimization/mr_hessian.m (Dynare 7.2), outer-product-of-gradients path
(`hflag = 0`, as newrat calls it). Returns `(hessian_mat, gg, htol1, ihh, hh_mat0, hh1, fcount)`
and updates `hess_info`; `hessian_mat` is `nothing` when the objective gives no per-period vector.

With `workers` (an [`FDWorkers`](@ref) with several objectives), the parameters are handled in
parallel, one task per parameter at a time ([`mr_hessian_parameter!`](@ref): the step search of a
parameter is sequential, each evaluation depending on the previous one, but it depends on no other
parameter). The evaluation at `x` comes first, serially, with `f`. The points, the values and the
results are those of the serial code.
"""
function mr_hessian(x, f, penalty, hflag, htol0, hess_info::NewratHessInfo, bounds; workers = nothing)
    hflag == 0 || error("mr_hessian: only the outer-product path (hflag = 0) is ported")
    fcount = 0
    n = length(x)
    f0, _, ff0 = newrat_penalty_objective(f, x, penalty)
    fcount += 1
    h2 = bounds[:, 2] - bounds[:, 1]
    hmax = bounds[:, 2] - x
    hmax = min.(hmax, x - bounds[:, 1])
    outer_product_gradient = !isempty(ff0)
    hess_info.h1 = min.(hess_info.h1, 0.9 .* hmax)
    if htol0 < hess_info.htol
        hess_info.htol = htol0
    end
    isnan(hess_info.htol_rel) || error("mr_hessian: tolerance.gstep_rel is not ported")
    f1 = zeros(n)
    f_1 = zeros(n)
    m = length(ff0)
    ggh = zeros(m, n)
    hhtol = fill(hess_info.htol, n)
    h1 = hess_info.h1
    if fd_parallel(workers, n)
        fcount += mr_hessian_parallel!(f1, f_1, hhtol, workers, x, penalty, f0, h1, hmax, h2, m, outer_product_gradient, ggh)
    else
        xh1 = copy(x)
        for i in 1:n
            f1[i], f_1[i], hhtol[i], fc =
                mr_hessian_parameter!(f, x, xh1, i, penalty, f0, hhtol[i], h1, hmax, h2, m, outer_product_gradient, ggh)
            fcount += fc
        end
    end
    # MATLAB leaves the tolerance of the last parameter in hess_info.htol
    n > 0 && (hess_info.htol = hhtol[n])
    gg = (f1 - f_1) ./ (2 .* hess_info.h1)
    if outer_product_gradient
        gga = ggh .* repeat(transpose(2 .* hess_info.h1), m, 1)
        hh_mat = gga' * gga
        hh_mat0 = ggh' * ggh
        A = Diagonal(2 .* hess_info.h1)
        ihh = A' * (hh_mat \ Matrix(A))
        hessian_mat = vec(copy(hh_mat0))
        if any(isnan, hessian_mat)
            hh_mat0 = Matrix{Float64}(I, n, n)
            ihh = copy(hh_mat0)
            hessian_mat = vec(copy(hh_mat0))
        end
        hh1 = copy(hess_info.h1)
    else
        hessian_mat = nothing
        ihh = nothing
        hh_mat0 = nothing
        hh1 = Float64[]
    end
    htol1 = hhtol
    return hessian_mat, gg, htol1, ihh, hh_mat0, hh1, fcount
end

# the evaluations at xs ± h1[j] e_j for j = lo:hi, in parallel, into f1[j] and f_1[j] (mr_gstep
# uses lo = hi: the two evaluations of one parameter)
function mr_gstep_parallel!(f1, f_1, workers, xs, h1, lo, hi, penalty)
    return fd_run!(2 * (hi - lo + 1), workers) do k, g
        j = lo + (k - 1) ÷ 2
        xk = copy(xs)
        xk[j] = isodd(k) ? xs[j] + h1[j] : xs[j] - h1[j]
        v, _, _ = newrat_penalty_objective(g, xk, penalty)
        isodd(k) ? (f1[j] = v) : (f_1[j] = v)
    end
end

"""
    mr_gstep(h1, x, bounds, f, penalty, htol0, gradient_epsilon, verbose; workers = nothing)

Ported from matlab/optimization/mr_gstep.m (Dynare 7.2, `robust = false`): a sequence of
univariate line searches. Returns `(f0, x, ig, fcount)`.

With `workers` (an [`FDWorkers`](@ref) with several objectives), the two evaluations at
`x ± h1[i] e_i` of each parameter are made in parallel. The parameters stay sequential: the line
search of parameter `i` (serial, with `f`) moves `x` for the next ones, as it does for most
parameters far from the mode (evaluating ahead was tried: the values were mostly discarded, and a
discarded point could raise an error that the serial search never meets). The points, the values and
the results are those of the serial code.
"""
function mr_gstep(h1, x, bounds, f, penalty, htol0, gradient_epsilon, verbose; workers = nothing)
    fcount = 0
    n = length(x)
    isempty(h1) && (h1 = fill(gradient_epsilon, n))
    htol = isempty(htol0) ? fill(1e-6, n) : (length(htol0) == 1 ? fill(htol0[1], n) : copy(htol0))
    f0, _, _ = newrat_penalty_objective(f, x, penalty)
    fcount += 1
    x = copy(x)
    xh1 = copy(x)
    f1 = zeros(n)
    f_1 = zeros(n)
    ig = zeros(Int, n)
    parallel = fd_parallel(workers, 2)
    for i in 1:n
        if parallel
            logs = mr_gstep_parallel!(f1, f_1, workers, x, h1, i, i, penalty)
            fd_record!(workers, logs)
            fcount += 2
        else
            xh1[i] = x[i] + h1[i]
            f1[i], _, _ = newrat_penalty_objective(f, xh1, penalty)
            fcount += 1
            xh1[i] = x[i] - h1[i]
            f_1[i], _, _ = newrat_penalty_objective(f, xh1, penalty)
            fcount += 1
        end
        gg = zeros(n)
        hh = zeros(n)
        gg[i] = (f1[i] - f_1[i]) / (2 * h1[i])
        hh[i] = 1 / max(1e-9, abs((f1[i] + f_1[i] - 2 * f0) / (h1[i] * h1[i])))
        if gg[i] * (hh[i] * gg[i]) / 2 > htol[i]
            ff, xx, fc, _ = csminit1(f, x, penalty, f0, gg, false, Diagonal(hh), verbose)
            fcount += fc
            ig[i] = 1
            f0 = ff
            x = mr_gstep_check_bounds(xx, bounds)
        end
        xh1 = copy(x)
    end
    return f0, x, ig, fcount
end

"Result of [`newrat`](@ref)."
struct NewratResult
    x::Vector{Float64}
    hh::Matrix{Float64}
    gg::Vector{Float64}
    fval::Float64
    igg::Matrix{Float64}
    iterations::Int
    fcount::Int
    exitflag::Int
    message::String
end

"""
    newrat(f, x, bounds, options = NewratOptions(); derivatives = nothing)

Ported from matlab/optimization/newrat.m (Dynare 7.2) as `dynare_minimize_objective.m` calls it
for `mode_compute = 5` (no analytic derivatives, `flagg = 0`): minimizes the objective `f` (see
the top of this file) from `x` within `bounds` (n × 2: lower, upper).

With `derivatives`, `x -> (gradient, Hessian, ok)`, the gradient and the outer product of the gradients of the periods come from it
(MATLAB: `analytic_derivation = 1`, `options_.analytic_Hessian = 'opg'`), not from mr_hessian.m.
"""
function newrat(f, x::AbstractVector{Float64}, bounds::AbstractMatrix{Float64}, options::NewratOptions = NewratOptions();
                workers = nothing, derivatives = nothing)
    verbose = options.verbose
    # dynare_minimize_objective.m: hess_info.htol = tolerance.gstep, or tolerance.f if it is NaN
    htol0 = isnan(options.gstep_tolerance) ? options.tolerance_f : options.gstep_tolerance
    hess_info = NewratHessInfo(options.gstep, htol0, NaN, fill(options.gradient_epsilon, length(x)), false)
    penalty = 1e8
    fcount = 0
    icount = 0
    nx = length(x)
    xparam1 = collect(x)
    htol_base = max(1e-7, hess_info.htol)
    flagit = 0
    ftol = options.tolerance_f
    gtol = 1e-3
    htol = htol_base
    fv, exit_flag, gg = newrat_penalty_objective(f, xparam1, penalty)
    fcount += 1
    fval0 = [fv]
    fval = fv
    if exit_flag != 1
        return NewratResult(xparam1, fill(NaN, nx, nx), Float64[], fval, fill(NaN, nx, nx), 0, fcount, -2,
                            "Bad initial parameter.")
    end
    outer_product_gradient = true
    penalty = fval0[1]
    if derivatives === nothing
        dum, gg, htol0, igg, hhg, h1, fc = mr_hessian(xparam1, f, penalty, flagit, htol, hess_info, bounds; workers = workers)
        fcount += fc
    else
        # MATLAB: outputs of the first evaluation
        gg, hhg, _ = derivatives(xparam1)
        dum, igg, htol0, h1 = hhg, inv(hhg), htol, Float64[]
    end
    if dum === nothing
        outer_product_gradient = false
        igg = 1e-4 * Matrix{Float64}(I, nx, nx)
        hh = Matrix{Float64}(I, nx, nx)     # not used by MATLAB on this path before it is set
    else
        hh = copy(hhg)
    end
    H = igg
    xhist = [copy(xparam1)]
    ghist = [copy(gg)]
    check = false
    igrad = true
    inx = Matrix{Float64}(I, nx, nx)
    jit = 0
    ig = ones(Int, nx)
    message = ""
    exitflag = -3
    while norm(gg) > gtol && !check && jit < options.maxiter
        jit += 1
        icount += 1
        penalty = fval0[icount]
        newrat_verbose(verbose, "Iteration $icount")
        fval, x0, fc, _ = csminit1(f, xparam1, penalty, fval0[icount], gg, false, H, verbose)
        fcount += fc
        if igrad
            fval1, x01, fc, _ = csminit1(f, x0, penalty, fval, gg, false, inx, verbose)
            fcount += fc
            if (fval - fval1) > 1
                newrat_verbose(verbose, "Gradient step!!")
            else
                igrad = false
            end
            fval = fval1
            x0 = x01
        end
        ig_pos = findall(!=(0), ig)
        if length(ig_pos) < nx
            ggx = zeros(nx)
            ggx[ig_pos] = gg[ig_pos]
            hhx = outer_product_gradient ? reshape(dum, nx, nx) : hh
            iggx = Matrix{Float64}(I, nx, nx)
            iggx[ig_pos, ig_pos] = inv(hhx[ig_pos, ig_pos])
            _, x0, fc, _ = csminit1(f, x0, penalty, fval, ggx, false, iggx, verbose)
            fcount += fc
        end
        if x0 != newrat_check_bounds(x0, bounds)
            x0 = newrat_check_bounds(x0, bounds)
            fvala, exit_flag, _ = newrat_penalty_objective(f, x0, penalty)
            fcount += 1
            exit_flag == 1 && (penalty = fvala)
        end
        fvala, x0, ig, fc = mr_gstep(h1, x0, bounds, f, penalty, htol0, options.gradient_epsilon, verbose;
                                     workers = workers)
        fcount += fc
        if x0 != newrat_check_bounds(x0, bounds)
            x0 = newrat_check_bounds(x0, bounds)
            fvala, exit_flag, _ = newrat_penalty_objective(f, x0, penalty)
            fcount += 1
            exit_flag == 1 && (penalty = fvala)
        end
        fval = fvala
        if (fval0[icount] - fval) < ftol && flagit == 0
            newrat_verbose(verbose, "Try diagonal Hessian")
            # hhg: the outer-product Hessian, or after an iteration that improved the inverse of the
            # BFGS matrix; without per-period contributions (the OccBin inversion filter) the first
            # iteration has neither: MATLAB's newrat.m:223 then calls csminit1 with an empty H0
            # and stops there (test/parity/newrat, fixtures_nkm_ivf_restart_errors.csv)
            hhg === nothing &&
                error("newrat: the first iteration improved the objective by less than tolerance_f = $ftol, and the " *
                      "diagonal-Hessian step that follows needs a Hessian, which this objective doesn't give (no " *
                      "per-period likelihood contributions, as with the OccBin inversion filter). MATLAB Dynare 7.2 " *
                      "stops here too (csminit1 with an empty H0: \"Incorrect dimensions for matrix multiplication\"). " *
                      "The starting point is probably close to a mode already: start from another point, or use " *
                      "another mode_compute.")
            ihh = Diagonal(1 ./ diag(hhg))
            fval2, x0, fc, _ = csminit1(f, x0, penalty, fval, gg, false, ihh, verbose)
            fcount += fc
            x0 = newrat_check_bounds(x0, bounds)
            fval = fval2
        end
        if (fval0[icount] - fval) < ftol && flagit == 0
            newrat_verbose(verbose, "Try gradient direction")
            ihh0 = inx .* 1e-4
            fval3, x0, fc, _ = csminit1(f, x0, penalty, fval, gg, false, ihh0, verbose)
            fcount += fc
            x0 = newrat_check_bounds(x0, bounds)
            fval = fval3
        end
        xparam1 = x0
        push!(xhist, copy(xparam1))
        push!(fval0, fval)
        if (fval0[icount] - fval) < ftol
            message = "No further improvement is possible!"
            newrat_verbose(verbose, message)
            check = true
            if derivatives !== nothing
                gg, hhg, _ = derivatives(xparam1)
                fcount += 1
                hh = copy(hhg)
            end
            push!(ghist, copy(gg))
        else
            htol = htol_base
            if derivatives !== nothing
                gg, hhg, _ = derivatives(xparam1)
                fcount += 1
                dum = hhg
                hh = copy(hhg)
                H = inv(hh)
            elseif norm(xhist[icount] - xparam1) > 1e-12
                dum, gg, htol0, igg, hhg, h1, fc = mr_hessian(xparam1, f, penalty, flagit, htol, hess_info, bounds; workers = workers)
                fcount += fc
                dum === nothing && (outer_product_gradient = false)
                if !outer_product_gradient
                    H = bfgsi1(H, gg - ghist[icount], xparam1 - xhist[icount])
                    hh = inv(H)
                    hhg = hh
                else
                    hh = copy(hhg)
                    H = igg
                end
            end
            push!(ghist, copy(gg))
        end
    end
    if jit == options.maxiter
        message = strip(message * " Maximum number of iterations reached.")
        exitflag = 0
    end
    if norm(gg) <= gtol
        message = strip(message * " Estimation ended: Gradient norm < $gtol")
        exitflag = -1
    end
    if check
        message = strip(message * " Estimation successful.")
        exitflag = 1
    end
    # without the outer-product Hessian, mr_hessian returns no igg (MATLAB: [])
    return NewratResult(xparam1, hh, gg, fval, igg === nothing ? zeros(0, 0) : igg, jit, fcount, exitflag, message)
end

# ---------------------------------------------------------------------------------------------
# The estimation objective, as newrat sees MATLAB's dsge_likelihood

"""
    mode_search_steady_state_start(context)

The starting point of the steady-state computations of a mode search or of the MCMC
([`mh_log_posterior`](@ref)): a copy of the steady state in `context`, or zeros if none was
computed yet (where compute_steady_state! starts then).
"""
function mode_search_steady_state_start(context::Context)
    ys = context.results.model_results[1].trends.endogenous_steady_state
    return isempty(ys) ? zeros(context.models[1].endogenous_nbr) : copy(ys)
end

"""
    reset_steady_state_start!(context, start)

Sets the steady state in `context`, the starting point of the next steady-state computation, to
`start` (nothing if `start` is empty): MATLAB's likelihood evaluations all start from the same
`oo_.steady_state`, Dynare.jl's would otherwise start from the previous evaluation's steady state.
"""
function reset_steady_state_start!(context::Context, start::AbstractVector)
    isempty(start) || (context.results.model_results[1].trends.endogenous_steady_state = copy(start))
    return nothing
end

"""
    newrat_objective(context, observations, varobs)

The objective of the posterior mode search, with the outputs of MATLAB's dsge_likelihood.m that
newrat uses (Dynare 7.2): `x -> (fval, info1, info4, dlik)`, `fval` minus the log posterior, and
`dlik = [-log prior; per-period likelihood contributions]` (each contribution is half of
`log det F + v'F⁻¹v + n log 2π`, as in MATLAB). Out-of-bounds points give MATLAB's codes 41/42
with the squared distance as penalty; Blanchard-Kahn failures give MATLAB's codes 3/4 and
penalty `info(2)` ([`blanchard_kahn_penalty`](@ref)), a failed rank condition 5 ([`blanchard_kahn_rcond`](@ref)); a generalized eigenvalue close to 0/0
(LinearRationalExpectations' `QZZeroEigenvalueException`) gives MATLAB's code 7; other failures give
`info4 = 0.1` (MATLAB uses other values for some). With OccBin constraints the likelihood is the
PKF's; a PKF log likelihood above 1e7 in absolute value gives code 50 and penalty 0.1 (the fix of
the local patch of dsge_likelihood.m, on by default; [`set_occbin_likelihood_trap!`](@ref)).

Every evaluation computes the steady state from the same starting point, `steady_state_start`
(by default the steady state in `context` when the objective is built), as MATLAB's
dsge_likelihood starts from `oo_.steady_state`, which the mode search doesn't change: the value at
a point then doesn't depend on the points evaluated before (where the steady state is computed
numerically, a start at the previous point's steady state changed its last bits), which the
parallel finite differences ([`FDWorkers`](@ref)) need. With `last_error` (a `Ref{Any}`), an
exception that the objective turns into code 50 is stored there. `workspace`: the `SSWs` to use, where the caller finds the state space
of the last point (without OccBin constraints).
"""
function newrat_objective(context::Context, observations, varobs;
                          steady_state_start = mode_search_steady_state_start(context),
                          last_error::Union{Nothing, Ref{Any}} = nothing,
                          workspace = nothing)
    ep = context.work.estimated_parameters
    lb, ub = mode_search_bounds(context)
    occbin = !isempty(context.work.occbin.constraints)
    ssws = occbin ? nothing : workspace === nothing ? SSWs(context, observations, varobs) : workspace
    occbin || all(!ismissing, observations) ||
        error("mode_compute = 5: missing observations are not supported yet")
    ny = size(observations, 1)
    return function (x)
        k = findall(x .< lb)
        isempty(k) || return Inf, 41, sum((lb[k] - x[k]) .^ 2), Float64[]
        k = findall(x .> ub)
        isempty(k) || return Inf, 42, sum((x[k] - ub[k]) .^ 2), Float64[]
        reset_steady_state_start!(context, steady_state_start)
        local loglik, lik
        try
            if occbin && context.work.occbin.inversion_filter
                # occbin.IVF_posterior returns no per-period contributions (DLIK = []): newrat
                # then uses no outer-product Hessian, as in MATLAB
                loglik, t = occbin_ivf_loglikelihood(x, context, observations; trace = true)
                t.error_code == 0 || return Inf, t.error_code, t.penalty, Float64[]
                lnprior = logpriordensity(x, ep)
                isinf(lnprior) && return Inf, 40, 1000.0, Float64[]
                isnan(lnprior) && return Inf, 47, 1000.0, Float64[]
                return -loglik - lnprior, 0, 0.0, Float64[]
            elseif occbin
                loglik, trace = occbin_pkf_loglikelihood(x, context, observations; trace = true, likelihood_trap = false)
                trace === nothing && return Inf, 320, 0.1, Float64[]
                # the local patch of dsge_likelihood.m (on by default): |log likelihood| > 1e7
                # is a rejection with info(1) = 50, info(4) = 0.1 (occbin_likelihood_trapped)
                occbin_likelihood_trapped(context, loglik) && return Inf, 50, 0.1, Float64[]
                lik = trace.lik
            else
                loglik = loglikelihood(x, context, observations, ssws)
                # a unit root with lik_init = 1: MATLAB's error 3 (qz_criterium = 1 - 1e-6), as in the OccBin filters,
                # unless the count holds with it (retry_with_matlab_qz_criterium)
                matlab_blanchard_kahn_holds(context) || occbin_check_unit_roots(context)
                # MATLAB's DLIK(2:end), as the filter that ran left it (filter_loglikelihood!): one
                # value per period after the presample for the multivariate filter, one per period
                # and observed variable for the univariate filters
                lik = copy(ssws.lik)
            end
        catch e
            e isa Union{OccbinUnsupportedError, ModelFunctionsError} && rethrow()
            # Sigma_e or H not positive definite (check_bounds_and_definiteness_estimation.m: info 43,
            # 44, 71, 72 with their penalty)
            e isa CovarianceMatrixError && return Inf, e.code, e.penalty, Float64[]
            # a complex likelihood (dsge_likelihood.m: info 46, penalty 0.1)
            e isa ComplexLikelihoodError && return Inf, 46, 0.1, Float64[]
            # an eigenvalue close to 0/0 (dyn_first_order_solver.m: info 7, penalty 0.1 in
            # dsge_likelihood.m); LinearRationalExpectations tests it before the Blanchard-Kahn conditions
            e isa LinearRationalExpectations.QZZeroEigenvalueException && return Inf, 7, 0.1, Float64[]
            # a complex Jacobian (the model evaluated in MATLAB's complex arithmetic):
            # stochastic_solvers.m's info 6, penalty info(2) (dsge_likelihood.m)
            e isa ComplexJacobianError && return Inf, 6, isfinite(e.info2) ? e.info2 : 0.1, Float64[]
            if e isa UnstableSystemException || e isa UndeterminateSystemException
                # Blanchard-Kahn failure: MATLAB's code (3 or 4) and penalty info(2)
                # qz_criterium: 1 - 1e-6 with lik_init = 1, 1 + 1e-6 otherwise (select_qz_criterium_value.m)
                code, p = blanchard_kahn_penalty(context.results.model_results[1].linearrationalexpectations.eigenvalues,
                                                 context.models[1].n_fwrd + context.models[1].n_both;
                                                 qz_criterium = context.work.likelihood.lik_init == 1 ? 1 - 1e-6 : 1 + 1e-6)
                code != 0 && return Inf, code, isfinite(p) ? p : 0.1, Float64[]
                # an eigenvalue of modulus 1 makes up the count at MATLAB's criterion: MATLAB goes on to the rank
                # condition, error 5 with the penalty -log(rcond)
                rc = blanchard_kahn_rcond(context; qz_criterium = context.work.likelihood.lik_init == 1 ? 1 - 1e-6 : 1 + 1e-6)
                rc < 1e-9 && return Inf, 5, rc > 0 ? -log(rc) : 0.1, Float64[]
            end
            # (`last_error`: the exception behind this code, for initial_estimation_checks)
            last_error === nothing || (last_error[] = e)
            return Inf, 50, 0.1, Float64[]
        end
        # NaN: MATLAB's info 45 (a negative forecast error variance in the univariate filter, or a
        # diffuse filter that doesn't end); -Inf: info 50 (singular forecast error variance)
        isnan(loglik) && return Inf, 45, 0.1, Float64[]
        isfinite(loglik) || return Inf, 50, 0.1, Float64[]
        lnprior = logpriordensity(x, ep)
        isinf(lnprior) && return Inf, 40, 0.1, Float64[]
        isnan(lnprior) && return Inf, 47, 0.1, Float64[]
        return -loglik - lnprior, 0, 0.0, vcat(-lnprior, lik)
    end
end

"""
    blanchard_kahn_penalty(eigenvalues, nsfwrd; qz_criterium = 1 - 1e-6)

MATLAB's error code and `info(2)` when the Blanchard-Kahn conditions fail
(matlab/stochastic_solver/dyn_first_order_solver.m, Dynare 7.2): with `nba` eigenvalues of
modulus at least `qz_criterium` and `nsfwrd` forward-looking variables, code 3 (`nba > nsfwrd`:
no stable equilibrium) or 4 (`nba < nsfwrd`: indeterminacy), and the sum of squares of the
sorted moduli in between, each minus `1 + qz_criterium`. `qz_criterium` is MATLAB's value for
the estimation of a stationary model (`select_qz_criterium_value.m`, `lik_init = 1`). Returns
`(0, 0.0)` if the counts agree.
"""
function blanchard_kahn_penalty(eigenvalues, nsfwrd::Integer; qz_criterium = 1 - 1e-6)
    a = sort(abs.(eigenvalues))
    nd = length(a)
    nba = nd - count(<(qz_criterium), a)
    if nba > nsfwrd
        temp = a[nd-nba+1:nd-nsfwrd] .- 1 .- qz_criterium
        return 3, dot(temp, temp)
    elseif nba < nsfwrd
        temp = a[nd-nsfwrd+1:nd-nba] .- 1 .- qz_criterium
        return 4, dot(temp, temp)
    end
    return 0, 0.0
end

"""
    blanchard_kahn_rcond(context; qz_criterium) -> rc

The reciprocal condition number of MATLAB's rank condition (matlab/stochastic_solver/dyn_first_order_solver.m, Dynare 7.2:
`linsolve(Z22, Z21)`, error 5 below 1e-9) at the parameters and the steady state in `context`: the generalized Schur
decomposition with the eigenvalues of modulus below `qz_criterium` first, and `Z22` its block of the explosive
eigenvalues and the forward-looking variables. For the points where [`blanchard_kahn_penalty`](@ref) finds the right
number of explosive eigenvalues at `qz_criterium` and the solver, whose criterion is `1 + 1e-6`, does not. `NaN`
(comparisons are false) if the decomposition fails.
"""
function blanchard_kahn_rcond(context::Context; qz_criterium::Float64)
    LRE = LinearRationalExpectations
    m = context.models[1]
    n = m.endogenous_nbr
    results = context.results.model_results[1]
    ys = Vector{Float64}(results.trends.endogenous_steady_state)
    g1 = dynamic_jacobian_dense(context, ys, exogenous_with_det(context, Vector{Float64}(results.trends.exogenous_steady_state)))
    # the variables present at each lag, as compute_first_order_solution!
    lli = m.lead_lag_incidence
    # (without lags the first row of the lead-lag incidence is the current period, the second block of the Jacobian)
    cols = [(i - m.maximum_endo_lag) * n + j for i in axes(lli, 1) for j in 1:n if lli[i, j] > 0]
    compressed = g1[:, vcat(cols, 3n .+ (1:m.exogenous_nbr))]
    ws = LRE.LinearRationalExpectationsWs("GS", workspace(LRE.LinearRationalExpectationsWs, context, algo = "GS").ids)
    options = LRE.LinearRationalExpectationsOptions(generalized_schur = LRE.GeneralizedSchurOptions(criterium = qz_criterium,
                                                                                                 deflation = false))   # Z22 of the whole pencil
    try
        LRE.first_order_solver!(LRE.LinearRationalExpectationsResults(n, m.exogenous_nbr, m.n_states), compressed, options, ws)
    catch e
        # a singular Z22 can stop the solver after the decomposition; without the decomposition or the count of the
        # eigenvalues there is no rank condition
        e isa Union{UnstableSystemException, UndeterminateSystemException, LRE.QZZeroEigenvalueException,
                    LinearAlgebra.LAPACKException} && return NaN
    end
    vsr = ws.solver_ws.solver_ws.schurws.vsr
    n1 = LRE.n_backward(ws.ids)
    # MATLAB: Z = w', Z22 = Z(indx_explosive_root, indx_explosive_root)
    Z22 = permutedims(vsr[n1+1:end, n1+1:end])
    F = lu(Z22; check = false)
    return LinearAlgebra.issuccess(F) ? LinearAlgebra.LAPACK.gecon!('1', F.factors, opnorm(Z22, 1)) : 0.0
end

# whether, with lik_init = 1, the eigenvalues of the last solution in `context` have MATLAB's right number of explosive ones
# at its criterion 1 - 1e-6 (select_qz_criterium_value.m)
matlab_blanchard_kahn_holds(context::Context) = context.work.likelihood.lik_init == 1 &&
    first(blanchard_kahn_penalty(context.results.model_results[1].linearrationalexpectations.eigenvalues,
                                 context.models[1].n_fwrd + context.models[1].n_both)) == 0

"""
    retry_with_matlab_qz_criterium(solve, context, options::StochSimulOptions)

`solve(options)`, the first-order solution for a likelihood or a smoother. Dynare.jl's solver counts an eigenvalue of modulus 1 as
stable (`qz_criterium = 1 + 1e-6`), MATLAB's estimation and smoother with `lik_init = 1` as unstable (`1 - 1e-6`:
matlab/stochastic_solver/select_qz_criterium_value.m, Dynare 7.2). Where the solver finds indeterminacy only because of that (the
unit root is that of a forward-looking variable: `c = c(+1) + y`) and MATLAB's Blanchard-Kahn and rank conditions
(matlab/stochastic_solver/dyn_first_order_solver.m) hold, `solve` runs again with MATLAB's criterion. In every other
case the first run stands, or its exception.
"""
function retry_with_matlab_qz_criterium(solve, context::Context, options::StochSimulOptions)
    try
        return solve(options)
    catch e
        e isa UndeterminateSystemException && options.dr_algo == "GS" && matlab_blanchard_kahn_holds(context) &&
            blanchard_kahn_rcond(context; qz_criterium = 1 - 1e-6) >= 1e-9 || rethrow()
    end
    o = options.LRE_options
    LRE_options = LinearRationalExpectationsOptions(
        cyclic_reduction = o.cyclic_reduction,
        generalized_schur = LinearRationalExpectations.GeneralizedSchurOptions(
            criterium = 1 - 1e-6, zero_threshold = o.generalized_schur.zero_threshold,
            deflation = o.generalized_schur.deflation))
    names = fieldnames(StochSimulOptions)
    return solve(StochSimulOptions(; NamedTuple{names}(Tuple(n == :LRE_options ? LRE_options : getfield(options, n) for n in names))...))
end

"""
    matlab_parameter_order(ep)

The order of MATLAB Dynare's vector of estimated parameters (`xparam1`, matlab/estimation/
set_prior.m): shock standard deviations (or variances), measurement-error standard deviations,
shock correlations, measurement-error correlations, then parameters, each group in the order of
the estimated_params block. Returns `perm` with `x_matlab = x_dynarejl[perm]`. newrat loops over
the parameters in order, so its path depends on it.
"""
function matlab_parameter_order(ep)
    group(t) = t in (EstSDShock, EstVarShock) ? 1 :
               t in (EstSDMeasurement, EstVarMeasurement) ? 2 :
               t == EstCorrShock ? 3 :
               t == EstCorrMeasurement ? 4 : 7
    return sortperm(group.(ep.parametertype); alg = MergeSort)
end

"""
    mode_search_workers(context, observations, varobs, f, iperm, ntasks)

The objectives of the parallel finite differences of a posterior mode search and of the Hessian
after it ([`FDWorkers`](@ref)), for `ntasks > 1` tasks; `(nothing, nothing)` for `ntasks <= 1`
(the serial code, with no copy). Task 1 works on `context` itself (with the search's objective `f`,
in MATLAB's parameter order), the others each on their own `deepcopy(context)`, as the parallel
chains of the MCMC; the copies are made once and used by the search and by the Hessian. Returns
`(search, hessian)`: the objectives of newrat (or csminwel), `x -> f(x[iperm])` with the outputs of
[`newrat_objective`](@ref), and minus the log posterior density in Dynare.jl's order. Every
evaluation starts its steady-state computation from `start` (see [`newrat_objective`](@ref)), so
that a point gets the same value in every task.
"""
function mode_search_workers(context, observations, varobs, f, iperm, ntasks::Integer;
                             start = mode_search_steady_state_start(context))
    ntasks > 1 || return nothing, nothing
    # the copies share the context's model functions: load them now, outside the parallel regions
    ensure_model_functions!(context)
    contexts = vcat([context], [deepcopy(context) for _ in 2:ntasks])
    search = FDWorkers(vcat([f], [(g = newrat_objective(c, observations, varobs; steady_state_start = start); x -> g(x[iperm]))
                                  for c in contexts[2:end]]))
    hessian = FDWorkers([bounded_minus_log_posterior(c, observations, varobs, start) for c in contexts])
    return search, hessian
end

"""
    bounded_minus_log_posterior(context, observations, varobs, start)

The objective of the Hessian after a mode search, `θ -> ` minus the log posterior density (`θ` in Dynare.jl's
order), each evaluation starting its steady-state computation from `start`; `Inf` outside the bounds of the mode
search ([`mode_search_bounds`](@ref)), as dsge_likelihood.m (check_bounds_and_definiteness_estimation.m, Dynare 7.2):
as in MATLAB, a mode closer to a bound than the step of the finite differences has a Hessian with infinite
and `NaN` entries, hence no standard deviations.
"""
function bounded_minus_log_posterior(context::Context, observations, varobs, start)
    problem = DSGELogPosteriorDensity(context, observations, varobs)
    lb, ub = mode_search_bounds(context)
    return function (θ)
        (any(θ .< lb) || any(θ .> ub)) && return Inf
        reset_steady_state_start!(context, start)
        return -problem(θ)
    end
end

"""
The default number of parallel tasks of the posterior mode search and its Hessian:
`min(Threads.nthreads(), MODE_SEARCH_MAX_TASKS)`. Measured on the Apple M4 (2026-12-20,
benchmark/estimation_speed): beyond 4 tasks the searches got slower (efficiency cores, and on
Smets-Wouters contention in the BLAS calls of the Kalman filter), up to slower than serially at 8.
"""
const MODE_SEARCH_MAX_TASKS = 4
mode_search_default_ntasks() = min(Threads.nthreads(), MODE_SEARCH_MAX_TASKS)

"""
    with_one_blas_thread(f, parallel)

Runs `f()` with one BLAS thread if `parallel` (several Julia tasks evaluate the objective at the
same time: nested BLAS threads would oversubscribe the cores), as the parallel MCMC does; the BLAS
thread count is restored afterwards.
"""
function with_one_blas_thread(f, parallel::Bool)
    parallel || return f()
    nblas = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    try
        return f()
    finally
        BLAS.set_num_threads(nblas)
    end
end

"""
    posterior_mode_newrat!(context, initialvalue, observations, varobs; options = NewratOptions(),
                           ntasks = mode_search_default_ntasks())

The posterior mode search of `estimation` with `mode_compute = 5` (MATLAB Dynare's default): newrat
from `initialvalue`. The mode, its standard deviations and covariance are stored as
[`posterior_mode!`](@ref) stores them; the covariance is the inverse of the Hessian computed as
MATLAB's hessian.m does ([`dynare_hessian`](@ref)). Also stores the Laplace approximation of the
log marginal data density. With the option `analytic_derivation` ([`set_analytic_derivation!`](@ref)) the gradient, newrat's outer product of
the gradients and the Hessian after the search are analytic.

With `ntasks > 1` (by default when Julia runs on several threads: `min(Threads.nthreads(), 4)`,
[`MODE_SEARCH_MAX_TASKS`](@ref)), the finite differences of
newrat (mr_hessian, mr_gstep) and of the Hessian are evaluated by `ntasks` parallel tasks, each on
its own copy of the context ([`mode_search_workers`](@ref)), with one BLAS thread; the path and
the results are those of the serial search, bit for bit. `ntasks = 1` runs the serial code.
"""
function posterior_mode_newrat!(context, initialvalue, observations, varobs; options = NewratOptions(),
                                ntasks::Integer = mode_search_default_ntasks())
    ep = context.work.estimated_parameters
    start = mode_search_steady_state_start(context)
    f = newrat_objective(context, observations, varobs; steady_state_start = start)
    # newrat runs on the parameters in MATLAB's order
    perm = matlab_parameter_order(ep)
    iperm = invperm(perm)
    f_matlab_order = x -> f(x[iperm])
    bounds = hcat(mode_search_bounds(context)...)[perm, :]
    search, hessian = mode_search_workers(context, observations, varobs, f_matlab_order, iperm, ntasks; start = start)
    return with_one_blas_thread(ntasks > 1) do
        res = newrat(f_matlab_order, Float64.(collect(initialvalue))[perm], bounds, options; workers = search,
                     derivatives = mode_search_derivatives(context, observations, varobs, start, perm; hessian = :opg))
        mode = res.x[iperm]
        (res, posterior_mode_after_search!(context, mode, observations, varobs; workers = hessian,
                                           steady_state_start = start)...)
    end
end

"""
    posterior_mode_csminwel!(context, initialvalue, observations, varobs; options = CsminwelOptions(),
                             ntasks = mode_search_default_ntasks(), rng = MatlabTwister(0))

The posterior mode search of `estimation` with `mode_compute = 4`: csminwel from `initialvalue`,
on the parameters in MATLAB's order (as newrat). The mode, its standard deviations and
covariance (the inverse of MATLAB's hessian.m Hessian, as dynare_estimation_1.m computes it after
csminwel) and the Laplace approximation are stored as for newrat. With `ntasks > 1`, the numerical
gradient ([`numgrad`](@ref)) and the Hessian are evaluated in parallel, as for newrat. With the option
`analytic_derivation` ([`set_analytic_derivation!`](@ref)) both are analytic. `rng`: see [`csminwel1`](@ref).
"""
function posterior_mode_csminwel!(context, initialvalue, observations, varobs; options = CsminwelOptions(),
                                  ntasks::Integer = mode_search_default_ntasks(), rng = MatlabTwister(0))
    ep = context.work.estimated_parameters
    start = mode_search_steady_state_start(context)
    f = newrat_objective(context, observations, varobs; steady_state_start = start)
    perm = matlab_parameter_order(ep)
    iperm = invperm(perm)
    f_matlab_order = x -> f(x[iperm])
    search, hessian = mode_search_workers(context, observations, varobs, f_matlab_order, iperm, ntasks; start = start)
    return with_one_blas_thread(ntasks > 1) do
        derivatives = mode_search_derivatives(context, observations, varobs, start, perm)
        gradient = derivatives === nothing ? nothing : x -> ((g, _, ok) = derivatives(x); (g, !ok))
        res = csminwel1(f_matlab_order, Float64.(collect(initialvalue))[perm], options; workers = search, gradient = gradient, rng = rng)
        mode = res.x[iperm]
        (res, posterior_mode_after_search!(context, mode, observations, varobs; workers = hessian,
                                           steady_state_start = start)...)
    end
end

"""
    posterior_mode_after_search!(context, mode, observations, varobs; workers = nothing,
                                 steady_state_start = mode_search_steady_state_start(context))

After a mode search: the posterior variance (the inverse of MATLAB's hessian.m Hessian of the
objective, `dynare_hessian`; the analytic Hessian with the option `analytic_derivation`), the Laplace approximation, and the results stored as
[`posterior_mode!`](@ref) does. Returns the mode, its standard deviations and covariance. With
`workers` ([`mode_search_workers`](@ref)), the Hessian's evaluations are made in parallel. Every
evaluation starts its steady-state computation from `steady_state_start` (see
[`newrat_objective`](@ref)). With `context.workspaces[:hessian_after_search] = false` (`cova_compute = 0`, or another search follows:
[`estimation_mode_search!`](@ref)) there is no Hessian: standard deviations `NaN`, no covariance, no Laplace approximation.
"""
function posterior_mode_after_search!(context, mode, observations, varobs; workers = nothing,
                                      steady_state_start = mode_search_steady_state_start(context))
    get(context.workspaces, :hessian_after_search, true) || return store_mode_without_hessian!(context, mode)
    results = context.results.model_results[1].estimation
    objective = bounded_minus_log_posterior(context, observations, varobs, steady_state_start)
    # the posterior variance: MATLAB's hessian.m on the objective (newrat.hess = 1, the default)
    invhess = try
        # with the option analytic_derivation, the analytic Hessian
        analytic = current_analytic_derivation(context)
        hess = analytic === nothing ? dynare_hessian(objective, mode; workers = workers) :
               analytic_hessian_at_mode(context, analytic, mode, observations, varobs, steady_state_start)
        if !isposdef(Symmetric((hess + hess') / 2))
            @warn "The Hessian at the end of the posterior mode search is not positive definite: " *
                  "its inverse is not a covariance matrix (MATLAB Dynare reports a NaN Laplace approximation)"
        end
        all(diag(hess) .> 0) ? dynare_inverse_hessian(hess) : inv(hess)
    catch e
        e isa Union{OccbinUnsupportedError, ModelFunctionsError} && rethrow()
        @warn "The Hessian at the end of the posterior mode search could not be inverted: $e"
        fill(NaN, length(mode), length(mode))
    end
    results.marginal_density["LaplaceApproximation"] = laplace_approximation(invhess, objective(mode))
    results.posterior_mode = copy(mode)
    results.posterior_mode_std = [x >= 0 ? sqrt(x) : NaN for x in diag(invhess)]
    results.posterior_mode_covariance = copy(invhess)
    return results.posterior_mode, results.posterior_mode_std, results.posterior_mode_covariance
end
