# SolvOpt, Shor's r-algorithm for the local minimum of a function that needn't be smooth: mode_compute = 101 of estimation, opt_algo = 101
# of osr.
#
# Ported from MATLAB Dynare 7.2 (GPL-3): matlab/optimization/solvopt.m and apprgrdn.m (SolvOpt 1.1, Alexei Kuntsevich and Franz Kappel,
# 1997-2008; Giovanni Lombardo, 2008-2015; Dynare Team, 2015-2025), the case 101 of matlab/optimization/dynare_minimize_objective.m and
# options_.solveopt of matlab/default_option_values.m (Dynare Team).
#
# Only what a call by Dynare can reach is here. Left out: the constraints (`func`, `gradc`), the maximization and the step size given by the
# user (`minimizer_indicator`, -1 in Dynare). With `analytic_derivation` (estimation, osr) and `analytic_jacobian` (GMM) Dynare gives it the
# exact gradient, through matlab/optimization/analytic_gradient_wrapper.m.

"""
Options of SolvOpt, with the defaults of `options_.solveopt` (matlab/default_option_values.m, Dynare 7.2): `tolx` and `tolfun`
(relative changes of the parameters and of the value between two iterations), `maxiter`, `space_dilation`, `lb_gradient_step` (relative step of
the numerical gradient; a step below 2e-10 becomes 2e-10), `verbosity` (-1: silent, 0: warnings, `n > 0`: warnings and
every `n`th iteration).
"""
Base.@kwdef struct SolvoptOptions
    tolx::Float64 = 1e-6
    tolfun::Float64 = 1e-6
    maxiter::Float64 = 15000        # as MATLAB, a number that needn't be an integer (tested by equality)
    space_dilation::Float64 = 2.5
    lb_gradient_step::Float64 = 1e-11
    verbosity::Float64 = 1
end

"""
    solvopt_options_from_optim(optim; silent_optimizer = false, command = "estimation")

The options of SolvOpt with the keys of `optim` that `case 101` of matlab/optimization/dynare_minimize_objective.m reads (Dynare 7.2):
`TolX`, `TolFun`, `MaxIter`, `verbosity`, `SpaceDilation` and `LBGradientStep`. A key MATLAB doesn't know gives a warning, as in
MATLAB. `command` is the name for the messages.
"""
function solvopt_options_from_optim(optim::AbstractString; silent_optimizer::Bool = false, command::AbstractString = "estimation")
    kw = Dict{Symbol, Any}()
    fields = Dict("TolX" => :tolx, "TolFun" => :tolfun, "MaxIter" => :maxiter, "verbosity" => :verbosity,
                  "SpaceDilation" => :space_dilation, "LBGradientStep" => :lb_gradient_step)
    for (key, v) in (isempty(optim) ? Pair{String, Any}[] : read_key_value_string(optim))
        if haskey(fields, key)
            v isa Real || error("$command: optim: the value of $key must be a number (got '$v')")
            kw[fields[key]] = Float64(v)
        else
            @warn "solveopt: Unknown option ($key)!"
        end
    end
    silent_optimizer && (kw[:verbosity] = -1.0)
    return SolvoptOptions(; kw...)
end

"""
Result of SolvOpt: the last point `x` and its value `fval`, the number of iterations, the number of evaluations `fcount`, the exit flag
`retcode` (1: normal termination; -4: no gradient, or a zero one, at the start; -8: zero gradient; -9: `maxiter`; -11 to -14: the
search ended with a warning on its precision; -3: no value; -7: unbounded) and MATLAB's `message`.
"""
struct SolvoptResult
    fval::Float64
    x::Vector{Float64}
    iterations::Int
    fcount::Int
    retcode::Int
    message::String
end

const SOLVOPT_ERROR = "SolvOpt error:"
const SOLVOPT_WARNING = "SolvOpt warning:"
const SOLVOPT_TERMINATION = "SolvOpt: Termination warning:"
const SOLVOPT_END_WARNINGS = ("Premature stop is possible. Try to re-run the routine from the obtained point.",
                              "Result may not provide the optimum. The function apparently has many extremum points.",
                              "Result may be inaccurate in the coordinates. The function is flat at the optimum.",
                              "Result may be inaccurate in a function value. The function is extremely steep at the optimum.")
const SOLVOPT_GRADIENT_WARNING = "The above warning may be reasoned by inaccurate gradient approximation."
const SOLVOPT_NAN = "Function value does not exist (NaN is returned)."
const SOLVOPT_INF = "Function equals infinity at the point."
const SOLVOPT_GRADIENT_NAN = "Gradient does not exist (NaN is returned by <grad>)."
const SOLVOPT_GRADIENT_INF = "Gradient equals infinity at the starting point."
const SOLVOPT_ZERO_GRADIENT = "Gradient is zero at the point, but stopping criteria are not fulfilled."
const SOLVOPT_OTHER_START = "Choose another starting point."

"""
    apprgrdn(f, x, fx, deltax) -> (g, fcount)

Ported from matlab/optimization/apprgrdn.m (Dynare 7.2), for the objective (`obj = 1`): the numerical gradient of `f` at `x`, where its value is
`fx`. The step of element `i` is `deltax[i]*|x[i]|`, a forward difference; one below 2e-10 becomes 2e-10 and the difference central. Where the
value doesn't change the step is multiplied by 10, three times at most.
"""
function apprgrdn(f, x::Vector{Float64}, fx::Float64, deltax::Vector{Float64})
    fcount = 0
    y = copy(x)
    g = fill(NaN, length(x))
    for i in eachindex(x)
        di = abs(x[i])
        di < 5e-15 && (di = 5e-15)
        di = deltax[i]*di
        central = abs(di) < 2e-10
        central && (di = 2e-10*sign(di))
        y[i] = x[i] + di
        fi = f(y)
        fcount += 1
        if fi == fx
            for _ in 1:3
                di *= 10
                y[i] = x[i] + di
                fi = f(y)
                fcount += 1
                fi != fx && break
            end
        end
        g[i] = (fi - fx)/di
        if central
            y[i] = x[i] - di
            fi = f(y)
            fcount += 1
            g[i] = 0.5*(g[i] + (fx - fi)/di)
        end
        y[i] = x[i]
    end
    return g, fcount
end

"""
    solvopt(f, x0, options = SolvoptOptions(); gradient = nothing) -> SolvoptResult

Minimizes `f` from `x0` with SolvOpt. `f(x)` returns the value, or a tuple whose first element is the value (Dynare gives this optimizer the
objective without the penalty that csminwel gets). Ported from matlab/optimization/solvopt.m as called by the case 101 of
matlab/optimization/dynare_minimize_objective.m (Dynare 7.2); see the top of this file for what is left out.

`gradient`: `x -> (g, bad)`, the exact gradient of the options `analytic_derivation` and `analytic_jacobian` (`bad` is not used: `g` alone counts, as in
MATLAB), or `nothing` for numerical gradients ([`apprgrdn`](@ref)). With it, as in MATLAB: the search along a line aims at 3.3 steps instead of 6.3; where it
would end normally, an element of the gradient of 1e-30 or less gives the exit flag -13 ("The function is flat at the optimum."); each gradient but
the first, which comes with the first value, is an evaluation in `fcount`; `lb_gradient_step` only bounds `tolx` from below.

The search is deterministic, but its numerical gradients are differences over steps of 2e-10: the rounding errors of the value, divided by that step, decide
where it goes.

As in MATLAB:
- one parameter is an error (MATLAB: SolvOpt's message, then the error of its caller, which misses the results);
- the last point is returned, even if an earlier one was better;
- `f` may return `Inf` or NaN where the line search goes (the step is then divided by 5.1), but not where a gradient is computed next to the last point: the
  search then stops with the exit flag -4.
"""
function solvopt(f, x0::AbstractVector{<:Real}, options::SolvoptOptions = SolvoptOptions(); gradient = nothing)
    n = length(x0)
    n > 1 || error("SolvOpt error: Argument X has to be a row or column vector of dimension > 1.")
    x = Vector{Float64}(x0)
    n_f_evals = 0
    evaluate(y) = (n_f_evals += 1; Float64(first(f(copy(y)))))
    exact = gradient !== nothing
    n_grad_evals = 0
    differentiate(y, fy, deltax) = exact ? (n_grad_evals += 1; Vector{Float64}(first(gradient(copy(y))))) :
                                   first(apprgrdn(evaluate, y, fy, deltax))
    # options
    tolx = min(max(options.lb_gradient_step*1e2, max(options.tolx, 1e-12)), 1.0)
    tolfun = min(max(options.tolfun, 1e-12), 1.0)
    space_dilation = max(options.space_dilation, 1.5)
    ddx = max(options.lb_gradient_step, 1e-11)
    maxiter = options.maxiter
    warns = options.verbosity != -1
    dispdata = options.verbosity <= 0 ? 0.0 : round(options.verbosity, RoundNearestTiesAway)
    ld = dispdata
    say(lines...) = warns && foreach(println, lines)
    gradient_warning = exact ? () : (SOLVOPT_GRADIENT_WARNING,)
    # constants and counters
    epsnorm, epsnorm2 = 1e-15, 1e-30
    k = 0
    wdef = 1/space_dilation - 1
    ajb = 1 + 0.1/n^2
    ajpp = 20
    ajp = ajpp
    ajs = 1.15
    gnorms = Float64[]
    dq, du20, du10, du03 = 5.1, 2.0, 1.5, 1.05
    kstore = 3
    nsteps = Float64[]
    des = exact ? 3.3 : 6.3        # the steps of a line search
    mxtc = 3
    termx, limxterm = 0, 50
    low_bound = -1 + 1e-4
    zero_grad = n*1e-16
    nzero = 0
    lowxbound = max(tolx, 1e-3)
    lowfbound = tolfun^2
    krerun = 0
    detfr = tolfun*100
    detxr = tolx*10
    warnno = 0
    kflat = 0
    stepvanish = 0
    stopf = false
    kd = 4
    xx = copy(x)
    # (dynare_minimize_objective.m: the first gradient isn't an evaluation of its own)
    result(flag, message) = SolvoptResult(fx, x, k, n_f_evals + max(n_grad_evals - 1, 0), flag, message)
    failure(flag, texts...) = (say(SOLVOPT_ERROR, texts...); result(flag, join((SOLVOPT_ERROR, texts...), " ")))

    # the value and the gradient at the start
    fx = evaluate(x)
    isnan(fx) && return failure(-3, SOLVOPT_NAN, SOLVOPT_OTHER_START)
    isinf(fx) && return failure(-3, SOLVOPT_INF, SOLVOPT_OTHER_START)
    xrec, frec = x, fx
    g = differentiate(x, fx, fill(-ddx, n))
    ng = solvopt_norm(g)
    isnan(ng) && return failure(-4, SOLVOPT_GRADIENT_NAN, SOLVOPT_OTHER_START)
    ng == Inf && return failure(-4, SOLVOPT_GRADIENT_INF, SOLVOPT_OTHER_START)
    ng < zero_grad && return failure(-4, "Gradient equals zero at the starting point.", SOLVOPT_OTHER_START)
    grec, nng = g, ng
    h = -sqrt(tolx)*maximum(abs, x)
    h = -max(1/log(ng + 1.1), abs(h))

    while true    # with a new transformation matrix
        kcheck = 0
        kj = 0
        empty!(nsteps)
        B = Matrix{Float64}(I, n, n)
        fst = fx
        g1 = g
        dx = 0.0
        while true
            k += 1
            kcheck += 1
            laststep = dx
            gamma = 1 + max(ajb^((ajp - kcheck)*n), 2*tolfun)
            gamma = min(gamma, ajs^max(1.0, log10(nng + 1)))
            gt = solvopt_transposed_product(B, g)
            w = wdef
            # a jump over a ravine
            if solvopt_dot(gt./solvopt_norm(gt), g1./solvopt_norm(g1)) < low_bound
                kj == 2 && (xx = x)
                kj == 0 && (kd = 4)
                kj += 1
                w = -0.9
                h *= 2
                if kj > 2*kd
                    kd += 1
                    warnno = 1
                    any(i -> abs(x[i] - xx[i]) < epsnorm*abs(x[i]), 1:n) && say(SOLVOPT_WARNING, "Ravine with a flat bottom is detected.")
                end
            else
                kj = 0
            end
            # dilation
            z = gt .- g1
            nrmz = solvopt_norm(z)
            if nrmz > epsnorm*solvopt_norm(gt)
                z ./= nrmz
                g1 = gt .+ (w*solvopt_dot(z, gt)).*z
                B = B .+ (w.*solvopt_product(B, z)).*z'
            else
                nrmz = 0.0
                g1 = gt
            end
            d1 = solvopt_norm(g1)
            g0 = solvopt_product(B, g1./d1)
            # reset
            if kcheck > 1
                idx = findall(i -> abs(g[i]) > zero_grad, 1:n)
                if !isempty(idx)
                    grbnd = epsnorm*length(idx)^2
                    if all(i -> abs(g1[i]) <= abs(g[i])*grbnd, idx) || nrmz == 0
                        say(SOLVOPT_WARNING, "Normal re-setting of a transformation matrix.")
                        ajp = abs(fst - fx) < abs(fx)*0.01 ? ajp - 10*n : ajpp
                        h = -dx/3
                        k -= 1
                        break
                    end
                end
            end

            # search along g0
            xopt, fopt = x, fx
            k1 = k2 = kc = 0
            ksm = knan = false
            hp = h
            while true
                x1, f1 = x, fx
                x = x .+ hp.*g0
                fx = evaluate(x)
                if fx == -Inf
                    return failure(-7, "Function is unbounded.")
                end
                if isinf(fx) || isnan(fx)
                    text = isnan(fx) ? SOLVOPT_NAN : SOLVOPT_INF
                    say(SOLVOPT_WARNING, text)
                    # not the point without a value
                    x, fx = x1, f1
                    (ksm || kc >= mxtc) && return result(-3, SOLVOPT_WARNING*" "*text)
                    k2 += 1
                    k1 = 0
                    hp /= dq
                    knan = true
                elseif all(i -> abs(x[i] - x1[i]) < abs(x[i])*epsnorm, 1:n)
                    # the step vanishes
                    stepvanish += 1
                    if stepvanish >= 5
                        say(SOLVOPT_TERMINATION, SOLVOPT_END_WARNINGS[4])
                        return result(-14, SOLVOPT_TERMINATION*" "*SOLVOPT_END_WARNINGS[4])
                    end
                    x, fx = x1, f1
                    hp *= 10
                    ksm = true
                elseif -fx < -(gamma^sign(f1))*f1
                    # a smaller step
                    ksm && break
                    k2 += 1
                    k1 = 0
                    hp /= dq
                    x, fx = x1, f1
                    kc >= mxtc && break
                else
                    -fx <= -f1 && break
                    # a larger step
                    k1 += 1
                    k2 > 0 && (kc += 1)
                    k2 = 0
                    if k1 >= 20
                        hp *= du20
                    elseif k1 >= 10
                        hp *= du10
                    elseif k1 >= 3
                        hp *= du03
                    end
                end
            end
            # the next trial step
            dx = solvopt_norm(xopt .- x)
            pushfirst!(nsteps, dx/(abs(h)*solvopt_norm(g0)))
            length(nsteps) > kstore && pop!(nsteps)
            kg = length(nsteps)
            kk = sum(nsteps[i]*(kg + 1 - i) for i in 1:kg)/(kg*(kg + 1)/2)
            if kk > des
                h *= kg == 1 ? kk - des + 1 : sqrt(kk - des + 1)
            elseif kk < des
                h *= sqrt(kk/des)
            end
            stepvanish += ksm

            # gradient
            g = differentiate(x, fx, solvopt_gradient_steps(g0, ddx))
            ng = solvopt_norm(g)
            isnan(ng) && return failure(-4, SOLVOPT_GRADIENT_NAN)
            ng == Inf && return failure(-4, SOLVOPT_GRADIENT_INF)
            if ng < zero_grad
                say(SOLVOPT_WARNING, SOLVOPT_ZERO_GRADIENT)
                ng = zero_grad
            end
            if -fx > -frec
                frec, xrec, grec = fx, x, g
            end
            if ng > zero_grad
                pushfirst!(gnorms, ng)
                length(gnorms) > 10 && pop!(gnorms)
                nng = prod(gnorms)^(1/length(gnorms))
            end
            if k == ld
                println("Iter.# ..... Function ... Step Value ... Gradient Norm ")
                @printf("%5i   %13.5e   %13.5e     %13.5e\n", k, fx, dx, ng)
                ld = k + dispdata
            end

            # stopping criteria
            if kcheck > 5 && !knan && kc < mxtc
                idx = findall(>=(lowxbound), abs.(x))
                if all(i -> abs(xopt[i] - x[i]) <= tolx*abs(x[i]), idx)
                    termx += 1
                    if abs(fx - frec) > detfr*abs(fx) && abs(fx - fopt) <= tolfun*abs(fx) && krerun <= 3
                        # the best point is another one
                        if any(i -> abs(xrec[i] - x[i]) > detxr*abs(x[i]), idx)
                            say(SOLVOPT_WARNING, "Re-run from recorded point.")
                            x, fx, g = xrec, frec, grec
                            ng = solvopt_norm(g)
                            krerun += 1
                            h = -max(dx, detxr*solvopt_norm(x))/krerun
                            warnno = 2
                            break
                        else
                            h *= 10
                        end
                    elseif abs(fx - fopt) <= tolfun*abs(fx) || abs(fx) <= lowfbound || (abs(fx - fopt) <= tolfun && termx >= limxterm)
                        if stopf
                            if dx <= laststep
                                warnno == 1 && ng < sqrt(tolfun) && (warnno = 0)
                                exact && any(z -> abs(z) <= epsnorm2, g) && (warnno = 3)
                                if warnno != 0
                                    texts = (SOLVOPT_TERMINATION, SOLVOPT_END_WARNINGS[warnno], gradient_warning...)
                                    say(texts...)
                                    return result(-warnno - 10, join(texts, " "))
                                end
                                say("SolvOpt: Normal termination.")
                                return result(1, "SolvOpt: Normal termination.")
                            end
                        else
                            stopf = true
                        end
                    elseif dx < 1e-12*max(solvopt_norm(x), 1.0) && termx >= limxterm
                        texts = (SOLVOPT_TERMINATION, SOLVOPT_END_WARNINGS[4], gradient_warning...)
                        say(texts...)
                        x, fx = xrec, frec
                        return result(-14, join(texts, " "))
                    else
                        stopf = false
                    end
                end
            end
            if k == maxiter
                say(SOLVOPT_WARNING, "Iterations limit exceeded.")
                return result(-9, SOLVOPT_WARNING*" Iterations limit exceeded.")
            end

            # zero gradient: back along the last step
            if ng <= zero_grad
                nzero += 1
                say(SOLVOPT_WARNING, SOLVOPT_ZERO_GRADIENT)
                nzero >= 3 && return result(-8, SOLVOPT_WARNING*" "*SOLVOPT_ZERO_GRADIENT)
                g0 = (-h).*g0./2
                for _ in 1:10
                    x = x .+ g0
                    fx = evaluate(x)
                    isinf(fx) && return failure(-3, SOLVOPT_INF)
                    isnan(fx) && return failure(-3, SOLVOPT_NAN)
                    g = differentiate(x, fx, solvopt_gradient_steps(g0, ddx))
                    ng = solvopt_norm(g)
                    ng == Inf && return failure(-4, SOLVOPT_GRADIENT_INF)
                    isnan(ng) && return failure(-4, SOLVOPT_GRADIENT_NAN)
                    ng > zero_grad && break
                end
                if ng <= zero_grad
                    say(SOLVOPT_TERMINATION, SOLVOPT_ZERO_GRADIENT)
                    return result(-8, SOLVOPT_TERMINATION*" "*SOLVOPT_ZERO_GRADIENT)
                end
                h = -dx
                break
            end

            # flat in some directions: these variables are moved
            if abs(fx - fopt) < abs(fopt)*tolfun && kcheck > 5 && ng < 1
                idx = findall(<=(epsnorm2), abs.(g))
                if 1 <= length(idx) <= n/2 && kflat <= 3
                    kflat += 1
                    say(SOLVOPT_WARNING, "The function is flat in certain directions.")
                    warnno = 1
                    x1, fm = copy(x), fx
                    for j in idx
                        y = x[j]
                        f2 = fm
                        x1[j] = y == 0 ? 1.0 : abs(y) < 1 ? sign(y) : y
                        for _ in 1:20
                            x1[j] /= 1.15
                            f1 = evaluate(x1)
                            isfinite(f1) || continue
                            if -f1 > -fm
                                y = x1[j]
                                fm = f1
                            elseif -f2 > -f1
                                break
                            elseif f2 == f1
                                x1[j] /= 1.5
                            end
                            f2 = f1
                        end
                        x1[j] = y
                    end
                    if -fm > -fx
                        gt = differentiate(x1, fm, fill(-ddx, n))
                        ngt = solvopt_norm(gt)
                        if !isnan(ngt) && ngt > epsnorm2
                            say("Trying to recover by shifting insensitive variables.")
                            tolfun /= 5
                            x, g, ng, fx = x1, gt, ngt, fm
                            h = -dx/3
                            break
                        end
                    end
                end
            end
        end
    end
end

# the steps of apprgrdn after a search along g0: against its direction
solvopt_gradient_steps(g0, ddx) = [-ddx*(s == 0 ? 1.0 : sign(s)) for s in g0]

# The linear algebra as plain sums in the order of the elements: with two parameters the points are MATLAB's bit for bit; a rounding
# error in a point changes the numerical gradient by about 1e-6 of the value
solvopt_norm(v) = norm(v)
solvopt_dot(a, b) = foldl((s, i) -> s + a[i]*b[i], eachindex(a, b); init = 0.0)
function solvopt_product(B, v)
    y = zeros(size(B, 1))
    for j in axes(B, 2), i in axes(B, 1)
        y[i] += B[i, j]*v[j]
    end
    return y
end
solvopt_transposed_product(B, v) = [solvopt_dot(view(B, :, j), v) for j in axes(B, 2)]

# the options of the command estimation: the warnings and iterations are printed only with 'verbosity' in optim, as with its other
# optimizers (MATLAB prints them by default)
function estimation_solvopt_options(optim::AbstractString)
    asked = !isempty(optim) && any(p -> p.first == "verbosity", read_key_value_string(optim))
    return solvopt_options_from_optim(optim; silent_optimizer = !asked)
end

"""
    posterior_mode_solvopt!(context, initialvalue, observations, varobs; options = SolvoptOptions(verbosity = -1),
                            ntasks = mode_search_default_ntasks())

The posterior mode search of `estimation` with `mode_compute = 101`: SolvOpt ([`solvopt`](@ref)) from `initialvalue`, on the parameters in
MATLAB's order (as newrat). The value is `Inf` where there is no solution or outside the bounds (dsge_likelihood.m), without a penalty. The
search is serial. With the option `analytic_derivation` ([`set_analytic_derivation!`](@ref)) the gradient and the Hessian are analytic. The mode, its standard deviations and covariance (the inverse of MATLAB's hessian.m Hessian, which
matlab/estimation/dynare_estimation_1.m computes after it as after csminwel, Dynare 7.2) and the Laplace approximation are stored as
for newrat, the Hessian evaluated by `ntasks` parallel tasks.
"""
function posterior_mode_solvopt!(context, initialvalue, observations, varobs; options = SolvoptOptions(verbosity = -1),
                                 ntasks::Integer = mode_search_default_ntasks())
    start = mode_search_steady_state_start(context)
    f = newrat_objective(context, observations, varobs; steady_state_start = start)
    perm = matlab_parameter_order(context.work.estimated_parameters)
    iperm = invperm(perm)
    f_matlab_order = x -> f(x[iperm])
    _, hessian = mode_search_workers(context, observations, varobs, f_matlab_order, iperm, ntasks; start = start)
    return with_one_blas_thread(ntasks > 1) do
        derivatives = mode_search_derivatives(context, observations, varobs, start, perm)
        gradient = derivatives === nothing ? nothing : x -> ((g, _, ok) = derivatives(x); (g, !ok))
        res = solvopt(f_matlab_order, Float64.(collect(initialvalue))[perm], options; gradient = gradient)
        mode = res.x[iperm]
        (res, posterior_mode_after_search!(context, mode, observations, varobs; workers = hessian,
                                           steady_state_start = start)...)
    end
end
