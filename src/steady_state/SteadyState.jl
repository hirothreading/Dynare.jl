using Optim
using Random

# Steady state: the `steady` command and the steady-state computations used by the other
# commands. Ported from matlab/steady.m, matlab/evaluate_steady_state.m,
# matlab/evaluate_steady_state_file.m, matlab/optimization/dynare_solve.m,
# matlab/optimization/trust_region.m, and for ramsey_model matlab/optimal_policy/dyn_ramsey_static.m and
# matlab/optimization/csolve.m, solve1.m and lnsrch1.m (Dynare 7.2), Copyright (C) Dynare Team, GPL-3.

struct DynareSteadyStateComputationFailed <: Exception end
Base.showerror(io::IO, e::DynareSteadyStateComputationFailed) = print(io, """
                                                                      Dynare couldn't compute the steady state.
                                                                      Either there is no solution or the guess values
                                                                      are too far from the solution
                                                                       """)

"""
    DynareSteadyStateError

Raised when the steady state can't be computed or when the values given by a
`steady_state_model` block don't solve the static model. `info` is MATLAB Dynare's
`print_info` code (19: the block doesn't give the steady state, 20: the nonlinear solver
failed, 22: NaN or Inf, 24: a parameter became NaN), `residuals` the static residuals at the
values reached (empty when they couldn't be evaluated) and `names` the equation labels. `info2`
is MATLAB's `info(2)`, a penalty for the optimizers: the sum of the squares of the residuals (19, 20) or of the imaginary parts
of the steady state (21), NaN when there is none.
"""
struct DynareSteadyStateError <: Exception
    message::String
    info::Int
    residuals::Vector{Float64}
    names::Vector{String}
    info2::Float64
end
DynareSteadyStateError(message, info, residuals, names) = DynareSteadyStateError(message, info, residuals, names, NaN)

function Base.showerror(io::IO, e::DynareSteadyStateError)
    print(io, e.message)
    if !isempty(e.residuals)
        print(io, "\nResiduals of the static equations at the values reached (non-zero ones):")
        for (i, r) in enumerate(e.residuals)
            if !(abs(r) < 1e-12)
                label = i <= length(e.names) ? e.names[i] : string(i)
                print(io, "\n  Equation ", i, " (", label, "): ", r)
            end
        end
    end
end

"""
NonLinearSolveAlgos - enumerate

Nonlinear system of equations available algorithms:
- trustregion: trust-region algorithm from NLsolve package
"""
@enum NonLinearSolveAlgos trustregion

"""
HomotopyModes - enumerate
Homotopy modes:
- None
- SimultaneousFixedSteps: move all declared parameters in a fixed number of steps (MATLAB mode 1)
- SingleParameterFixedSteps: move a single parameter in a fixed number of steps (MATLAB mode 2)
- SimultaneousAdaptative: move all declared parameters in a adaptative manner (MATLAB mode 3)
"""
@enum HomotopyModes None SimultaneousFixedSteps SingleParameterFixedSteps SimultaneousAdaptative

const DEFAULT_SOLVE_TOLF = eps()^(1/3)
const DEFAULT_SOLVE_TOLX = eps()^(2/3)

"""
SteadyOptions type: the options of the `steady` command (Dynare 7.2 manual)
    display::Bool - whether to display results [true]
    maxit::Int64 - maximum number of iterations [50]
    tolf::Float64 - tolerance on the residuals [eps^(1/3)]
    tolx::Float64 - tolerance on the change of the solution [eps^(2/3)]
    solve_algo::Int - MATLAB's solve_algo [4]
    homotopy_mode::Int - homotopy mode, 0 (none), 1, 2 or 3 [0]
    homotopy_steps::Int64 - homotopy steps [10]
    homotopy_force_continue::Bool - keep the last successful homotopy point [false]
    nocheck::Bool - don't check the values given by a steady_state_model block [false]
    non_zero::Bool - print only the non-zero residuals [false]
    markowitz::Float64 - accepted (MATLAB uses it only with bytecode) [0.5]
"""
struct SteadyOptions
    display::Bool
    maxit::Int64
    tolf::Float64
    tolx::Float64
    solve_algo::Int
    homotopy_mode::Int
    homotopy_steps::Int64
    homotopy_force_continue::Bool
    nocheck::Bool
    non_zero::Bool
    markowitz::Float64
    function SteadyOptions(options::Dict{String,Any})
        display = true
        maxit = 50
        tolf = DEFAULT_SOLVE_TOLF
        tolx = DEFAULT_SOLVE_TOLX
        solve_algo = 4
        homotopy_mode = 0
        homotopy_steps = 10
        homotopy_force_continue = false
        nocheck = false
        non_zero = false
        markowitz = 0.5
        for (k, v) in pairs(options)
            if k == "noprint"
                display = !(v == true)
            elseif k == "steady.maxit"
                maxit = Int(v)
            elseif k == "solve_tolf"
                tolf = Float64(v)
            elseif k == "solve_tolx"
                tolx = Float64(v)
            elseif k == "solve_algo"
                solve_algo = Int(v)
            elseif k == "homotopy_mode"
                homotopy_mode = Int(v)
            elseif k == "homotopy_steps"
                homotopy_steps = Int(v)
            elseif k == "homotopy_force_continue"
                homotopy_force_continue = (v == true || v == 1)
            elseif k == "steadystate.nocheck"
                nocheck = (v == true)
            elseif k == "steady.non_zero"
                non_zero = (v == true)
            elseif k == "markowitz"
                # MATLAB uses markowitz only with solve_algo=5 and bytecode: no effect here either
                markowitz = Float64(v)
            elseif k == "fsolve_options"
                error("steady: option fsolve_options is not supported by Dynare.jl (it passes options to MATLAB's fsolve)")
            else
                error("steady: option $k is not supported by Dynare.jl")
            end
        end
        check_solve_algo(solve_algo, "STEADY")
        new(display, maxit, tolf, tolx, solve_algo, homotopy_mode, homotopy_steps,
            homotopy_force_continue, nocheck, non_zero, markowitz)
    end
end

"""
    check_solve_algo(solve_algo, command)

Raise an error for the values of `solve_algo` that Dynare.jl can't honour. Supported:
9 and 0 (`trust_region.m` on the whole model; 0 uses it instead of MATLAB's `fsolve`, whose
default algorithm is also a trust-region dogleg); 4, 13, 14 (block decomposition of the model,
then `trust_region.m` block by block); 1, 12 (Newton with line search, as `solve1.m`), 2 (the same
block by block); 6, 7, 8 (Newton, as `newton_solve.m`; 7 and 8 use a direct linear solve instead
of GMRES/BiCGStab).
"""
function check_solve_algo(solve_algo::Int, command::String)
    if solve_algo < 0 || solve_algo > 14
        error("$command: solve_algo must be between 0 and 14")
    elseif solve_algo == 5
        error("DYNARE_SOLVE: option solve_algo must be one of [0:4,6:14] (solve_algo=5 needs the bytecode option, which Dynare.jl doesn't have)")
    elseif solve_algo == 3
        error("$command: solve_algo=3 (csolve) is not available in Dynare.jl; use one of 0, 1, 2, 4, 6, 7, 8, 9, 12, 13, 14")
    elseif solve_algo == 10
        error("$command: solve_algo=10 (LMMCP) is not available for the steady state in Dynare.jl; use one of 0, 1, 2, 4, 6, 7, 8, 9, 12, 13, 14")
    elseif solve_algo == 11
        error("$command: solve_algo=11 (PATH) is not available for the steady state in Dynare.jl; use one of 0, 1, 2, 4, 6, 7, 8, 9, 12, 13, 14")
    end
    return nothing
end

#
# Nonlinear solvers of dynare_solve.m
#

function safe_residuals!(f!, r::AbstractVector{Float64}, x::AbstractVector{Float64})
    try
        f!(r, x)
    catch e
        e isa InterruptException && rethrow()
        fill!(r, NaN)
        return false
    end
    return all(isfinite, r)
end

function safe_jacobian!(j!, J::AbstractMatrix{Float64}, x::AbstractVector{Float64})
    try
        j!(J, x)
    catch e
        e isa InterruptException && rethrow()
        fill!(J, NaN)
        return false
    end
    return all(isfinite, J)
end

# dogleg step of trust_region.m
function dogleg(r::AbstractMatrix{Float64}, b::AbstractVector{Float64},
                d::AbstractVector{Float64}, delta::Float64)
    x = lu(r; check = false) \ b
    qnorm = norm(d .* x)
    qnorm <= delta && return x
    s = (transpose(r) * b) ./ d
    gnorm = norm(s)
    if gnorm > 0
        s = (s ./ gnorm) ./ d
        temp0 = norm(r * s)
        sgnorm = gnorm / (temp0 * temp0)
        if sgnorm < delta
            bnorm = norm(b)
            temp1 = delta / qnorm
            temp2 = sgnorm / delta
            temp0 = bnorm * bnorm * temp2 / (gnorm * qnorm)
            temp0 = temp0 - temp1 * temp2 * temp2 + sqrt((temp0 - temp1)^2 + (1.0 - temp1 * temp1) * (1.0 - temp2 * temp2))
            alpha = temp1 * (1.0 - temp2 * temp2) / temp0
        else
            alpha = 0.0
        end
    else
        alpha = delta / qnorm
        sgnorm = 0.0
    end
    if alpha > 0
        return alpha .* x .+ (1.0 - alpha) * min(sgnorm, delta) .* s
    else
        return min(sgnorm, delta) .* s
    end
end

"""
    trust_region_solve!(f!, j!, x; tolf, tolx, maxit, factor = 1.0)

Port of `matlab/optimization/trust_region.m` (Dynare 7.2) on the whole system. Returns
`(x, errorflag, info)`.
"""
function trust_region_solve!(f!, j!, x::Vector{Float64}; tolf, tolx, maxit, factor = 1.0)
    radiusfactor = 0.5
    actualreductionthreshold = 0.001
    relativereductionthreshold = 0.1
    n = length(x)
    errorflag = true
    iter = 1
    info = 0
    delta = 0.0
    ncsucc = 0
    ncslow = 0
    xinit = copy(x)
    fval = zeros(n)
    fval1 = zeros(n)
    fjac = zeros(n, n)
    (safe_residuals!(f!, fval, x) && safe_jacobian!(j!, fjac, x)) || return (x, errorflag, info)
    fnorm = norm(fval)
    if fnorm < tolf
        return (x, false, -1)
    end
    fjacnorm__ = ones(n)
    xnorm = 0.0
    while iter <= maxit && info == 0
        fjacnorm = [norm(view(fjac, :, j)) for j in 1:n]
        if iter == 1
            fjacnorm__ = copy(fjacnorm)
            fjacnorm__[fjacnorm .< eps(1.0)] .= 1.0
            xnorm = norm(fjacnorm__ .* x)
            delta = xnorm > 0 ? xnorm * factor : factor
        else
            fjacnorm__ = max.(0.1 .* fjacnorm__, fjacnorm)
            xnorm = norm(fjacnorm__ .* x)
        end
        p = dogleg(fjac, fval, fjacnorm__, delta)
        pnorm = norm(fjacnorm__ .* p)
        xx = x .- p
        x0 = copy(x)
        ww = fval .- fjac * p
        if !safe_residuals!(f!, fval1, xx)
            delta *= radiusfactor
            iter += 1
            continue
        end
        fnorm1 = norm(fval1)
        if fnorm1 < tolf
            x .= xx
            errorflag = false
            info = 1
            continue
        end
        actualreduction = fnorm1 < fnorm ? 1.0 - (fnorm1 / fnorm)^2 : -1.0
        tt = norm(ww)
        predictedreduction = tt < fnorm ? 1.0 - (tt / fnorm)^2 : 0.0
        ratio = predictedreduction > 0 ? actualreduction / predictedreduction : 0.0
        if iter == 1
            delta = min(delta, pnorm)
        end
        if ratio < relativereductionthreshold
            ncsucc = 0
            delta *= radiusfactor
        else
            ncsucc += 1
            if abs(ratio - 1.0) < relativereductionthreshold
                delta = pnorm / radiusfactor
            elseif ratio >= radiusfactor || ncsucc > 1
                delta = max(delta, pnorm / radiusfactor)
            end
        end
        if ratio > 1e-4
            x .= xx
            fval .= fval1
            xnorm = norm(fjacnorm__ .* x)
            fnorm = fnorm1
        end
        ncslow += 1
        if actualreduction >= actualreductionthreshold
            ncslow = 0
        end
        iter += 1
        if iter == maxit
            info = 2
            x .= xinit
            continue
        end
        if delta < tolx * xnorm
            info = 3
            x .= xinit
            errorflag = true
            continue
        end
        if tolx > 0 && max(0.1 * delta, pnorm) <= 10 * eps(xnorm) * xnorm
            info = 5
            x .= xinit
            errorflag = true
            continue
        end
        if ncslow == 15
            info = 4
            x .= xinit
            errorflag = true
            continue
        end
        fjac0 = copy(fjac)
        if !safe_jacobian!(j!, fjac, x)
            x .= x0
            fjac .= fjac0
            delta *= radiusfactor
        end
    end
    return (x, errorflag, info)
end

"""
    newton_solve!(f!, j!, x; tolf, tolx, maxit, linesearch)

Newton's method on the whole system; with `linesearch = true` the step is halved until the sum
of squared residuals decreases (as `solve1.m`, solve_algo 1, 2, 12), without line search for
solve_algo 6, 7, 8 (`newton_solve.m`). Stops when `max(abs(f)) < tolf`; fails when the step
becomes smaller than `tolx` (relative) before that.
"""
function newton_solve!(f!, j!, x::Vector{Float64}; tolf, tolx, maxit, linesearch = true)
    n = length(x)
    fval = zeros(n)
    fval1 = zeros(n)
    fjac = zeros(n, n)
    safe_residuals!(f!, fval, x) || return (x, true, 0)
    for iter in 1:maxit
        maximum(abs, fval) < tolf && return (x, false, iter)
        safe_jacobian!(j!, fjac, x) || return (x, true, 0)
        dx = lu(fjac; check = false) \ fval
        all(isfinite, dx) || return (x, true, 0)
        step = 1.0
        f0 = sum(abs2, fval)
        xx = x .- dx
        ok = safe_residuals!(f!, fval1, xx)
        if linesearch
            while (!ok || sum(abs2, fval1) >= f0) && step > 1e-10
                step /= 2
                xx = x .- step .* dx
                ok = safe_residuals!(f!, fval1, xx)
            end
        end
        ok || return (x, true, 0)
        converged_x = maximum(abs.(step .* dx) ./ max.(abs.(x), 1.0)) < tolx
        x .= xx
        fval .= fval1
        if converged_x
            return (x, !(maximum(abs, fval) < tolf), iter)
        end
    end
    return (x, !(maximum(abs, fval) < tolf), maxit)
end

"""
    block_decomposition(S)

Blocks of a square system with sparsity pattern `S` (equations × variables), in the order in
which they can be solved (a maximum matching of equations and variables, then the strongly
connected components of the dependency graph: Dulmage-Mendelsohn's fine decomposition, as MATLAB's
`dmperm`). Returns a vector of `(equations, variables)` or `nothing` if the pattern is structurally
singular.
"""
function block_decomposition(S::AbstractMatrix{Bool})
    n = size(S, 1)
    rows_of = [findall(view(S, :, j)) for j in 1:n]
    cols_of = [findall(view(S, i, :)) for i in 1:n]
    match_col = zeros(Int, n)   # variable -> equation
    match_row = zeros(Int, n)   # equation -> variable
    function augment(i, seen)
        for j in cols_of[i]
            seen[j] && continue
            seen[j] = true
            if match_col[j] == 0 || augment(match_col[j], seen)
                match_col[j] = i
                match_row[i] = j
                return true
            end
        end
        return false
    end
    for i in 1:n
        augment(i, falses(n)) || return nothing
    end
    # equation i depends on equation k when it contains the variable matched to k
    deps = [unique(match_col[j] for j in cols_of[i] if match_col[j] != i) for i in 1:n]
    # Tarjan's strongly connected components: emitted dependencies first
    index = zeros(Int, n); low = zeros(Int, n); onstack = falses(n)
    stack = Int[]; counter = 0
    blocks = Vector{Tuple{Vector{Int},Vector{Int}}}()
    function strongconnect(v)
        counter += 1
        index[v] = counter; low[v] = counter
        push!(stack, v); onstack[v] = true
        for w in deps[v]
            if index[w] == 0
                strongconnect(w)
                low[v] = min(low[v], low[w])
            elseif onstack[w]
                low[v] = min(low[v], index[w])
            end
        end
        if low[v] == index[v]
            eqs = Int[]
            while true
                w = pop!(stack); onstack[w] = false
                push!(eqs, w)
                w == v && break
            end
            sort!(eqs)
            push!(blocks, (eqs, match_row[eqs]))
        end
    end
    for v in 1:n
        index[v] == 0 && strongconnect(v)
    end
    return blocks
end

"""
    block_solve!(f!, j!, x, fjac, solver; tolf, tolx, maxit)

`solve_algo` 2 and 4 of `dynare_solve.m` (Dynare 7.2): the system is split into blocks
(`block_decomposition` of the Jacobian at the start, MATLAB's `dmperm`), solved one after the
other with `trust_region.m` (4) or Newton with line search (2; `solver = :solve1`: `solve1.m`); if the residuals still exceed
`tolf`, the solver runs on the whole system. Returns `(x, errorflag)`.
"""
function block_solve!(f!, j!, x::Vector{Float64}, fjac::Matrix{Float64}, solver::Symbol;
                      tolf, tolx, maxit)
    n = length(x)
    blocks = all(isfinite, fjac) ? block_decomposition(fjac .!= 0) : nothing
    fullsolve(y) = solver == :trust_region ?
        trust_region_solve!(f!, j!, y, tolf = tolf, tolx = tolx, maxit = maxit)[1:2] :
        solver == :solve1 ?
        solve1!(f!, j!, y, tolf = tolf, tolx = tolx, maxit = maxit) :
        newton_solve!(f!, j!, y, tolf = tolf, tolx = tolx, maxit = maxit, linesearch = true)[1:2]
    blocks === nothing && return fullsolve(x)
    rfull = zeros(n)
    Jfull = zeros(n, n)
    for (eqs, vars) in blocks
        fb!(r, xb) = (x[vars] .= xb; f!(rfull, x); r .= view(rfull, eqs); r)
        jb!(J, xb) = (x[vars] .= xb; j!(Jfull, x); J .= view(Jfull, eqs, vars); J)
        xb = x[vars]
        if solver == :trust_region
            xb, errorflag, _ = trust_region_solve!(fb!, jb!, xb, tolf = tolf, tolx = tolx, maxit = maxit)
        elseif solver == :solve1
            xb, errorflag = solve1!(fb!, jb!, xb, tolf = tolf, tolx = tolx, maxit = maxit)
        else
            xb, errorflag, _ = newton_solve!(fb!, jb!, xb, tolf = tolf, tolx = tolx, maxit = maxit, linesearch = true)
        end
        x[vars] .= xb
        errorflag && return (x, true)
    end
    safe_residuals!(f!, rfull, x)
    if !(maximum(abs, rfull; init = 0.0) <= tolf)
        return fullsolve(x)
    end
    return (x, false)
end

"""
    plain_newton_solve!(f!, j!, x; tolf, maxit, complex_model = nothing)

`newton_solve.m` (solve_algo 6, 7, 8; Dynare 7.2): Newton's method without line search; fails
if the start gives non-finite residuals, stops when `max(abs(f)) < tolf`. (MATLAB's 7 and 8
solve the Newton step with GMRES/BiCGStab; Dynare.jl solves it directly.)

With a `complex_model` ([`StaticComplexModel`](@ref)), the iteration goes on in complex
arithmetic when the model's values are complex, as MATLAB's: `newton_solve.m` tests the residuals
for complex values but its test is never reached (lines 71-95 of newton_solve.m test `idNan`
twice), so a complex residual gives a complex step and complex iterates. Returns
`(x, errorflag, errorcode)`, where `x` is a `Vector{ComplexF64}` when the last iterate is complex
(its real part is not written into the argument then; see `evaluate_steady_state!`).
"""
function plain_newton_solve!(f!, j!, x::Vector{Float64}; tolf, maxit, complex_model = nothing)
    complex_model === nothing || return complex_newton_solve!(f!, j!, x, complex_model; tolf = tolf, maxit = maxit)
    n = length(x)
    fvec = zeros(n)
    fjac = zeros(n, n)
    safe_residuals!(f!, fvec, x) || return (x, true, 0)
    safe_jacobian!(j!, fjac, x)
    maximum(abs, fvec; init = 0.0) < tolf && return (x, false, -1)
    for it in 1:maxit
        p = lu(fjac; check = false) \ fvec
        x .-= p
        safe_residuals!(f!, fvec, x)
        safe_jacobian!(j!, fjac, x)
        maximum(abs, fvec; init = 0.0) < tolf && return (x, false, 1)
    end
    return (x, true, 2)
end

# MATLAB stores an array whose imaginary parts are all zero as a real array
narrow_array(v::AbstractArray{<:Real}) = v
narrow_array(v::AbstractArray{<:Complex}) = all(z -> iszero(imag(z)), v) ? real.(v) : v

# newton_solve.m's update_fvec_fjac in MATLAB's arithmetic: the real evaluation (with the
# real-or-NaN fallback of f! and j!) when the iterate is real and no value is complex, the
# evaluation in complex arithmetic otherwise
function newton_values(f!, j!, cm, x::AbstractVector)
    n = length(x)
    if x isa AbstractVector{<:Real}
        fvec = zeros(n)
        fjac = zeros(n, n)
        safe_residuals!(f!, fvec, x)
        safe_jacobian!(j!, fjac, x)
        (any(isnan, fvec) || any(isnan, fjac)) || return fvec, fjac
    end
    fc = try
        complex_residuals(cm, x)
    catch e
        DFunctions.fallback_failure(e) || rethrow()
        fill(complex(NaN), n)
    end
    jc = try
        complex_jacobian(cm, x)
    catch e
        DFunctions.fallback_failure(e) || rethrow()
        fill(complex(NaN), n, n)
    end
    return narrow_array(fc), narrow_array(jc)
end

function complex_newton_solve!(f!, j!, x0::Vector{Float64}, cm; tolf, maxit)
    x = x0
    fvec, fjac = newton_values(f!, j!, cm, x)
    (any(isinf, fvec) || any(isnan, fvec)) && return (x, true, 0)
    maximum(abs, fvec; init = 0.0) < tolf && return (x, false, -1)
    for it in 1:maxit
        p = lu(fjac; check = false) \ fvec
        x = narrow_array(x .- p)
        fvec, fjac = newton_values(f!, j!, cm, x)
        if maximum(abs, fvec; init = 0.0) < tolf
            x isa Vector{Float64} && copyto!(x0, x)
            return (x, false, 1)
        end
    end
    x isa Vector{Float64} && copyto!(x0, x)
    return (x, true, 2)
end

"""
    dynare_solve!(f!, j!, x; solve_algo, maxit, tolf, tolx, randomize_initial_guess = true)

Port of the dispatch of `matlab/optimization/dynare_solve.m` (Dynare 7.2): returns at once
when the start already solves the system (`max(abs(f)) < tolf`); when the start gives
non-finite residuals or Jacobian, tries random starts (`rand*10`, `randn*10`, `-rand*10`) as
MATLAB's `solve_randomize_initial_guess` does (Julia's generator with a fixed seed: the draws
differ from MATLAB's). Returns `(x, errorflag)`. With `complex_model` (a
[`StaticComplexModel`](@ref)), Newton's method of solve_algo 6, 7, 8 continues in complex
arithmetic as MATLAB's, and `x` is a `Vector{ComplexF64}` when its last iterate is complex.
`numerical_jacobian = true` is MATLAB's `options_.jacobian_flag = false` (the Ramsey steady state; `j!`
computes finite differences): the Jacobian at the start is not tested, solve_algo 1, 2 and 12 run
[`solve1!`](@ref), and 7, 8, 13 and 14 raise an error, as in MATLAB.
"""
function dynare_solve!(f!, j!, x::Vector{Float64}; solve_algo = 4, maxit = 50,
                       tolf = DEFAULT_SOLVE_TOLF, tolx = DEFAULT_SOLVE_TOLX,
                       randomize_initial_guess = true, complex_model = nothing,
                       numerical_jacobian = false)
    n = length(x)
    fvec = zeros(n)
    fjac = zeros(n, n)
    okf = safe_residuals!(f!, fvec, x)
    if okf && maximum(abs, fvec; init = 0.0) < tolf
        return (x, false)
    end
    if numerical_jacobian
        # MATLAB's jacobian_flag = false (dynare_solve.m, newton_solve.m)
        solve_algo in (13, 14) &&
            error("DYNARE_SOLVE: option solve_algo=$solve_algo needs computed Jacobian (it is not available for the steady state of a ramsey_model, in MATLAB either)")
        solve_algo in (7, 8) &&
            error("DYNARE_SOLVE: option solve_algo=$solve_algo needs a sparse Jacobian (it is not available for the steady state of a ramsey_model, in MATLAB either)")
    end
    okj = okf && safe_jacobian!(j!, fjac, x)
    # only the residuals of the start values are tested when the Jacobian is numerical
    numerical_jacobian && (okj = okf)
    if randomize_initial_guess && !(okf && okj)
        idx = any(!iszero, x) ? findall(!iszero, x) : collect(1:n)
        in0 = length(idx)
        rng = MersenneTwister(1)
        wrong = true
        for draw in (() -> rand(rng, in0) .* 10, () -> randn(rng, in0) .* 10, () -> -rand(rng, in0) .* 10)
            tentative = 0
            while wrong && tentative <= in0 * 10
                tentative += 1
                x[idx] .= draw()
                wrong = !(safe_residuals!(f!, fvec, x) && (safe_jacobian!(j!, fjac, x) || numerical_jacobian))
            end
            wrong || break
        end
        numerical_jacobian && wrong && return (x, true)
    end
    if solve_algo in (0, 9)
        x, errorflag, _ = trust_region_solve!(f!, j!, x, tolf = tolf, tolx = tolx, maxit = maxit)
    elseif solve_algo in (4, 13, 14)
        x, errorflag = block_solve!(f!, j!, x, fjac, :trust_region, tolf = tolf, tolx = tolx, maxit = maxit)
    elseif solve_algo == 2
        x, errorflag = block_solve!(f!, j!, x, fjac, numerical_jacobian ? :solve1 : :newton, tolf = tolf, tolx = tolx, maxit = maxit)
    elseif solve_algo in (1, 12) && numerical_jacobian
        x, errorflag = solve1!(f!, j!, x, tolf = tolf, tolx = tolx, maxit = maxit)
    elseif solve_algo in (1, 12)
        x, errorflag, _ = newton_solve!(f!, j!, x, tolf = tolf, tolx = tolx, maxit = maxit, linesearch = true)
    elseif solve_algo in (6, 7, 8)
        x, errorflag, _ = plain_newton_solve!(f!, j!, x, tolf = tolf, maxit = maxit, complex_model = complex_model)
    else
        check_solve_algo(solve_algo, "DYNARE_SOLVE")
    end
    # dynare_solve.m with solve_algo=4: a final check on max(abs(f)) (fsolve: same test)
    if !errorflag && solve_algo in (0, 4, 13, 14)
        safe_residuals!(f!, fvec, x)
        errorflag = !(maximum(abs, fvec) <= tolf) && !(norm(fvec) < tolf)
    end
    return (x, errorflag)
end

#
# Static model
#

"""
    static_residual_function(context, exogenous, params) -> (f!, j!)

The residuals `f!(r, y)` and the Jacobian `j!(J, y)` of the static model, as the solvers of
`dynare_solve.m` evaluate MATLAB's `static_resid`/`static_g1`. When the real evaluation raises a
`DomainError` (`log` or a power of a negative number, ...), the model is evaluated in MATLAB's
complex arithmetic (`DFunctions.static_resid_real_or_nan!`): a value whose imaginary part is zero
is used, a complex one becomes `NaN`. For `trust_region.m` (solve_algo 0, 4, 9, 13, 14), the only
solvers that test the values, a complex residual or Jacobian and a `NaN` are the same failure
(trust_region.m lines 113, 167, 277). Newton's method of solve_algo 6, 7, 8 continues in complex
arithmetic: see [`StaticComplexModel`](@ref).
"""
function static_residual_function(context::Context, exogenous::AbstractVector{Float64},
                                  params::Vector{Float64})
    ensure_model_functions!(context)
    ws = StaticWs(context)
    T = ws.temporary_values
    xs = Vector{Float64}(exogenous)
    function f!(r, y)
        try
            DFunctions.static!(T, r, y, xs, params)
        catch e
            e isa DomainError || rethrow()
            DFunctions.static_resid_real_or_nan!(T, r, y, xs, params)
        end
        return r
    end
    function j!(J, y)
        A = ws.derivatives[1]
        yv = Vector{Float64}(y)
        try
            DFunctions.static_derivatives!(T, A, yv, xs, params)
        catch e
            e isa DomainError || rethrow()
            DFunctions.static_derivatives_real_or_nan!(T, nonzeros(A), yv, xs, params)
        end
        J .= A
        return J
    end
    return f!, j!
end

"""
    StaticComplexModel(context, exogenous, params)

The static model in MATLAB's complex arithmetic (`DFunctions.complex_static_resid!`,
`DFunctions.complex_static_derivatives!`), for the solvers that continue with complex values
(Newton's method of `newton_solve.m`, solve_algo 6, 7, 8): `residuals(cm, y)` and
`jacobian(cm, y)` return complex arrays (`y` real or complex).
"""
struct StaticComplexModel
    tlen::Int
    xs::Vector{Float64}
    params::Vector{Float64}
    pattern::SparseMatrixCSC{Float64,Int}
end

function StaticComplexModel(context::Context, exogenous::AbstractVector{<:Real}, params::AbstractVector{<:Real})
    ws = StaticWs(context)
    return StaticComplexModel(length(ws.temporary_values), Vector{Float64}(exogenous), Vector{Float64}(params),
                              copy(ws.derivatives[1]))
end

function complex_residuals(cm::StaticComplexModel, y::AbstractVector)
    r = zeros(ComplexF64, size(cm.pattern, 1))
    DFunctions.complex_static_resid!(zeros(ComplexF64, cm.tlen), r, y, cm.xs, cm.params)
    return r
end

function complex_jacobian(cm::StaticComplexModel, y::AbstractVector)
    P = cm.pattern
    nz = zeros(ComplexF64, nnz(P))
    DFunctions.complex_static_derivatives!(zeros(ComplexF64, cm.tlen), nz, y, cm.xs, cm.params)
    return Matrix(SparseMatrixCSC(size(P, 1), size(P, 2), copy(P.colptr), copy(rowvals(P)), nz))
end

"""
    static_residuals(context, endogenous, exogenous, params)

Residuals of the static model (all equations, auxiliary ones included), as MATLAB's
`evaluate_static_model.m` computes them: when the real evaluation raises a `DomainError`, the
model is evaluated in MATLAB's complex arithmetic, and the result is a `Vector{ComplexF64}` if an
imaginary part is not zero (MATLAB returns complex residuals there), real otherwise. `NaN` where
the evaluation fails.
"""
function static_residuals(context::Context, endogenous::AbstractVector{<:Real},
                          exogenous::AbstractVector{<:Real}, params::AbstractVector{<:Real})
    ensure_model_functions!(context)
    ws = StaticWs(context)
    y = Vector{Float64}(endogenous)
    xs = Vector{Float64}(exogenous)
    p = Vector{Float64}(params)
    r = zeros(equation_nbr(context))
    try
        DFunctions.static!(ws.temporary_values, r, y, xs, p)
    catch e
        e isa InterruptException && rethrow()
        if e isa DomainError
            rc = try
                complex_residuals(StaticComplexModel(context, xs, p), y)
            catch e2
                DFunctions.fallback_failure(e2) || rethrow()
                nothing
            end
            rc === nothing && return fill!(r, NaN)
            return all(z -> iszero(imag(z)), rc) ? real.(rc) : rc
        end
        fill!(r, NaN)
    end
    return r
end

# the residuals stored in a DynareSteadyStateError: NaN for a complex residual
steady_error_residuals(r::AbstractVector{<:Real}) = Vector{Float64}(r)
steady_error_residuals(r::AbstractVector) = DFunctions.real_or_nan!(zeros(length(r)), r)

"""
    steadystate_flag(context)

MATLAB's `options_.steadystate_flag`: 2 if the model has a `steady_state_model` block,
1 if a MATLAB `<model>_steadystate.m` file is next to the `.mod` file, otherwise 0.
"""
function steadystate_flag(context::Context)
    context.modfileinfo.has_steadystate_file && return 2
    # the file test is made once (the path is relative to the directory of the dynare call)
    has_file = get!(context.workspaces, :steadystate_m_file) do
        isfile(context.modfileinfo.modfilepath * "_steadystate.m")
    end
    return has_file ? 1 : 0
end

function external_steadystate_file_error(context::Context)
    f = basename(context.modfileinfo.modfilepath) * "_steadystate.m"
    error("The model has a MATLAB steady-state file ($f) next to the .mod file. " *
          "Dynare.jl can't run MATLAB code: convert it to a steady_state_model block " *
          "in the .mod file (or remove the file to let Dynare.jl solve the steady state numerically).")
end

"""
    evaluate_steady_state_file!(context, ys, exogenous, params; check_flag, tolf)

Port of `matlab/evaluate_steady_state_file.m` for a `steady_state_model` block (Dynare 7.2):
the block overwrites the variables and the parameters it assigns (computed in order, with the
current parameters); every other variable keeps its value in `ys` (the start value); the
auxiliary variables are completed; with `check_flag`, `max(abs(residuals)) > tolf` raises an
error (MATLAB's info 19). `ys` and `params` are modified in place. When the block's real
evaluation raises a `DomainError` (the log or a non-integer power of a negative number), it is
evaluated in MATLAB's complex arithmetic, as MATLAB does: complex parameters are MATLAB's error 23,
the residual check is made at the complex steady state, and the steady state is its real part when
the imaginary parts have a sum of squares below 1e-7 (evaluate_steady_state.m, lines 473-481;
otherwise error 21).
"""
function evaluate_steady_state_file!(context::Context, ys::Vector{Float64},
                                     exogenous::Vector{Float64}, params::Vector{Float64};
                                     check_flag = true, tolf = DEFAULT_SOLVE_TOLF)
    ensure_model_functions!(context)
    params1 = copy(params)
    # the block in MATLAB's complex arithmetic, when its real evaluation raises a DomainError (from
    # the start values: the real evaluation may have overwritten some of them)
    ys0 = copy(ys)
    ysc = nothing
    try
        DFunctions.steady_state!(ys, exogenous, params1)
    catch e
        e isa InterruptException && rethrow()
        if e isa DomainError
            ysc = complex.(ys0)
            pc = complex.(params)
            try
                DFunctions.complex_steady_state!(ysc, exogenous, pc)
            catch e2
                DFunctions.fallback_failure(e2) || rethrow()
                ysc = nothing
            end
            if ysc !== nothing
                # evaluate_steady_state_file.m, line 78: complex parameters set by the block, info 23
                any(z -> !iszero(imag(z)), pc) &&
                    throw(DynareSteadyStateError("Some updated params contain imaginary parts", 23, Float64[], String[]))
                params1 .= real.(pc)
            end
        end
        ysc === nothing &&
            throw(DynareSteadyStateError("The steadystate file did not compute the steady state " *
                                         "(the steady_state_model block raised $(typeof(e)))", 19,
                                         Float64[], String[]))
    end
    if ysc !== nothing
        return complex_steady_state_file!(context, ys, ysc, exogenous, params, params1; check_flag = check_flag, tolf = tolf)
    end
    newnan = findall(i -> !isnan(params[i]) && isnan(params1[i]), eachindex(params))
    if !isempty(newnan)
        throw(DynareSteadyStateError("The steady_state_model block sets parameter(s) to NaN: " *
                                     join(get_parameter(context.symboltable)[newnan], ", "),
                                     24, Float64[], String[]))
    end
    copyto!(params, params1)
    context.modfileinfo.has_auxiliary_variables &&
        DFunctions.static_auxiliary_variables!(ys, exogenous, params)
    if check_flag
        r = static_residuals(context, ys, exogenous, params)
        if !all(isfinite, r)
            throw(DynareSteadyStateError("The steady state has NaNs or Inf", 22, steady_error_residuals(r),
                                         equation_labels(context)))
        elseif maximum(abs, r; init = 0.0) > tolf
            throw(DynareSteadyStateError("The steadystate file did not compute the steady state", 19, steady_error_residuals(r),
                                         equation_labels(context), sum(abs2, r)))
        end
    end
    return ys
end

# evaluate_steady_state_file.m and evaluate_steady_state.m (Dynare 7.2) when the steady_state_model
# block is complex in MATLAB's arithmetic (`ysc`): auxiliary variables, the residual check at the
# complex steady state (max(abs(residuals)) > tolf: info 19; NaN: info 22), then lines 473-481 of
# evaluate_steady_state.m: the real part if the imaginary parts have a sum of squares below 1e-7,
# info 21 otherwise
function complex_steady_state_file!(context::Context, ys::Vector{Float64}, ysc::Vector{ComplexF64},
                                    exogenous::Vector{Float64}, params::Vector{Float64},
                                    params1::Vector{Float64}; check_flag = true, tolf = DEFAULT_SOLVE_TOLF)
    newnan = findall(i -> !isnan(params[i]) && isnan(params1[i]), eachindex(params))
    if !isempty(newnan)
        throw(DynareSteadyStateError("The steady_state_model block sets parameter(s) to NaN: " *
                                     join(get_parameter(context.symboltable)[newnan], ", "),
                                     24, Float64[], String[]))
    end
    copyto!(params, params1)
    context.modfileinfo.has_auxiliary_variables &&
        DFunctions.complex_static_auxiliary_variables!(ysc, exogenous, params)
    if check_flag
        r = try
            narrow_array(complex_residuals(StaticComplexModel(context, exogenous, params), ysc))
        catch e
            DFunctions.fallback_failure(e) || rethrow()
            fill(NaN, length(ysc))
        end
        if !all(isfinite, r)
            throw(DynareSteadyStateError("The steady state has NaNs or Inf", 22, steady_error_residuals(r),
                                         equation_labels(context)))
        elseif maximum(abs, r; init = 0.0) > tolf
            throw(DynareSteadyStateError("The steadystate file did not compute the steady state", 19, steady_error_residuals(r),
                                         equation_labels(context), sum(abs2, r)))
        end
    end
    imag_ssr = sum(z -> imag(z)^2, ysc)
    ys .= real.(ysc)
    imag_ssr < 1e-7 ||
        throw(DynareSteadyStateError(@sprintf("The steady state is complex (the sum of square residuals of imaginary parts of the steady state is %5.4f)", imag_ssr),
                                     21, Float64[], String[], imag_ssr))
    return ys
end

"""
    equation_labels(context)

The `name` tag of each equation of the model block (the equation number when there is none),
read from the preprocessor's JSON file.
"""
function equation_labels(context::Context)
    haskey(context.workspaces, :equation_labels) && return context.workspaces[:equation_labels]::Vector{String}
    n = context.models[1].endogenous_nbr
    labels = [string(i) for i in 1:n]
    try
        modeljson = parseJSON(context.modfileinfo.modfilepath)
        for (i, eq) in enumerate(modeljson["model"])
            i > n && break
            tags = get(eq, "tags", nothing)
            if tags isa AbstractDict && haskey(tags, "name")
                labels[i] = string(tags["name"])
            end
        end
    catch
    end
    context.workspaces[:equation_labels] = labels
    return labels
end

"""
    evaluate_steady_state!(context, ys, exogenous, params; check_flag, tolf, tolx, maxit, solve_algo)

Port of `matlab/evaluate_steady_state.m` (Dynare 7.2): with `ramsey_model`,
[`evaluate_ramsey_steady_state!`](@ref); with a
`steady_state_model` block, `evaluate_steady_state_file!`; with an external MATLAB file, an
error; otherwise the numerical solution of the static model from `ys` (`dynare_solve`).
Returns the steady state (a new vector); `params` is updated by a block that sets parameters.
"""
function evaluate_steady_state!(context::Context, ys::AbstractVector{<:Real},
                                exogenous::AbstractVector{<:Real}, params::Vector{Float64};
                                check_flag = true, tolf = DEFAULT_SOLVE_TOLF,
                                tolx = DEFAULT_SOLVE_TOLX, maxit = 50, solve_algo = 4)
    ensure_model_functions!(context)
    ys1 = Vector{Float64}(ys)
    xs = Vector{Float64}(exogenous)
    context.modfileinfo.has_ramsey_model &&
        return evaluate_ramsey_steady_state!(context, ys1, xs, params, check_flag = check_flag, tolf = tolf,
                                             tolx = tolx, solve_algo = solve_algo)
    flag = steadystate_flag(context)
    if flag == 2
        # (with discretionary_policy the model has fewer equations than variables: nothing to solve for, MATLAB's behaviour)
        if !check_flag || block_is_complete(context) || is_discretionary_policy(context)
            return evaluate_steady_state_file!(context, ys1, xs, params, check_flag = check_flag, tolf = tolf)
        else
            # Dynare.jl feature (MATLAB raises an error): partial block, the other variables
            # are solved numerically
            return solve_partial_block!(context, ys1, xs, params, tolf = tolf, maxit = maxit)
        end
    elseif flag == 1
        external_steadystate_file_error(context)
    end
    is_discretionary_policy(context) && return discretionary_policy_steady_state(context, ys1, xs, params, tolf)
    f!, j! = static_residual_function(context, xs, params)
    # Newton's method of newton_solve.m (solve_algo 6, 7, 8) continues in MATLAB's complex arithmetic
    cm = solve_algo in (6, 7, 8) ? StaticComplexModel(context, xs, params) : nothing
    ys1, errorflag = dynare_solve!(f!, j!, ys1, solve_algo = solve_algo, maxit = maxit, tolf = tolf, tolx = tolx,
                                   complex_model = cm)
    imag_ssr = 0.0
    if ys1 isa AbstractVector{<:Complex}
        # evaluate_steady_state.m (lines 473-481): a complex steady state whose imaginary parts
        # have a sum of squares below 1e-7 is replaced by its real part, otherwise info 21
        # (tested after the solver's failure, info 20)
        imag_ssr = sum(abs2, imag.(ys1))
        ys1 = real.(ys1)
    end
    r = static_residuals(context, ys1, xs, params)
    if errorflag
        ssr = sum(abs2, r)
        throw(DynareSteadyStateError(@sprintf("Impossible to find the steady state (the sum of squared residuals of the static equations is %5.4f). Either the model doesn't have a steady state, there are an infinity of steady states, or the guess values are too far from the solution", ssr),
                                     20, steady_error_residuals(r), equation_labels(context), ssr))
    elseif imag_ssr >= 1e-7
        throw(DynareSteadyStateError(@sprintf("The steady state is complex (the sum of square residuals of imaginary parts of the steady state is %5.4f)", imag_ssr),
                                     21, steady_error_residuals(r), equation_labels(context), imag_ssr))
    elseif !all(isfinite, ys1)
        throw(DynareSteadyStateError("The steady state has NaNs or Inf", 22, steady_error_residuals(r), equation_labels(context)))
    end
    return ys1
end

"""
    evaluate_steady_state!(endogenous, exogenous, params)

Evaluate the `steady_state_model` block (the generated `steady_state!` function) in place.
"""
function evaluate_steady_state!(
    endogenous::Vector{<: Real},
    exogenous::Vector{<: Real},
    params::AbstractVector{<: Real},
)
    DFunctions.steady_state!(
        endogenous,
        exogenous,
        params,
    )
end

function set_or_zero!(x, a, n)
    resize!(x, n)
    if !isempty(a)
        copyto!(x,a)
    else
        fill!(x, 0.0)
    end
end

"""
    current_steady_state(context)

MATLAB's `oo_.steady_state` and `oo_.exo_steady_state`: the terminal side when an `endval`
block was given, the initial side otherwise (the values of the last `initval`/`endval` block, or
the last steady state computed). Zero vectors when nothing was set.
"""
function current_steady_state(context::Context)
    m = context.models[1]
    trends = context.results.model_results[1].trends
    if context.modfileinfo.has_endval
        ys = trends.endogenous_terminal_steady_state
        xs = trends.exogenous_terminal_steady_state
    else
        ys = trends.endogenous_steady_state
        xs = trends.exogenous_steady_state
    end
    ys1 = isempty(ys) ? zeros(m.endogenous_nbr) : Vector{Float64}(ys)
    xs1 = isempty(xs) ? zeros(m.exogenous_nbr) : Vector{Float64}(xs)
    return ys1, xs1
end

"""
    steadystate!(; context=context, display=true, maxit=50, nocheck=false, tolf=eps^(1/3),
                 tolx=eps^(2/3), solve_algo=4, homotopy_mode=0, homotopy_steps=10,
                 homotopy_force_continue=false)

Compute the steady state as MATLAB Dynare 7.2's `steady` command (`matlab/steady.m`).

# Keyword arguments
 - `context::Context=context`: context in which the steady state is computed
 - `display::Bool=true`: whether to display the results
 - `homotopy_mode::Int=0`: 0 (none), 1, 2 or 3 (needs a `homotopy_setup` block)
 - `homotopy_steps::Int=10`: number of homotopy steps (mode 3: maximum number of attempts)
 - `homotopy_force_continue::Bool=false`: continue from the last successful homotopy point
 - `maxit::Int=50` maximum number of iterations
 - `nocheck::Bool=false`: don't check that the values of a `steady_state_model` block solve the
   static model (the numerical solver still runs when there is no block)
 - `solve_algo::Int=4`: nonlinear solver (see `check_solve_algo`)
 - `tolf::Float64=eps^(1/3)`: tolerance on the residuals
 - `tolx::Float64=eps^(2/3)`: tolerance on the change of the solution

With an `endval` block, `steady` computes the terminal steady state (MATLAB's `oo_.steady_state`
after `endval`); the initial one is the steady state (or the values) that was current when the
`endval` block was read. When an `initval` block comes after the `endval` block (a Dynare.jl
idiom), both are computed.
"""
function steadystate!(; context::Context=context,
                      display = true,
                      homotopy_mode = 0,
                      homotopy_steps = 10,
                      homotopy_force_continue = false,
                      maxit = 50,
                      linear_solve_algo = nothing,
                      method = nothing,
                      nocheck = false,
                      nonlinear_solve_algo = nothing,
                      show_trace = false,
                      solve_algo = 4,
                      tolf = DEFAULT_SOLVE_TOLF,
                      tolx = DEFAULT_SOLVE_TOLX
                      )
    homotopy_mode isa HomotopyModes && (homotopy_mode = Int(homotopy_mode))
    modfileinfo = context.modfileinfo
    trends = context.results.model_results[1].trends
    m = context.models[1]
    work = context.work
    check_solve_algo(Int(solve_algo), "STEADY")
    if !(homotopy_mode in (0, 1, 2, 3))
        error("STEADY: invalid value for homotopy_mode option")
    end
    if homotopy_mode != 0
        isempty(work.homotopy_setup) &&
            error("STEADY: a homotopy_setup block must be present when the homotopy_mode option is specified")
        steadystate_flag(context) != 0 &&
            error("STEADY: Can't use homotopy when providing a steady state external file")
    end
    kwargs = (maxit = maxit, tolf = tolf, tolx = tolx, solve_algo = Int(solve_algo),
              check_flag = !nocheck)
    if !isnothing(method) || !isnothing(nonlinear_solve_algo)
        # former keyword interface: solve with NonlinearSolve
        compute_steady_state!(context, maxit = maxit, nocheck = nocheck,
                              linear_solve_algo = linear_solve_algo,
                              method = isnothing(method) ? TrustRegion() : method,
                              nonlinear_solve_algo = isnothing(nonlinear_solve_algo) ? "NonlinearSolve" : nonlinear_solve_algo,
                              show_trace = show_trace, tolf = tolf, tolx = tolx)
    else
        if modfileinfo.has_endval
            # terminal side (MATLAB's oo_.steady_state after endval)
            ys, xs = current_steady_state(context)
            if homotopy_mode != 0
                ys = homotopy_steady!(context, homotopy_mode, homotopy_steps, ys, xs;
                                      force_continue = homotopy_force_continue, kwargs...)
            end
            ys = steady_state_command_value(context, ys, xs; kwargs...)
            trends.endogenous_terminal_steady_state = ys
            trends.exogenous_terminal_steady_state = xs
            if modfileinfo.initval_is_reset
                # initval block after the endval block: compute the initial side too
                ys0 = isempty(trends.endogenous_steady_state) ? zeros(m.endogenous_nbr) : Vector{Float64}(trends.endogenous_steady_state)
                xs0 = Vector{Float64}(trends.exogenous_steady_state)
                trends.endogenous_steady_state = steady_state_command_value(context, ys0, xs0; kwargs...)
            end
        else
            ys, xs = current_steady_state(context)
            if homotopy_mode != 0
                ys = homotopy_steady!(context, homotopy_mode, homotopy_steps, ys, xs;
                                      force_continue = homotopy_force_continue, kwargs...)
            end
            trends.endogenous_steady_state = steady_state_command_value(context, ys, xs; kwargs...)
            trends.exogenous_steady_state = xs
        end
        modfileinfo.initval_is_reset = false
    end
    if display
        if !modfileinfo.has_endval || isempty(trends.endogenous_terminal_steady_state)
            steadystate_display(trends.endogenous_steady_state, context)
        else
            steadystate_display(trends.endogenous_terminal_steady_state, context)
        end
    end
    return nothing
end

# the steady state for the `steady` command
function steady_state_command_value(context::Context, ys::Vector{Float64}, xs::Vector{Float64};
                                    check_flag = true, tolf = DEFAULT_SOLVE_TOLF,
                                    tolx = DEFAULT_SOLVE_TOLX, maxit = 50, solve_algo = 4)
    ensure_model_functions!(context)
    if context.modfileinfo.has_ramsey_model
        warn_unused_ramsey_options(context, maxit, tolx, solve_algo)
        # the steady state of the steady command is a new start (compute_steady_state!)
        delete!(context.workspaces, :ramsey_start)
        delete!(context.workspaces, :ramsey_terminal_start)
    end
    if context.models[1].exogenous_deterministic_nbr > 0
        context.modfileinfo.has_endval &&
            error("steady: varexo_det with an endval block is not supported by Dynare.jl yet")
        # the static functions take the deterministic exogenous variables after the others
        xs = exogenous_with_det(context, xs)
    end
    return evaluate_steady_state!(context, ys, xs, context.work.params,
                                  check_flag = check_flag, tolf = tolf, tolx = tolx,
                                  maxit = maxit, solve_algo = solve_algo)
end

# options of steady that MATLAB reads into options_ but doesn't use for a ramsey_model
function warn_unused_ramsey_options(context::Context, maxit, tolx, solve_algo)
    maxit == 50 ||
        @warn "steady: the option maxit has no effect with ramsey_model, as in MATLAB Dynare (the limit is $RAMSEY_MAXIT iterations)"
    if steadystate_flag(context) == 2 && length(context.modfileinfo.ramsey_instruments) == 1
        solve_algo == 4 ||
            @warn "steady: the option solve_algo has no effect with ramsey_model, a steady_state_model block and one instrument, as in MATLAB Dynare (csolve is used)"
        tolx == DEFAULT_SOLVE_TOLX ||
            @warn "steady: the option tolx has no effect with ramsey_model, a steady_state_model block and one instrument, as in MATLAB Dynare (csolve is used)"
    end
    return nothing
end

function steady_!(context, field::Dict{String, Any})
    # MATLAB's line options_.solve_algo = ...; in the .mod file (set_solver_option!) holds for steady too
    if haskey(get(context.workspaces, :native_solver_options, Dict{String,Any}()), "solve_algo") &&
       !haskey(get(field, "options", Dict{String,Any}()), "solve_algo")
        error("steady: after a line options_.solve_algo = ...; give the option solve_algo to steady (Dynare.jl reads that line for the perfect foresight solver only)")
    end
    options = SteadyOptions(persistent_noprint!(context, get(field, "options", Dict{String,Any}())))
    # MATLAB's steady writes its options into options_ for the rest of the run
    context.workspaces[:steady_options] = options
    steadystate!(context = context,
                 display = options.display,
                 homotopy_mode = options.homotopy_mode,
                 homotopy_steps = options.homotopy_steps,
                 homotopy_force_continue = options.homotopy_force_continue,
                 maxit = options.maxit,
                 nocheck = options.nocheck,
                 solve_algo = options.solve_algo,
                 tolf = options.tolf,
                 tolx = options.tolx
                 )
    return nothing
end

# options_.solve_tolf after the last steady command
current_solve_tolf(context::Context) =
    haskey(context.workspaces, :steady_options) ? (context.workspaces[:steady_options]::SteadyOptions).tolf : DEFAULT_SOLVE_TOLF

# options_.steadystate.nocheck after the last steady command: MATLAB's `steady(nocheck)` sets it for
# the rest of the run, so the later evaluations of a steady_state_model block (stoch_simul's
# resol.m, the smoother's and the estimation's evaluate_steady_state.m) don't check the residuals
# either (models with a unit root and a drift, whose static model has no solution)
current_steady_nocheck(context::Context) =
    haskey(context.workspaces, :steady_options) && (context.workspaces[:steady_options]::SteadyOptions).nocheck

"""
    block_is_complete(context)

true when the `steady_state_model` block assigns every original endogenous variable (the
auxiliary variables are computed from them).
"""
function block_is_complete(context::Context)
    assigned = context.work.analytical_steadystate_variables
    return all(i -> i in assigned, 1:context.models[1].original_endogenous_nbr)
end

"""
    solve_partial_block!(context, ys, exogenous, params; tolf, maxit)

A `steady_state_model` block that doesn't assign every endogenous variable (a Dynare.jl feature;
MATLAB Dynare 7.2 only evaluates such a block and raises an error when the residuals exceed
`tolf`): the unassigned variables are solved numerically from their start values (`initval`),
the block being evaluated again at each iterate, so that the variables it assigns stay
consistent with the unassigned ones. The parameters the block sets are set as by
`evaluate_steady_state_file!`. The residuals of all static equations are brought below `tolf`
(max-abs) by a Levenberg-Marquardt iteration on the unassigned variables (Jacobian: the static
Jacobian times the derivatives of the block, the latter by finite differences).
"""
function solve_partial_block!(context::Context, ys::Vector{Float64}, xs::Vector{Float64},
                              params::Vector{Float64}; tolf = DEFAULT_SOLVE_TOLF, maxit = 50)
    ensure_model_functions!(context)
    m = context.models[1]
    n = m.endogenous_nbr
    # parameters set by the block, and the assigned values at the start
    ys = evaluate_steady_state_file!(context, copy(ys), xs, params, check_flag = false)
    U = setdiff(1:m.original_endogenous_nbr, context.work.analytical_steadystate_variables)
    f!, j! = static_residual_function(context, xs, params)
    function compose(xu)
        local yc = copy(ys)
        yc[U] .= xu
        DFunctions.steady_state!(yc, xs, copy(params))
        context.modfileinfo.has_auxiliary_variables &&
            DFunctions.static_auxiliary_variables!(yc, xs, params)
        return yc
    end
    function residuals(xu)
        local rr = fill(NaN, n)
        try
            safe_residuals!(f!, rr, compose(xu))
        catch e
            e isa InterruptException && rethrow()
        end
        return rr
    end
    x = ys[U]
    r = residuals(x)
    Js = zeros(n, n)
    D = zeros(n, length(U))
    lambda = 1e-6
    iter = 0
    while all(isfinite, r) && !(maximum(abs, r; init = 0.0) < tolf) && iter < 20 * maxit
        iter += 1
        y = compose(x)
        safe_jacobian!(j!, Js, y) || break
        for (k, i) in enumerate(U)
            h = sqrt(eps()) * max(1.0, abs(x[k]))
            xh = copy(x)
            xh[k] += h
            D[:, k] .= (compose(xh) .- y) ./ h
        end
        J = Js * D
        JtJ = transpose(J) * J
        g = transpose(J) * r
        accepted = false
        while lambda < 1e12
            dx = -((JtJ + lambda * Diagonal(max.(diag(JtJ), 1e-12))) \ g)
            r1 = residuals(x .+ dx)
            if all(isfinite, r1) && sum(abs2, r1) < sum(abs2, r)
                x .+= dx
                r = r1
                lambda = max(lambda / 10, 1e-12)
                accepted = true
                break
            end
            lambda *= 10
        end
        accepted || break
    end
    if !(all(isfinite, r) && maximum(abs, r; init = 0.0) < tolf)
        throw(DynareSteadyStateError(@sprintf("Impossible to find the steady state of the variables that the (partial) steady_state_model block doesn't assign (the sum of squared residuals of the static equations is %5.4f)", sum(abs2, r)),
                                     20, steady_error_residuals(r), equation_labels(context)))
    end
    return compose(x)
end

"""
    check_steadystate_model(context)

true when the model has a `steady_state_model` block that assigns every endogenous variable.
"""
function check_steadystate_model(context::Context, nocheck = false)
    context.modfileinfo.has_steadystate_file || return false
    return length(context.work.analytical_steadystate_variables) == context.models[1].endogenous_nbr
end

"""
    compute_steady_state!(context; maxit = 50, nocheck = false, tolf = eps^(1/3), tolx = eps^(2/3), solve_algo = 4)

Steady state used internally by `stoch_simul`, the estimation and the former keyword
interface: it starts from the current steady state (or the `initval` values), and computes the
initial steady state and, after an `endval` block, the terminal one. A complete
`steady_state_model` block follows MATLAB; with a partial block the unassigned variables are
solved numerically (`solve_partial_block!`); `nocheck = true`, or a previous `steady(nocheck)`
(MATLAB's `options_.steadystate.nocheck` persists), skips the residual check of a block
(and the solve of a partial block: MATLAB's behaviour); `nocheck = true` also skips, for these
internal callers, the numerical solve (former Dynare.jl meaning). Raises
`DynareSteadyStateError` when the steady state can't be computed.
"""
function compute_steady_state!(context::Context; maxit = 50, linear_solve_algo = nothing,
                               method = nothing, nocheck = false, nonlinear_solve_algo = nothing,
                               show_trace = false, tolf = DEFAULT_SOLVE_TOLF,
                               tolx = DEFAULT_SOLVE_TOLX, solve_algo = 4)
    ensure_model_functions!(context)
    model = context.models[1]
    modfileinfo = context.modfileinfo
    trends = context.results.model_results[1].trends
    endogenous_nbr = model.endogenous_nbr
    exogenous_nbr = model.exogenous_nbr
    # zeros, not undef: these vectors are the solver's starting point and the exogenous values
    # when no initval block or steady command set them (uninitialised memory made the steady
    # state of Smets-Wouters 2007 fail at random)
    isempty(trends.endogenous_steady_state) && (trends.endogenous_steady_state = zeros(endogenous_nbr))
    isempty(trends.exogenous_steady_state) && (trends.exogenous_steady_state = zeros(exogenous_nbr))
    use_nonlinearsolve = !isnothing(method) || !isnothing(nonlinear_solve_algo)
    function one_side(ys, xs, key)
        x0 = Vector{Float64}(ys)
        if modfileinfo.has_ramsey_model
            # with the options of the last steady command, which stay in MATLAB's options_
            o = get(context.workspaces, :steady_options, nothing)
            # MATLAB starts from oo_.steady_state, which stoch_simul and the likelihood don't change; here the
            # result replaces it: if the current value is the last result, start where that one started
            # (the solver's last iterate depends on it)
            last = get(context.workspaces, key, nothing)
            last !== nothing && last.result == x0 && (x0 = copy(last.start))
            start = copy(x0)
            y = evaluate_steady_state!(context, x0, Vector{Float64}(xs), context.work.params,
                                          check_flag = !(nocheck || current_steady_nocheck(context)),
                                          tolf = o === nothing ? tolf : o.tolf, tolx = o === nothing ? tolx : o.tolx,
                                          solve_algo = o === nothing ? solve_algo : o.solve_algo)
            context.workspaces[key] = (start = start, result = copy(y))
            return y
        elseif steadystate_flag(context) == 2
            return evaluate_steady_state!(context, x0, Vector{Float64}(xs), context.work.params,
                                          check_flag = !(nocheck || current_steady_nocheck(context)),
                                          tolf = tolf, tolx = tolx, maxit = maxit, solve_algo = solve_algo)
        elseif steadystate_flag(context) == 1
            external_steadystate_file_error(context)
        elseif nocheck
            return x0
        elseif use_nonlinearsolve
            return solve_steady_state!(context, x0, Vector{Float64}(xs), maxit = maxit,
                                       linear_solve_algo = linear_solve_algo,
                                       method = isnothing(method) ? TrustRegion() : method,
                                       nonlinear_solve_algo = isnothing(nonlinear_solve_algo) ? "NonlinearSolve" : nonlinear_solve_algo,
                                       show_trace = show_trace, tolf = tolf, tolx = tolx)
        else
            return evaluate_steady_state!(context, x0, xs, context.work.params, check_flag = true,
                                          tolf = tolf, tolx = tolx, maxit = maxit, solve_algo = solve_algo)
        end
    end
    # the static functions take the deterministic exogenous variables (varexo_det) after the others
    trends.endogenous_steady_state = one_side(trends.endogenous_steady_state,
                                              exogenous_with_det(context, trends.exogenous_steady_state),
                                              :ramsey_start)
    if modfileinfo.has_endval
        isempty(trends.endogenous_terminal_steady_state) &&
            (trends.endogenous_terminal_steady_state = copy(trends.endogenous_steady_state))
        isempty(trends.exogenous_terminal_steady_state) &&
            (trends.exogenous_terminal_steady_state = copy(trends.exogenous_steady_state))
        model.exogenous_deterministic_nbr == 0 ||
            error("varexo_det with an endval block is not supported yet")
        trends.endogenous_terminal_steady_state =
            one_side(trends.endogenous_terminal_steady_state, trends.exogenous_terminal_steady_state,
                     :ramsey_terminal_start)
    end
    return nothing
end

"""
    steadystate_display(steady_state, context; title_complement = "")

Display the steady state of the model
"""
function steadystate_display(steady_state::AbstractVector{<:Real},
                             context::Context;
                             title_complement = "")
    m = context.models[1]
    endogenous_names = get_endogenous_longname(context.symboltable)
    n = m.original_endogenous_nbr
    labels = endogenous_names[1:n]
    data = Matrix{Any}(undef, n, 2)
    for i = 1:n
        data[i, 1] = labels[i]
        data[i, 2] = steady_state[i]
    end
    if isempty(title_complement)
        title = "Steady state"
    else
        title = "$title_complement steady state"
    end
    println(" ")
    dynare_table(data, title, columnheader = false)
end

"""
    solve_steady_state!(context::Context, x0, exogenous; maxit = 50, tolf = cbrt(eps()), ...)

Solve the steady state numerically with NonlinearSolve (former Dynare.jl solver, used when
`method` or `nonlinear_solve_algo` is passed to `steadystate!`). Raises
`DynareSteadyStateError` on failure.
"""
function solve_steady_state!(context::Context,
                             x0::AbstractVector{<:Real},
                             exogenous::AbstractVector{<:Real};
                             maxit = 50,
                             linear_solve_algo = nothing,
                             method = TrustRegion(),
                             nonlinear_solve_algo = "NonlinearSolve",
                             show_trace = false,
                             tolf = cbrt(eps()),
                             tolx = cbrt(eps()))
    ensure_model_functions!(context)
    try
        return solve_steady_state_!(context, x0, exogenous,
                                    maxit = maxit,
                                    linear_solve_algo = linear_solve_algo,
                                    method = method,
                                    nonlinear_solve_algo = nonlinear_solve_algo,
                                    show_trace = show_trace,
                                    tolf = tolf,
                                    tolx = tolx)
    catch e
        e isa DynareNonlinearSolverFailed || rethrow()
        r = static_residuals(context, x0, exogenous, context.work.params)
        throw(DynareSteadyStateError("Impossible to find the steady state with NonlinearSolve", 20, steady_error_residuals(r),
                                     equation_labels(context)))
    end
end

using LinearSolve
"""
    solve_steady_state_!(context::Context, x0, exogenous; ...)

Solve the static model to obtain the steady state (NonlinearSolve)
"""
function solve_steady_state_!(context::Context,
                              x0::AbstractVector{<:Real},
                              exogenous::AbstractVector{<:Real};
                              linear_solve_algo = nothing,
                              maxit = 50,
                              method = TrustRegion(),
                              nonlinear_solve_algo = "NonlinearSolve",
                              show_trace = false,
                              tolf = cbrt(eps()),
                              tolx = cbrt(eps()))
    ensure_model_functions!(context)
    ws = StaticWs(context)
    work = context.work
    A = ws.derivatives[1]
    f! = make_static_residuals(ws.temporary_values,
                               exogenous,
                               work.params)
    j! = make_static_jacobian(ws.temporary_values,
                              exogenous,
                              work.params)
    return dynare_nonlinear_solvers(f!, j!, A, [], [], x0, exogenous, work.params,
                                    linear_solve_algo = linear_solve_algo,
                                    maxit = maxit,
                                    method = method,
                                    solve_algo = nonlinear_solve_algo,
                                    show_trace = show_trace,
                                    tolf = tolf,
                                    tolx = tolx)
end

#
# Steady state of a model with ramsey_model
#

"""
    csolve(f, x; crit, itmax) -> (x, rc)

Sims's `csolve` with a numerical gradient. Ported from matlab/optimization/csolve.m (Dynare 7.2),
Copyright (C) 1993-2007 Christopher Sims, 2007-2023 Dynare Team, GPL-3. `f` returns a vector as
long as `x`. Stops when `sum(abs(f)) < crit`, tested only after an iteration, so a start that already
solves the system still moves by one step, as in MATLAB. `rc`: 0 normal solution; 1, 3 no solution
despite very small steps; 2 the same with a step that was only shrunk; 4 `itmax` iterations. The
random search (every other iteration without progress) uses Julia's generator with a fixed seed: its
draws are not MATLAB's.
"""
function csolve(f, x::Vector{Float64}; crit::Float64, itmax::Int)
    delta = 1e-6
    alpha = 1e-3
    nv = length(x)
    rng = nothing
    f0 = f(x)
    length(f0) == nv || error("csolve: $nv unknown(s) but $(length(f0)) equation(s)")
    af0 = sum(abs, f0)
    af00 = af0
    itct = 0
    rc = 0
    grad = zeros(nv, nv)
    while true
        if itct > 3 && af00 - af0 < crit * max(1.0, af0) && isodd(itct)
            rng === nothing && (rng = MersenneTwister(1))
            dx0 = norm(x) ./ randn(rng, nv)
        else
            for i in 1:nv
                xi = copy(x)
                xi[i] += delta
                grad[:, i] .= (f(xi) .- f0) ./ delta
            end
            matlab_rcond(grad) < 1e-12 && (grad[diagind(grad)] .+= delta)
            dx0 = -(lu(grad; check = false) \ f0)
        end
        lambda = 1.0
        fmin = f0
        xmin = x
        afmin = af0
        dxsize = norm(dx0)
        factor = 0.6
        shrink = true
        while true
            xl = x .+ lambda .* dx0
            fl = f(xl)
            af = sum(abs, fl)
            if af < afmin
                afmin = af
                fmin = fl
                xmin = xl
            end
            if (lambda > 0 && af0 - af < alpha * lambda * af0) || (lambda < 0 && af0 - af < 0)
                if !shrink
                    factor = factor^0.6
                    shrink = true
                end
                if abs(lambda * (1 - factor)) * dxsize > 0.1 * delta
                    lambda = factor * lambda
                elseif lambda > 0 && factor == 0.6
                    lambda = -0.3
                else
                    rc = lambda > 0 ? (factor == 0.6 ? 2 : 1) : 3
                    break
                end
            elseif lambda > 0 && af - af0 > (1 - alpha) * lambda * af0
                if shrink
                    factor = factor^0.6
                    shrink = false
                end
                lambda = lambda / factor
            else
                rc = 0
                break
            end
        end
        itct += 1
        x = xmin
        f0 = fmin
        af00 = af0
        af0 = afmin
        itct >= itmax && return (x, 4)
        af0 < crit && return (x, 0)
    end
end

# MATLAB's rcond: the reciprocal condition number in 1-norm (LAPACK's estimate), 0 for a singular
# matrix, NaN with a NaN
function matlab_rcond(A::AbstractMatrix{Float64})
    any(isnan, A) && return NaN
    all(isfinite, A) || return 0.0
    F = lu(A; check = false)
    return issuccess(F) ? LinearAlgebra.LAPACK.gecon!('1', F.factors, opnorm(A, 1)) : 0.0
end

"""
    solve1!(f!, j!, x; tolf, tolx, maxit) -> (x, errorflag)

Newton's method with the line search of `lnsrch1.m`, for the numerical Jacobian of the Ramsey steady
state. Ported from matlab/optimization/solve1.m and lnsrch1.m (Dynare 7.2), Copyright (C) Dynare
Team, GPL-3. (`newton_solve!`, used for the static model, halves the step instead: the iterates, and
so the point where the iteration stops, are not MATLAB's.)
"""
function solve1!(f!, j!, x::Vector{Float64}; tolf, tolx, maxit)
    n = length(x)
    fvec = zeros(n)
    fjac = zeros(n, n)
    safe_residuals!(f!, fvec, x) || return (x, true)
    f = 0.5 * dot(fvec, fvec)
    maximum(abs, fvec; init = 0.0) < tolf * tolf && return (x, false)
    stpmax = 100 * max(norm(x), n)
    for _ in 1:maxit
        safe_jacobian!(j!, fjac, x) || return (x, true)
        g = transpose(fjac) * fvec
        if matlab_rcond(fjac) < sqrt(eps())
            fjac2 = transpose(fjac) * fjac
            temp = maximum(sum(abs, fjac2; dims = 1))
            temp > 0 || return (x, true)
            p = -((fjac2 + sqrt(n * eps()) * temp * I) \ (transpose(fjac) * fvec))
        else
            p = -(fjac \ fvec)
        end
        xold = copy(x)
        # lnsrch1.m
        summ = norm(p)
        isfinite(summ) || return (x, true)     # an error in MATLAB
        summ > stpmax && (p .*= stpmax / summ)
        fold = f
        slope = dot(g, p)
        alamin = min(tolx / maximum(abs.(p) ./ max.(abs.(xold), 1.0)), 0.1)
        alam = 1.0
        alam2 = f2 = fold2 = 0.0
        failed = false
        while true
            if alam < alamin
                failed = true
                break
            end
            x .= xold .+ alam .* p
            safe_residuals!(f!, fvec, x)
            f = 0.5 * dot(fvec, fvec)
            if any(isnan, fvec)
                alam /= 2
                alam2 = alam
                f2 = f
                fold2 = fold
            elseif f <= fold + 1e-4 * alam * slope
                break
            else
                if alam == 1
                    tmplam = -slope / (2 * (f - fold - slope))
                else
                    rhs1 = f - fold - alam * slope
                    rhs2 = f2 - fold2 - alam2 * slope
                    a = (rhs1 / alam^2 - rhs2 / alam2^2) / (alam - alam2)
                    b = (-alam2 * rhs1 / alam^2 + alam * rhs2 / alam2^2) / (alam - alam2)
                    if a == 0
                        tmplam = -slope / (2 * b)
                    else
                        disc = b^2 - 3 * a * slope
                        disc < 0 && return (x, true)     # "Roundoff problem in nlsearch": an error in MATLAB
                        tmplam = (-b + sqrt(disc)) / (3 * a)
                    end
                    # NaN after a NaN residual (alam2 == alam): MATLAB's max([NaN; 0.1*alam]) is 0.1*alam
                    isnan(tmplam) && (tmplam = 0.0)
                    tmplam = min(tmplam, 0.5 * alam)
                end
                alam2 = alam
                f2 = f
                fold2 = fold
                alam = max(tmplam, 0.1 * alam)
            end
        end
        if failed
            den = max(f, 0.5 * n)
            test = maximum(abs.(g) .* max.(abs.(x), 1.0)) / den
            # solve1.m: returns if it isn't at a minimum, or if x doesn't move; iterates otherwise
            (test >= tolx || maximum(abs.(x .- xold) ./ max.(abs.(x), 1.0)) < tolx) && return (x, true)
        elseif maximum(abs, fvec) < tolf
            return (x, false)
        end
    end
    return (x, true)
end

"""
    RamseyStatic(context, exogenous)

What `evaluate_steady_state.m` and `dyn_ramsey_static.m` know of a model with `ramsey_model`. The
preprocessor puts the declared endogenous variables first (`orig_endo_nbr`), then the auxiliary
variables made before the first-order conditions (an `EXPECTATION`, ...), then the multipliers (auxiliary
variables of type 6), then the other auxiliary variables; the equations are the first-order conditions,
one for each variable that comes before the multipliers (`foc_nbr`, MATLAB's
`M_.ramsey_orig_endo_nbr`), the equations of the model (`eq_nbr`, MATLAB's `M_.ramsey_orig_eq_nbr`,
as many as multipliers), and the definitions of the other auxiliary variables.
"""
struct RamseyStatic
    ws::StaticWs
    xs::Vector{Float64}
    endo_nbr::Int
    orig_endo_nbr::Int
    foc_nbr::Int
    eq_nbr::Int
    set_auxiliaries::Bool        # auxiliary variables other than the multipliers
    has_block::Bool
    instruments::Vector{Int}
end

function RamseyStatic(context::Context, xs::Vector{Float64})
    m = context.models[1]
    multipliers = sort!(Int[a["endo_index"] for a in m.auxiliary_variables if a["type"] == 6])
    isempty(multipliers) && error("ramsey_model: the preprocessor added no Lagrange multiplier")
    multipliers == first(multipliers):last(multipliers) ||
        error("ramsey_model: the Lagrange multipliers are not next to each other in the list of variables")
    instruments = Int[context.symboltable[v].orderintype for v in context.modfileinfo.ramsey_instruments]
    return RamseyStatic(StaticWs(context), xs, m.endogenous_nbr, m.original_endogenous_nbr,
                        first(multipliers) - 1, length(multipliers),
                        length(m.auxiliary_variables) > length(multipliers),
                        steadystate_flag(context) == 2, instruments)
end

# number of variables that the equations leave free: the instruments of the planner
free_nbr(rs::RamseyStatic) = rs.foc_nbr - rs.eq_nbr

# f() in real arithmetic; if it raises a DomainError, g() in MATLAB's complex arithmetic; nothing if
# that fails too
function real_or_complex(f, g)
    try
        return f()
    catch e
        e isa DomainError || rethrow()
    end
    try
        return g()
    catch e
        DFunctions.fallback_failure(e) || rethrow()
        return nothing
    end
end

# <model>.set_auxiliary_variables
function ramsey_auxiliaries(rs::RamseyStatic, y::AbstractVector, params::Vector{Float64})
    rs.set_auxiliaries || return y
    complex_version() = narrow_array(DFunctions.complex_static_auxiliary_variables!(Vector{ComplexF64}(y), rs.xs, params))
    y1 = y isa Vector{Float64} ?
        real_or_complex(() -> (z = copy(y); DFunctions.static_auxiliary_variables!(z, rs.xs, params); z), complex_version) :
        complex_version()
    return y1 === nothing ? fill(NaN, length(y)) : y1
end

# residuals of the static model; with `jacobian`, its Jacobian too (sparse)
function ramsey_static_model(rs::RamseyStatic, y::AbstractVector, params::Vector{Float64}; jacobian = true)
    T = rs.ws.temporary_values
    P = rs.ws.derivatives[1]
    cm = StaticComplexModel(length(T), rs.xs, params, P)
    function real_version()
        r = zeros(rs.endo_nbr)
        DFunctions.static!(T, r, y, rs.xs, params)
        jacobian || return r, P
        DFunctions.static_derivatives!(T, P, y, rs.xs, params)
        return r, P
    end
    complex_version() = (narrow_array(complex_residuals(cm, y)), jacobian ? narrow_array(complex_jacobian(cm, y)) : P)
    v = y isa Vector{Float64} ? real_or_complex(real_version, complex_version) : complex_version()
    return v === nothing ? (fill(NaN, rs.endo_nbr), fill(NaN, rs.endo_nbr, rs.endo_nbr)) : v
end

"""
    ramsey_block(rs, ys, params) -> (ys, params, info)

The `steady_state_model` block at `ys` (the variables that it doesn't assign, the instruments first
of all, keep their value), on copies. Ported from matlab/evaluate_steady_state_file.m (Dynare 7.2)
without the residual check, which has no effect with `ramsey_model`. `info` is 0, 23 (the block gives a complex
parameter) or 24 (it makes a parameter NaN): the parameters are then the ones before the block. The
values can be complex (`Vector{ComplexF64}`), as in MATLAB.
"""
function ramsey_block(rs::RamseyStatic, ys::Vector{Float64}, params::Vector{Float64})
    function real_version()
        y = copy(ys)
        p = copy(params)
        DFunctions.steady_state!(y, rs.xs, p)
        return y, p
    end
    function complex_version()
        y = Vector{ComplexF64}(ys)
        p = Vector{ComplexF64}(params)
        DFunctions.complex_steady_state!(y, rs.xs, p)
        return narrow_array(y), narrow_array(p)
    end
    v = try
        real_or_complex(real_version, complex_version)
    catch e
        e isa InterruptException && rethrow()
        throw(DynareSteadyStateError("The steadystate file did not compute the steady state " *
                                     "(the steady_state_model block raised: $(first(sprint(showerror, e), 300)))", 19,
                                     Float64[], String[]))
    end
    v === nothing && return fill(NaN, length(ys)), params, 0
    y, p = v
    updated = any(i -> abs(p[i] - params[i]) > 1e-12 || isnan(p[i]) != isnan(params[i]), eachindex(params))
    updated || return y, params, 0
    any(i -> isnan(p[i]) && !isnan(params[i]), eachindex(params)) && return y, params, 24
    p isa Vector{Float64} || return y, params, 23
    return y, p, 0
end

"""
    ramsey_concentrated(rs, x, params, foc_order)

The part of `dyn_ramsey_static_1` (matlab/optimal_policy/dyn_ramsey_static.m, Dynare 7.2) that follows
the steady-state file: given the declared variables `x`, the multipliers are the least-squares solution
of the first-order conditions, which are linear in them (`mult = -A\\y`). Returns

- `residuals`: the static residuals with the multipliers at zero;
- `foc`: `y + A*mult`, the first-order conditions at these multipliers;
- `r1`: what the solver sees of them: their norm if the model leaves one variable free, otherwise the last row
  of the R factor of `[A y]'`, on the last `free_nbr(rs)` first-order conditions of `foc_order`;
- `steady_state`: all the variables;
- `A`.

`A` is MATLAB's `ramsey_multipliers_static_g1` (which the preprocessor doesn't write for Julia): the
derivatives of the first-order conditions with respect to the multipliers, also through the auxiliary
variables that stand for a lead or a lag of a multiplier.
"""
function ramsey_concentrated(rs::RamseyStatic, x::AbstractVector{<:Real}, params::Vector{Float64},
                             foc_order::Union{Nothing,Vector{Int}} = nothing)
    nfoc = rs.foc_nbr
    neq = rs.eq_nbr
    multipliers = nfoc .+ (1:neq)
    xx = zeros(rs.endo_nbr)
    xx[1:rs.orig_endo_nbr] .= view(x, 1:rs.orig_endo_nbr)
    xx = ramsey_auxiliaries(rs, xx, params)
    residuals, J = ramsey_static_model(rs, xx, params)
    A = Matrix(J[1:nfoc, multipliers])
    others = nfoc+neq+1:rs.endo_nbr
    # the columns of the auxiliary variables that appear in the first-order conditions
    Jo = Matrix(J[1:nfoc, others])
    if any(!iszero, Jo)
        # the auxiliary variables are linear in the multipliers, which are zero in xx
        for j in 1:neq
            x1 = xx isa Vector{Float64} ? copy(xx) : Vector{ComplexF64}(xx)
            x1[multipliers[j]] = 1
            x1 = ramsey_auxiliaries(rs, x1, params)
            for (k, i) in enumerate(others)
                (isequal(x1[i], xx[i]) || isnan(x1[i])) && continue
                d = x1[i] - xx[i]
                eltype(A) <: Real && d isa Complex && (A = Matrix{ComplexF64}(A))
                A[:, j] .+= view(Jo, :, k) .* d
            end
        end
    end
    y = residuals[1:nfoc]
    if !(all(isfinite, A) && all(isfinite, y))
        nans = fill(NaN, nfoc)
        ss = ramsey_auxiliaries(rs, vcat(xx[1:nfoc], fill(NaN, neq), zeros(length(others))), params)
        return (residuals = residuals, foc = nans, r1 = fill(NaN, free_nbr(rs)), steady_state = ss, A = A)
    end
    V = promote_type(eltype(A), eltype(y))
    # as MATLAB, the sparse QR factorisation of SuiteSparse (a basic solution if A is not of full rank)
    mult = -(qr(sparse(Matrix{V}(A))) \ Vector{V}(y))
    foc = y .+ A * mult
    nfree = free_nbr(rs)
    if nfree == 1
        r1 = [norm(foc)]
    elseif nfree <= 0
        r1 = Float64[]
    else
        r1 = ramsey_qr_residual(Matrix{V}(A), Vector{V}(y), nfree, foc_order)
    end
    ss = ramsey_auxiliaries(rs, vcat(xx[1:nfoc], mult, zeros(length(others))), params)
    return (residuals = residuals, foc = foc, r1 = r1, steady_state = narrow_array(ss), A = A)
end

# [~,r] = qr([A y]'); r(end, size(A,1)+(1-inst_nbr:0))' of dyn_ramsey_static.m
function ramsey_qr_residual(A::Matrix, y::Vector, nfree::Int, foc_order::Union{Nothing,Vector{Int}})
    B = [A y]
    foc_order === nothing || (B = B[foc_order, :])
    S = sparse(Matrix(B'))
    F = qr(S; ordering = SparseArrays.SPQR.ORDERING_FIXED)
    m, n = size(S)
    Rf = F.R
    r1 = zeros(eltype(B), nfree)
    if size(Rf, 1) == m
        for (k, c) in enumerate(n-nfree+1:n)
            # (pcol is empty when no column was moved)
            j = isempty(F.pcol) ? c : findfirst(==(c), F.pcol)
            j === nothing || (r1[k] = Rf[m, j])
        end
    end
    return narrow_array(r1)
end

"""
    ramsey_residuals(rs, x, ys_init, params, foc_order) -> (residuals, steady_state)

Ported from `dyn_ramsey_static_1` in matlab/optimal_policy/dyn_ramsey_static.m (Dynare 7.2). With a
`steady_state_model` block `x` holds the instruments, and the residuals are the ones of the first-order
conditions (`r1` of [`ramsey_concentrated`](@ref)); without one `x` holds the declared variables, and the model's
equations come first. A block that gives complex values or bad parameters gives MATLAB's penalty.
"""
function ramsey_residuals(rs::RamseyStatic, x::Vector{Float64}, ys_init::Vector{Float64},
                          params::Vector{Float64}, foc_order::Union{Nothing,Vector{Int}} = nothing)
    if rs.has_block
        ys = copy(ys_init)
        ys[rs.instruments] .= x
        z, params, info = ramsey_block(rs, ys, params)
        z = view(z, 1:rs.orig_endo_nbr)
        penalty = any(v -> !iszero(imag(v)), z) ? sum(v -> abs(imag(v)), z) :
                  info != 0 ? sum(abs, z) : nothing
        penalty === nothing ||
            return fill(1.0 + penalty, free_nbr(rs)), fill(NaN, rs.endo_nbr)
        c = ramsey_concentrated(rs, real.(z), params, foc_order)
        return c.r1, c.steady_state
    end
    c = ramsey_concentrated(rs, x, params, foc_order)
    return vcat(c.residuals[rs.foc_nbr .+ (1:rs.orig_endo_nbr-free_nbr(rs))], c.r1), c.steady_state
end

const RAMSEY_MAXIT = 500     # options_.ramsey.maxit (default_option_values.m)

const RAMSEY_STEADY_STATE_MESSAGES = Dict(
    81 => "Ramsey: The solution to the static first order conditions for optimal policy could not be found. Either the model doesn't have a steady state, there are an infinity of steady states, or the guess values are too far from the solution",
    82 => "Ramsey: The steady state computation resulted in NaN in the static first order conditions for optimal policy",
    83 => "Ramsey: The steady state computation resulted in NaN in the auxiliary equations for optimal policy",
    84 => "Ramsey: The steady state file computation for the Ramsey problem resulted in NaNs at the initial values of the instruments",
    85 => "Ramsey: The steady state file does not solve the static first order conditions conditional on the instruments.",
    87 => "Ramsey: The maximum number of iterations has been reached (the limit is $RAMSEY_MAXIT with ramsey_model; the option maxit of steady does not change it).")

# MATLAB's info codes of evaluate_steady_state.m (texts of get_error_message.m, Dynare 7.2)
function ramsey_steady_state_error(context::Context, info::Int, residuals = Float64[])
    r = isempty(residuals) ? Float64[] : steady_error_residuals(residuals)
    return DynareSteadyStateError(RAMSEY_STEADY_STATE_MESSAGES[info], info, r,
                                  isempty(r) ? String[] : equation_labels(context))
end

"""
    evaluate_ramsey_steady_state!(context, ys, exogenous, params; check_flag, tolf, tolx, solve_algo)

The steady state of a model with `ramsey_model`: declared variables, auxiliary variables and Lagrange
multipliers. Ported from the Ramsey branch of matlab/evaluate_steady_state.m and from
matlab/optimal_policy/dyn_ramsey_static.m (Dynare 7.2), Copyright (C) Dynare Team, GPL-3.

- With a `steady_state_model` block, the block is evaluated at the start values of the instruments
  (`ramsey_model(instruments = (...))`) and must solve the equations of the model (infos 84 and 85); then
  the first-order conditions are solved for the instruments, with [`csolve`](@ref) if there is one and with
  [`dynare_solve!`](@ref) (`solve_algo`) otherwise.
- Without a block, start values that solve the whole static model (`norm(residuals) < tolf`) are kept;
  otherwise the declared variables are solved for with `dynare_solve!`.

The multipliers come from the first-order conditions, which are linear in them. All static residuals are then
checked against `tolf` (infos 81, 82, 83). The solvers use at most 500 iterations (`options_.ramsey.maxit`): the option
`maxit` of `steady` has no effect, in MATLAB either. Jacobians are numerical, with MATLAB's steps: the
solvers stop at residuals of `tolf` (6e-6), so the steady state agrees with MATLAB's to more digits only if
the iterates do. MATLAB's info 86 (complex values of the block) can't occur: `evaluate_steady_state.m` tests
the multipliers instead of the variables of the block, so such a block ends with info 85.

Two differences from MATLAB, where MATLAB stops with an error:
- a model with several free variables: `dyn_ramsey_static.m` takes the last row of an R factor without
  pivoting, which is a constant if the first conditions (in the order of declaration) don't
  determine the multipliers. After a failure the search is made again with the conditions
  reordered, so that they do.
- a block without `instruments` that doesn't assign every declared variable (Dynare.jl's partial blocks,
  see `solve_partial_block!`): the other variables are solved numerically, unless `check_flag` is false.
"""
function evaluate_ramsey_steady_state!(context::Context, ys::Vector{Float64}, xs::Vector{Float64},
                                       params::Vector{Float64}; check_flag = true,
                                       tolf = DEFAULT_SOLVE_TOLF, tolx = DEFAULT_SOLVE_TOLX,
                                       solve_algo = 4)
    steadystate_flag(context) == 1 && external_steadystate_file_error(context)
    rs = RamseyStatic(context, xs)
    discount = context.symboltable["optimal_policy_discount_factor"].orderintype
    isfinite(params[discount]) ||
        @warn "steady: the planner_discount is NaN or Inf. That will cause problems."
    solve(y0) = ramsey_steady_state(context, rs, y0, params; tolf = tolf, tolx = tolx, solve_algo = solve_algo)
    y, p = if check_flag && rs.has_block && isempty(rs.instruments) && !block_is_complete(context)
        try
            solve(ys)
        catch e
            e isa DynareSteadyStateError || rethrow()
            y0 = ramsey_partial_block_start(context, rs, ys, params)
            y0 === nothing && rethrow()
            solve(y0)
        end
    else
        solve(ys)
    end
    copyto!(params, p)
    return y
end

function ramsey_steady_state(context::Context, rs::RamseyStatic, ys_init::Vector{Float64},
                             params::Vector{Float64}; tolf, tolx, solve_algo)
    original_equations = rs.foc_nbr .+ (1:rs.eq_nbr)
    if rs.has_block
        # does the block solve the model conditional on the instruments? (evaluate_steady_state.m, 78-145)
        y, p, _ = ramsey_block(rs, ys_init, params)
        r, _ = ramsey_static_model(rs, y, p; jacobian = false)
        # (the first-order conditions, whose multipliers are not computed yet, are not reported)
        shown = zeros(eltype(r), length(r))
        shown[original_equations] .= view(r, original_equations)
        any(isnan, shown) && throw(ramsey_steady_state_error(context, 84, shown))
        maximum(abs, shown) > tolf && throw(ramsey_steady_state_error(context, 85, shown))
        ys_init = copy(ys_init)
        x0 = ys_init[rs.instruments]
    else
        ys_init = ramsey_auxiliaries(rs, ys_init, params)
        ys_init isa Vector{Float64} || (ys_init = DFunctions.real_or_nan!(zeros(rs.endo_nbr), ys_init))
        # check_static_model
        r, _ = ramsey_static_model(rs, ys_init, params; jacobian = false)
        norm(r) < tolf && return ramsey_check(context, rs, ys_init, params, tolf)
        x0 = ys_init[1:rs.orig_endo_nbr]
    end
    x, info = ramsey_search(rs, x0, ys_init, params, nothing; tolf = tolf, tolx = tolx, solve_algo = solve_algo)
    if info == 81 && free_nbr(rs) > 1
        foc_order = ramsey_foc_order(rs, x0, ys_init, params)
        if foc_order !== nothing
            x, info = ramsey_search(rs, x0, ys_init, params, foc_order; tolf = tolf, tolx = tolx, solve_algo = solve_algo)
        end
    end
    info == 0 || throw(ramsey_steady_state_error(context, info))
    _, y = ramsey_residuals(rs, x, ys_init, params)
    if rs.has_block
        # the parameters that the block sets
        ys_init[rs.instruments] .= x
        _, params, _ = ramsey_block(rs, ys_init, params)
    end
    return ramsey_check(context, rs, y, params, tolf)
end

# the solver of dyn_ramsey_static.m: returns the solution and 0, or the info code 81 or 87
function ramsey_search(rs::RamseyStatic, x0::Vector{Float64}, ys_init::Vector{Float64}, params::Vector{Float64},
                       foc_order; tolf, tolx, solve_algo)
    f(x) = ramsey_residuals(rs, x, ys_init, params, foc_order)[1]
    r0 = f(x0)
    # a block without instruments: nothing to solve for, the final check decides
    isempty(x0) && return x0, (all(isfinite, r0) ? 0 : 81)
    single = rs.has_block && length(x0) == 1
    if length(r0) != length(x0)
        # MATLAB fails here too (with an index or size error, or info 81), unless the start is a solution
        !single && all(isfinite, r0) && maximum(abs, r0; init = 0.0) < tolf && return x0, 0
        throw(DynareSteadyStateError(RAMSEY_STEADY_STATE_MESSAGES[81] *
                                     " (ramsey_model declares $(length(x0)) instrument(s), but the equations leave " *
                                     "$(free_nbr(rs)) variable(s) free, and the start values of the instruments are not the solution)",
                                     81, Float64[], String[]))
    end
    if single
        x, rc = csolve(f, x0; crit = tolf, itmax = RAMSEY_MAXIT)
        return x, (rc == 1 || rc == 3 ? 81 : rc == 4 ? 87 : 0)
    end
    f!(r, x) = DFunctions.real_or_nan!(r, f(x))
    x, errorflag = dynare_solve!(f!, numerical_jacobian(f!, length(x0)), copy(x0); solve_algo = solve_algo,
                                 maxit = RAMSEY_MAXIT, tolf = tolf, tolx = tolx, numerical_jacobian = true)
    return x, (errorflag ? 81 : 0)
end

# the Jacobian by finite differences of trust_region.m, solve1.m, newton_solve.m and dynare_solve.m
# (jacobian_flag = false; options_.gstep(1) = 1e-2)
function numerical_jacobian(f!, n::Int)
    f0 = zeros(n)
    f1 = zeros(n)
    function j!(J, x)
        f!(f0, x)
        for j in 1:n
            dh = max(abs(x[j]), 1e-2) * eps()^(1/3)
            xdh = copy(x)
            xdh[j] += dh
            f!(f1, xdh)
            J[:, j] .= (f1 .- f0) ./ dh
        end
        return J
    end
    return j!
end

# an order of the first-order conditions in which the first ones determine the multipliers at the start
# values (QR with column pivoting of A'); nothing if they can't be evaluated
function ramsey_foc_order(rs::RamseyStatic, x0::Vector{Float64}, ys_init::Vector{Float64}, params::Vector{Float64})
    z = x0
    if rs.has_block
        ys = copy(ys_init)
        ys[rs.instruments] .= x0
        z, params, info = ramsey_block(rs, ys, params)
        (z isa Vector{Float64} && info == 0) || return nothing
    end
    A = ramsey_concentrated(rs, z, params).A
    all(isfinite, A) || return nothing
    return Vector{Int}(qr(Matrix(A'), ColumnNorm()).p)
end

# the final checks of evaluate_steady_state.m (lines 202-266 and 473-488)
function ramsey_check(context::Context, rs::RamseyStatic, y::AbstractVector, params::Vector{Float64}, tolf)
    r, _ = ramsey_static_model(rs, y, params; jacobian = false)
    any(isnan, view(r, rs.foc_nbr+1:rs.endo_nbr)) && throw(ramsey_steady_state_error(context, 82, r))
    any(isnan, view(r, 1:rs.foc_nbr)) && throw(ramsey_steady_state_error(context, 83, r))
    maximum(abs, r) > tolf && throw(ramsey_steady_state_error(context, 81, r))
    if !(y isa Vector{Float64})
        imag_ssr = sum(z -> imag(z)^2, y)
        imag_ssr < 1e-7 ||
            throw(DynareSteadyStateError(@sprintf("The steady state is complex (the sum of square residuals of imaginary parts of the steady state is %5.4f)", imag_ssr),
                                         21, Float64[], String[]))
        y = real.(y)
    end
    any(isnan, y) && throw(DynareSteadyStateError("The steady state has NaNs or Inf", 22, Float64[], String[]))
    return y, copy(params)
end

"""
    ramsey_partial_block_start(context, rs, ys, params)

Start values at which a `steady_state_model` block that doesn't assign every declared variable solves
the Ramsey problem (a Dynare.jl feature, as `solve_partial_block!` for the other models; MATLAB
stops with info 85): the unassigned variables minimise the residuals of the equations and of the
first-order conditions, the multipliers being concentrated out (Levenberg-Marquardt). `nothing` if no point
is found; the result is then checked as MATLAB checks a complete block.
"""
function ramsey_partial_block_start(context::Context, rs::RamseyStatic, ys::Vector{Float64}, params::Vector{Float64})
    U = setdiff(1:rs.orig_endo_nbr, context.work.analytical_steadystate_variables)
    m = rs.eq_nbr + rs.foc_nbr
    function residuals(xu)
        y = copy(ys)
        y[U] .= xu
        z, p, info = ramsey_block(rs, y, params)
        (z isa Vector{Float64} && info == 0) || return fill(NaN, m)
        c = ramsey_concentrated(rs, z, p)
        return DFunctions.real_or_nan!(zeros(m), vcat(c.residuals[rs.foc_nbr .+ (1:rs.eq_nbr)], c.foc))
    end
    x = ys[U]
    r = residuals(x)
    all(isfinite, r) || return nothing
    J = zeros(m, length(U))
    lambda = 1e-6
    for _ in 1:RAMSEY_MAXIT
        for k in eachindex(U)
            h = cbrt(eps()) * max(1.0, abs(x[k]))
            e = [i == k ? h : 0.0 for i in eachindex(U)]
            J[:, k] .= (residuals(x .+ e) .- residuals(x .- e)) ./ (2h)
        end
        all(isfinite, J) || break
        JtJ = transpose(J) * J
        g = transpose(J) * r
        accepted = false
        while lambda < 1e12
            dx = -((JtJ + lambda * Diagonal(max.(diag(JtJ), 1e-12))) \ g)
            r1 = residuals(x .+ dx)
            if all(isfinite, r1) && sum(abs2, r1) < sum(abs2, r)
                x = x .+ dx
                r = r1
                lambda = max(lambda / 10, 1e-12)
                accepted = true
                break
            end
            lambda *= 10
        end
        (accepted && norm(r) > 1e-14) || break
    end
    y = copy(ys)
    y[U] .= x
    return y
end

function make_static_residuals(temp_val::AbstractVector{T},
                               exogenous::AbstractVector{T},
                               params::AbstractVector{T}) where T <: Real
    function f!(residuals, x, params)
        try
            DFunctions.static!(temp_val,
                               residuals,
                               x,
                               exogenous,
                               params)
        catch
            return Inf*ones(length(residuals))
        end
    end
    
    return f!
end

function make_static_jacobian(temp_val::AbstractVector{T},
                              exogenous::AbstractVector{T},
                              params::AbstractVector{T}) where T <: Real
    f!(A, x, params) = DFunctions.static_derivatives!(temp_val,
                                              A,
                                              x,
                                              exogenous,
                                              params)
    return f!
end
    
function make_partial_static_residuals(temp_val::AbstractVector{T},
    exogenous::AbstractVector{T},
    params::AbstractVector{T},
    unknown_variable_indices::AbstractVector{N}) where {T <: Real, N <: Integer}

    function f!(residuals, x)
        view(endogenous, unknown_variable_indices) .= x
        context.modfileinfo.has_auxiliary_variables &&
            DFunctions.static_auxiliary_variables!(endogenous, exogenous, params)
        context.modfileinfo.has_steadystate_file &&
            DFunctions.steady_state!(endogenous, exogenous, params)
        DFunctions.static!(temp_val,
            residuals,
            endogenous,
            exogenous,
            params)
        return norm(residuals)
    end

    return f!
end

"""
    check_steady_state(ws, endogenous, exogenous, params, tolf)

Raise an error when `max(abs(residuals)) > tolf` (MATLAB's test in `evaluate_steady_state_file.m`).
"""
function check_steady_state(ws, endogenous, exogenous, params, tolf)
    residuals = get_static_residuals!(ws, params, endogenous, exogenous)
    if !(maximum(abs, residuals; init = 0.0) <= tolf)
        throw(DynareSteadyStateError("The steadystate file did not compute the steady state", 19,
                                     copy(residuals), String[]))
    end
end

function display_residuals(residuals)
    println("\nThe steady_state_model block doesn't solve the static model")
    println("Equation Residuals")
    for (i, r) in enumerate(residuals)
        abs(r) > eps() && println("$i       $r")
    end
end

"""
    homotopy_steady!(context, homotopy_mode, homotopy_steps, ys, xs; force_continue = false, kwargs...)

Homotopy of the `steady` command (`homotopy1`, `homotopy2`, `homotopy3` of `matlab/steady.m`,
Dynare 7.2) over the parameters and exogenous variables of the `homotopy_setup` block: mode 1
moves all of them together in `homotopy_steps` equal steps, mode 2 one after the other, mode 3
adaptively (the step doubles after a success and halves after a failure, at most
`homotopy_steps` attempts). Parameters (`context.work.params`) and exogenous values (`xs`) end
at their final values; returns the last steady state found. On failure raises an error, unless
`force_continue`, in which case the last successful point is kept.
"""
function homotopy_steady!(context::Context, homotopy_mode::Integer, homotopy_steps::Integer,
                          ys::Vector{Float64}, xs::Vector{Float64};
                          force_continue = false, kwargs...)
    hs = context.work.homotopy_setup
    params = context.work.params
    nv = length(hs)
    oldvalues = [ismissing(v.startvalue) ? (v.type == Parameter ? params[v.index] : xs[v.index]) : Float64(v.startvalue) for v in hs]
    targetvalues = [Float64(v.endvalue) for v in hs]
    function setvalues!(values)
        for (i, v) in enumerate(hs)
            if v.type == Parameter
                params[v.index] = values[i]
            elseif v.type == Exogenous
                xs[v.index] = values[i]
            else
                error("HOMOTOPY_SETUP: incorrect variable types specified")
            end
        end
    end
    function try_solve(values, y)
        setvalues!(values)
        try
            return evaluate_steady_state!(context, y, xs, params; kwargs...), true
        catch e
            e isa DynareSteadyStateError || rethrow()
            return y, false
        end
    end
    errorcode = 0
    last_values = copy(oldvalues)
    if homotopy_mode == 1 || homotopy_mode == 2
        groups = homotopy_mode == 1 ? [collect(1:nv)] : [[i] for i in 1:nv]
        curvalues = copy(oldvalues)
        first_point = true
        for g in groups
            start = copy(curvalues)
            for k in 0:homotopy_steps
                (k == 0 && !first_point) && continue
                values = copy(curvalues)
                values[g] .= start[g] .+ (k / homotopy_steps) .* (targetvalues[g] .- start[g])
                y, ok = try_solve(values, ys)
                if !ok
                    errorcode = first_point ? 2 : 1
                    break
                end
                first_point = false
                ys = y
                curvalues = values
                last_values = copy(values)
            end
            errorcode != 0 && break
        end
    else
        # homotopy3
        tol = 1e-8
        iplus = findall(targetvalues .> oldvalues)
        iminus = findall(targetvalues .< oldvalues)
        curvalues = copy(oldvalues)
        inc = (targetvalues .- oldvalues) ./ 2
        kdone = 0
        iter = 1
        errorcode = 1
        while iter <= homotopy_steps
            y, ok = try_solve(curvalues, ys)
            if ok
                ys = y
                if kdone == nv
                    errorcode = 0
                    last_values = copy(curvalues)
                    break
                end
                last_values = copy(curvalues)
                inc .*= 2
            elseif iter == 1
                errorcode = 2
                break
            else
                inc ./= 2
            end
            curvalues = last_values .+ inc
            kplus = findall(curvalues[iplus] .>= targetvalues[iplus])
            curvalues[iplus[kplus]] .= targetvalues[iplus[kplus]]
            kminus = findall(curvalues[iminus] .<= targetvalues[iminus])
            curvalues[iminus[kminus]] .= targetvalues[iminus[kminus]]
            kdone = length(kplus) + length(kminus)
            if maximum(abs, inc; init = 0.0) < tol
                errorcode = 1
                break
            end
            iter += 1
        end
    end
    setvalues!(last_values)
    if errorcode != 0
        if errorcode == 2
            println("WARNING: homotopy failed at the first iteration (for the starting values)")
        else
            println("WARNING: homotopy step was not completed")
            println("The last values for which a solution was found are:")
            for (i, v) in enumerate(hs)
                @printf("%12s %12.6f\n", string(v.name), last_values[i])
            end
        end
        if force_continue
            println("Option homotopy_continue is set, so I continue ...")
        else
            error("Homotopy step failed")
        end
    end
    return ys
end
