# The `resid` command. Ported from matlab/display_static_residuals.m (Dynare 7.2),
# Copyright (C) Dynare Team, GPL-3.

"""
    resid!(context, field)

`resid` command: prints the residuals of the static equations at the current steady-state
values (the last `initval`/`endval` values, or the steady state computed by `steady`). As
MATLAB's `display_static_residuals.m`: with a `steady_state_model` block, the block is first
evaluated (on copies, without residual check), so the variables it assigns take its values and
the others keep theirs; only the original equations are printed; a residual below
`solve_tolf/100` is printed as 0; with `non_zero` (which stays set for the rest of the run, as
in MATLAB), zero residuals are not printed. Nothing is stored in the model's results; the
residual vector (all equations) is returned and kept in `context.workspaces[:resid]`.
"""
function resid!(context::Context, field::Dict{String,Any} = Dict{String,Any}())
    for (k, v) in pairs(get(field, "options", Dict{String,Any}()))
        if k == "steady.non_zero"
            context.workspaces[:steady_non_zero] = (v == true)
        else
            error("resid: option $k is not supported by Dynare.jl")
        end
    end
    z = static_residuals_at_steady_state(context)
    display_static_residuals(context, z)
    context.workspaces[:resid] = z
    return z
end

"""
    static_residuals_at_steady_state(context)

The residuals that `resid` displays (all equations), computed on copies of the steady state and
of the parameters.
"""
function static_residuals_at_steady_state(context::Context)
    ys, xs = current_steady_state(context)
    params = copy(context.work.params)
    flag = steadystate_flag(context)
    if flag == 1
        external_steadystate_file_error(context)
    elseif flag == 2
        ys = evaluate_steady_state_file!(context, copy(ys), xs, params, check_flag = false)
    end
    return static_residuals(context, ys, xs, params)
end

function display_static_residuals(context::Context, z::AbstractVector{<:Number})
    m = context.models[1]
    non_zero = get(context.workspaces, :steady_non_zero, false)::Bool ||
        (haskey(context.workspaces, :steady_options) && (context.workspaces[:steady_options]::SteadyOptions).non_zero)
    tol = current_solve_tolf(context) / 100
    # M_.discretionary_orig_eq_nbr under discretion: the instruments have no equation
    n = m.original_endogenous_nbr - (m.endogenous_nbr - equation_nbr(context))
    labels = equation_labels(context)[1:n]
    width_number = length(string(m.endogenous_nbr))
    width_label = maximum(length, labels; init = 0)
    println("Residuals of the static equations:")
    printed = 0
    for i in 1:n
        r = abs(z[i]) < tol ? zero(z[i]) : z[i]
        non_zero && r == 0 && continue
        if z isa AbstractVector{<:Complex}
            # complex residuals (the model evaluated in MATLAB's complex arithmetic)
            println("Equation number ", lpad(string(i), width_number), ": ", rpad(labels[i], width_label),
                    ": real: ", @sprintf("%14.6f", real(r)), ", imaginary: ", @sprintf("%g", imag(r)))
        else
            println("Equation number ", lpad(string(i), width_number), ": ", rpad(labels[i], width_label),
                    " : ", @sprintf("%14.6f", r))
        end
        printed += 1
    end
    if non_zero && printed == 0
        println("All residuals are zero")
    end
    println()
    return nothing
end
