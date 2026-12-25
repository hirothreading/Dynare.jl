# OccBin constraints: the Julia counterpart of the `occbin_difference` function that the Dynare
# 7.2 preprocessor generates for MATLAB from the `occbin_constraints` block (the preprocessor
# emits no Julia version, so it is built here from the constraint strings in the JSON).
#
# For each constraint c and each period t of a simulated path (in levels), MATLAB's
# occbin_difference computes
#   binding.constraint_c(t)       the `bind` condition
#   relax.constraint_c(t)         the `relax` condition, or `~bind` if `relax` is empty
#   err.binding_constraint_c(t)   abs(lhs - rhs) of the `bind` comparison
#   err.relax_constraint_c(t)     abs(lhs - rhs) of the `relax` comparison, or the bind error
#                                 if `relax` is empty
# (checked against the generated +rbc_occbin/occbin_difference.m and +NKM/occbin_difference.m).

const OCCBIN_COMPARISONS = (:<, :<=, :>, :>=)
const OCCBIN_FUNCTIONS = (:log, :exp, :sqrt, :abs, :max, :min, :sign, :log10, :sin, :cos, :tan,
                          :+, :-, :*, :/, :^)

"""
    occbin_expression(e, symboltable)

Translates a constraint expression from the preprocessor JSON into Julia code that refers to
the path `Y[t, i]` (levels), the parameters `params[j]` and the steady state `ys[i]`.
"""
occbin_expression(e::Number, symboltable) = Float64(e)

function occbin_expression(s::Symbol, symboltable)
    name = string(s)
    haskey(symboltable, name) ||
        error("occbin_constraints: unknown symbol $name")
    sym = symboltable[name]
    if sym.symboltype == Endogenous
        return :(Y[t, $(sym.orderintype)])
    elseif sym.symboltype == Parameter
        return :(params[$(sym.orderintype)])
    else
        error("occbin_constraints: $name is a $(sym.symboltype) variable; only endogenous variables, " *
              "parameters and STEADY_STATE() are supported in constraints")
    end
end

function occbin_expression(e::Expr, symboltable)
    if e.head == :call && e.args[1] == :STEADY_STATE
        length(e.args) == 2 && e.args[2] isa Symbol ||
            error("occbin_constraints: STEADY_STATE() takes one variable name")
        name = string(e.args[2])
        (haskey(symboltable, name) && symboltable[name].symboltype == Endogenous) ||
            error("occbin_constraints: STEADY_STATE($name): $name is not an endogenous variable")
        return :(ys[$(symboltable[name].orderintype)])
    elseif e.head == :call && e.args[1] in OCCBIN_FUNCTIONS
        return Expr(:call, e.args[1], (occbin_expression(a, symboltable) for a in e.args[2:end])...)
    else
        error("occbin_constraints: unsupported expression $e")
    end
end

"""
    occbin_comparison(s, symboltable)

Parses one `bind` or `relax` string. Returns the comparison operator and the Julia code of its
two sides.
"""
function occbin_comparison(s::String, symboltable)
    e = Meta.parse(s)
    (e isa Expr && e.head == :call && length(e.args) == 3 && e.args[1] in OCCBIN_COMPARISONS) ||
        error("occbin_constraints: '$s' must be a single comparison (<, <=, > or >=)")
    return e.args[1], occbin_expression(e.args[2], symboltable), occbin_expression(e.args[3], symboltable)
end

"""
The compiled constraints of a model ([`make_occbin_difference`](@ref)). `d(Y, params, ys)` returns
`(binding, relax, err_binding, err_relax)`; `d.fill!(binding, relax, err_binding, err_relax, Y, params, ys)`
writes them into given matrices with at least `size(Y, 1)` rows (the solver's work arrays).
"""
struct OccbinDifference{F}
    fill!::F
    nc::Int
    thresholds::Vector{Any}   # for each constraint, its OccbinThreshold, or nothing
end

"""
A `bind` condition that compares one endogenous variable with an expression that doesn't change over
the periods (`inomnot <= inomlb`): the constraint binds in a period where the variable `variable` is
below (`below = true`) or above the level `level(params, ys)`, or perhaps equal to it.
"""
struct OccbinThreshold{F}
    variable::Int
    below::Bool
    level::F
end

# the OccbinThreshold of the comparison `lhs op rhs` (the code made by occbin_comparison), or nothing
function occbin_threshold(op, lhs, rhs)
    is_variable(e) = e isa Expr && e.head == :ref && e.args[1] == :Y
    is_constant(e) = !(e isa Expr) || (!is_variable(e) && all(is_constant, e.args))
    level(e) = @RuntimeGeneratedFunction(:(function (params::AbstractVector{Float64}, ys::AbstractVector{Float64})
                                               return Float64($e)
                                           end))
    if is_variable(lhs) && is_constant(rhs)
        return OccbinThreshold(lhs.args[3], op in (:<, :<=), level(rhs))
    elseif is_constant(lhs) && is_variable(rhs)
        return OccbinThreshold(rhs.args[3], op in (:>, :>=), level(lhs))
    end
    return nothing
end

function (d::OccbinDifference)(Y::AbstractMatrix{Float64}, params::AbstractVector{Float64}, ys::AbstractVector{Float64})
    n = size(Y, 1)
    binding = falses(n, d.nc)
    relax = falses(n, d.nc)
    err_binding = Matrix{Float64}(undef, n, d.nc)
    err_relax = Matrix{Float64}(undef, n, d.nc)
    d.fill!(binding, relax, err_binding, err_relax, Y, params, ys)
    return binding, relax, err_binding, err_relax
end

"""
    make_occbin_difference(constraints, symboltable)

Builds the function `(Y, params, ys) -> (binding, relax, err_binding, err_relax)` (an
[`OccbinDifference`](@ref)), where `Y` is a path in levels (periods × endogenous variables,
declaration order) and each output has one column per constraint. Ported from the
`occbin_difference` function generated by the Dynare 7.2 preprocessor.
"""
function make_occbin_difference(constraints::Vector{OccbinConstraint}, symboltable)
    body = Expr[]
    thresholds = Any[]
    for (c, constraint) in enumerate(constraints)
        op, lhs, rhs = occbin_comparison(constraint.bind, symboltable)
        push!(thresholds, occbin_threshold(op, lhs, rhs))
        push!(body, :(binding[t, $c] = $(Expr(:call, op, lhs, rhs))))
        push!(body, :(err_binding[t, $c] = abs(($lhs) - ($rhs))))
        if isempty(constraint.relax)
            push!(body, :(relax[t, $c] = !binding[t, $c]))
            push!(body, :(err_relax[t, $c] = err_binding[t, $c]))
        else
            op, lhs, rhs = occbin_comparison(constraint.relax, symboltable)
            push!(body, :(relax[t, $c] = $(Expr(:call, op, lhs, rhs))))
            push!(body, :(err_relax[t, $c] = abs(($lhs) - ($rhs))))
        end
    end
    ex = quote
        function (binding, relax, err_binding, err_relax, Y::AbstractMatrix{Float64}, params::AbstractVector{Float64},
                  ys::AbstractVector{Float64})
            @inbounds for t in 1:size(Y, 1)
                $(body...)
            end
            return nothing
        end
    end
    return OccbinDifference(@RuntimeGeneratedFunction(ex.args[2]), length(constraints), thresholds)
end
