function planner_objective!(context, field) end

"""
    ramsey_model!(context, field)

`ramsey_model` command: the preprocessor has already added the Lagrange multipliers and the first-order
conditions of the planner to the model, and gives the option `planner_discount` as the value of the parameter
`optimal_policy_discount_factor`. What is left is to compute the steady state as the one of a Ramsey
problem (`evaluate_ramsey_steady_state!`; MATLAB's `options_.ramsey_policy`), with `instruments`, the variables
that a `steady_state_model` block takes as given (MATLAB's `options_.instruments`).
"""
function ramsey_model!(context::Context, field::Dict{String,Any})
    instruments = String[]
    for (k, v) in pairs(get(field, "options", Dict{String,Any}()))
        if k == "instruments"
            instruments = String[string(s) for s in (v isa AbstractDict ? v["symbol_list"] : v)]
        else
            error("ramsey_model: option $k is not supported by Dynare.jl")
        end
    end
    for v in instruments
        haskey(context.symboltable, v) && context.symboltable[v].symboltype == Endogenous ||
            error("ramsey_model: the instrument $v is not an endogenous variable")
    end
    context.modfileinfo.has_ramsey_model = true
    context.modfileinfo.ramsey_instruments = instruments
    return nothing
end
