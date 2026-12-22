module DFunctions

using RuntimeGeneratedFunctions
using SparseArrays
using StatsFuns
using AxisArrayTables

RuntimeGeneratedFunctions.init(@__MODULE__)

# The generated functions below (SparseDynamicG1!, ..., steady_state!) are globals of this module:
# those of the last model loaded. `loaded_fingerprint[]` identifies them: a fingerprint of the
# sources they were made from (0 when none is loaded), and `loaded_path[]` is the absolute path of
# the model's folder (`<path>/model/julia/` holds the files the preprocessor wrote). The parser
# records the same pair in the context (`context.workspaces[:model_functions]`, a
# `ModelFunctionsKey`), and `Dynare.ensure_model_functions!(context)` loads the functions of the
# context's model again when another model's are loaded.

"""
    ModelFunctionsKey(path, fingerprint)

Identifies the generated functions of a context's model: the absolute path of the model's folder
(the preprocessor wrote the functions in `<path>/model/julia/`) and the fingerprint of the sources
they were made from ([`sources_fingerprint`](@ref)). Stored by the parser in
`context.workspaces[:model_functions]`; see `Dynare.ensure_model_functions!`.
"""
struct ModelFunctionsKey
    path::String
    fingerprint::UInt64
end

const loaded_fingerprint = Ref{UInt64}(0)
const loaded_path = Ref{String}("")
# taken by every (re)load of the functions
const load_lock = ReentrantLock()
# number of parallel regions running (tasks that evaluate the functions): no reload while > 0
const parallel_regions = Threads.Atomic{Int}(0)

# the files of <path>/model/julia/ that are loaded, in this order (a missing file gives a function
# that does nothing, or no steady_state! for SteadyState2.jl)
const MODEL_FUNCTION_FILES = (
    "SparseDynamicG1!.jl", "SparseDynamicG1TT!.jl", "SparseDynamicG2!.jl", "SparseDynamicG2TT!.jl",
    "SparseDynamicG3!.jl", "SparseDynamicG3TT!.jl", "SparseDynamicResid!.jl", "SparseDynamicResidTT!.jl",
    "SparseStaticG1!.jl", "SparseStaticG1TT!.jl", "SparseStaticG2!.jl", "SparseStaticG2TT!.jl",
    "SparseStaticG3!.jl", "SparseStaticG3TT!.jl", "SparseStaticResid!.jl", "SparseStaticResidTT!.jl",
    "DynamicParamsDerivs.jl", "StaticParamsDerivs.jl", "SteadyState2.jl", "DynamicSetAuxiliarySeries.jl",
    "SetAuxiliaryVariables.jl")

"""
    read_model_sources(modelname) -> Vector{Union{Nothing, String}}

The sources of the generated functions of `modelname` (`<modelname>/model/julia/`, in the order of
`MODEL_FUNCTION_FILES`; `nothing` for a missing file), as `load_dynare_function` reads them.
"""
function read_model_sources(modelname::String)
    function_root = "$(modelname)/model/julia/"
    return Union{Nothing, String}[isfile("$(function_root)$(f)") ? join(readlines("$(function_root)$(f)"), "\n") : nothing
                                  for f in MODEL_FUNCTION_FILES]
end

"""
    sources_fingerprint(sources) -> UInt64

A fingerprint of the sources of a model's generated functions (64-bit FNV-1a of the file names,
which files exist and their text; never 0). Unlike `hash`, it is the same in every Julia session
and version, so that a context saved to a file and read again can be checked against the files.
"""
function sources_fingerprint(sources::AbstractVector)
    h = 0xcbf29ce484222325
    fnv(h, b::UInt8) = (h ⊻ b) * 0x00000100000001b3
    for (f, s) in zip(MODEL_FUNCTION_FILES, sources)
        for b in codeunits(f)
            h = fnv(h, b)
        end
        h = fnv(h, s === nothing ? 0x01 : 0x02)
        if s !== nothing
            for b in codeunits(s)
                h = fnv(h, b)
            end
        end
        h = fnv(h, 0xff)
    end
    return h == 0 ? UInt64(1) : h
end

make_dynare_function(source::Nothing) = (x...) -> nothing
make_dynare_function(source::String) = @RuntimeGeneratedFunction(Meta.parse(source))

function make_steady_state_function(source::Nothing)
    return (nothing, Int[])
end
function make_steady_state_function(source::String)
    expr = Meta.parse(source)
    return (@RuntimeGeneratedFunction(expr), get_analytical_variables(expr))
end

"""
    install_model_functions!(sources, path, fingerprint) -> analytical_variables

Makes the generated functions from `sources` (see [`read_model_sources`](@ref)) and assigns them to
the globals of this module, then records `fingerprint` and `path` as those of the loaded functions.
Returns the indices of the variables that the steady_state_model block computes.
"""
function install_model_functions!(sources::AbstractVector, path::String, fingerprint::UInt64)
    # while the globals are replaced, they belong to no model
    loaded_fingerprint[] = 0
    global SparseDynamicG1! = make_dynare_function(sources[1])
    global SparseDynamicG1TT! = make_dynare_function(sources[2])
    global SparseDynamicG2! = make_dynare_function(sources[3])
    global SparseDynamicG2TT! = make_dynare_function(sources[4])
    global SparseDynamicG3! = make_dynare_function(sources[5])
    global SparseDynamicG3TT! = make_dynare_function(sources[6])
    global SparseDynamicResid! = make_dynare_function(sources[7])
    global SparseDynamicResidTT! = make_dynare_function(sources[8])
    global SparseStaticG1! = make_dynare_function(sources[9])
    global SparseStaticG1TT! = make_dynare_function(sources[10])
    global SparseStaticG2! = make_dynare_function(sources[11])
    global SparseStaticG2TT! = make_dynare_function(sources[12])
    global SparseStaticG3! = make_dynare_function(sources[13])
    global SparseStaticG3TT! = make_dynare_function(sources[14])
    global SparseStaticResid! = make_dynare_function(sources[15])
    global SparseStaticResidTT! = make_dynare_function(sources[16])
    global SparseDynamicParametersDerivatives! = make_dynare_function(sources[17])
    global SparseStaticParametersDerivatives! = make_dynare_function(sources[18])
    global steady_state!
    (steady_state!, analytical_variables) = make_steady_state_function(sources[19])
    global dynamic_auxiliary_variables! = make_dynare_function(sources[20])
    global static_auxiliary_variables! = make_dynare_function(sources[21])
    loaded_path[] = path
    loaded_fingerprint[] = fingerprint
    return analytical_variables
end

"""
    load_model_functions(modelname) -> analytical_variables

Loads the generated functions of `modelname` (`<modelname>/model/julia/`) into the globals of this
module; `loaded_fingerprint[]` and `loaded_path[]` then identify them (see `ModelFunctionsKey`).
"""
function load_model_functions(modelname::String)
    lock(load_lock) do
        sources = read_model_sources(modelname)
        return install_model_functions!(sources, abspath(modelname), sources_fingerprint(sources))
    end
end


nearbyint(x::T) where {T<:Real} =
    (abs((x) - floor(x)) < abs((x) - ceil(x)) ? floor(x) : ceil(x))

function get_power_deriv(x, p, k)
    if (abs(x) < 1e-12 && p > 0 && k > p && abs(p - nearbyint(p)) < 1e-12)
        return 0.0
    else
        dxp = x^(p - k)
        for i = 1:k
            dxp *= p
            p -= 1
        end
        return dxp
    end
end

function dynamic_resid!(
    T::AbstractVector{<:Real},
    residual::AbstractVector{<:Real},
    y::AbstractVector{<:Real},
    x::AbstractVector{<:Real},
    params::AbstractVector{<:Real},
    steady_state::AbstractVector{<:Real},
)
    SparseDynamicResidTT!(T, y, x, params, steady_state)
    SparseDynamicResid!(T, residual, y, x, params, steady_state)
    return nothing
end

dynamic_derivatives!(
    T::AbstractVector{<:Real},
    g1::AbstractMatrix{<:Real},
    y::AbstractVector{<:Real},
    x::AbstractVector{<:Real},
    params::AbstractVector{<:Real},
    steady_state::AbstractVector{<:Real}
) = dynamic_derivatives!(T, g1.nzval, y, x, params, steady_state)

function dynamic_derivatives!(
    T::AbstractVector{<:Real},
    nzval::AbstractVector{<:Real},
    y::AbstractVector{<:Real},
    x::AbstractVector{<:Real},
    params::AbstractVector{<:Real},
    steady_state::AbstractVector{<:Real},
)
    SparseDynamicResidTT!(T, y, x, params, steady_state)
    SparseDynamicG1TT!(T, y, x, params, steady_state)
    SparseDynamicG1!(T, nzval, y, x, params, steady_state)
    return nothing
end

function dynamic_derivatives2!(
    T::AbstractVector{<:Real},
    d2::AbstractVector{<:Real},
    y::AbstractVector{<:Real},
    x::AbstractVector{<:Real},
    params::AbstractVector{<:Real},
    steady_state::AbstractVector{<:Real},
)
    SparseDynamicResidTT!(T, y, x, params, steady_state)
    SparseDynamicG1TT!(T, y, x, params, steady_state)
    SparseDynamicG2TT!(T, y, x, params, steady_state)
    SparseDynamicG2!(T, d2, y, x, params, steady_state)
    return nothing
end

function dynamic_derivatives3!(
    T::Vector{<:Real},
    d3::AbstractVector{<:Real},
    y::Vector{<:Real},
    x::AbstractVector{<:Real},
    params::Vector{<:Real},
    steady_state::Vector{<:Real},
)
    SparseDynamicResidTT!(T, y, x, params, steady_state)
    SparseDynamicG1TT!(T, y, x, params, steady_state)
    SparseDynamicG2TT!(T, y, x, params, steady_state)
    SparseDynamicG3TT!(T, y, x, params, steady_state)
    SparseDynamicG3!(T, d3, y, x, params, steady_state)
    return nothing
end

function dynamic!(
    T::AbstractVector{<:Real},
    residual::AbstractVector{<:Real},
    y::AbstractVector{<:Real},
    x::AbstractVector{<:Real},
    params::AbstractVector{<:Real},
    steady_state::AbstractVector{<:Real},
)
    dynamic_resid!(T, residual, y, x, params, steady_state)
    return nothing
end

function dynamic!(
    T::AbstractVector{<:Real},
    residual::AbstractVector{<:Real},
    g1::AbstractMatrix{<:Real},
    y::AbstractVector{<:Real},
    x::AbstractVector{<:Real},
    params::AbstractVector{<:Real},
    steady_state::AbstractVector{<:Real},
)
    dynamic_resid!(T, residual, y, x, params, steady_state)
    dynamic_derivatives!(T, g1, y, x, params, steady_state)
    return nothing
end

function dynamic!(
    T::AbstractVector{<:Real},
    residual::AbstractVector{<:Real},
    g1::AbstractMatrix{<:Real},
    g2::AbstractMatrix{<:Real},
    y::AbstractVector{<:Real},
    x::AbstractVector{<:Real},
    params::AbstractVector{<:Real},
    steady_state::AbstractVector{<:Real},
)
    dynamic_resid!(T, residual, y, x, params, steady_state)
    dynamic_derivatives!(T, g1, y, x, params, steady_state)
    dynamic_derivatives2!(T, g2, y, x, params, steady_state)
    return nothing
end

function dynamic!(
    T::AbstractVector{<:Real},
    residual::AbstractVector{<:Real},
    g1::AbstractMatrix{<:Real},
    g2::AbstractMatrix{<:Real},
    g3::AbstractMatrix{<:Real},
    y::AbstractVector{<:Real},
    x::AbstractVector{<:Real},
    params::AbstractVector{<:Real},
    steady_state::AbstractVector{<:Real},
)
    dynamic_resid!(T, residual, y, x, params, steady_state)
    dynamic_derivatives!(T, g1, y, x, params, steady_state)
    dynamic_derivatives2!(T, g2, y, x, params, steady_state)
    dynamic_derivatives3!(T, g3, y, x, params, steady_state)
    return nothing
end

function static_resid!(
    T::AbstractVector{<:Real},
    residual::AbstractVector{<:Real},
    y::AbstractVector{<:Real},
    x::AbstractVector{<:Real},
    params::AbstractVector{<:Real},
)
    SparseStaticResidTT!(T, y, x, params)
    SparseStaticResid!(T, residual, y, x, params)
    return nothing
end

function static_derivatives!(
    T::Vector{<:Real},
    g1::AbstractMatrix{<:Real},
    y::Vector{<:Real},
    x::AbstractVector{<:Real},
    params::Vector{<:Real},
)
    SparseStaticResidTT!(T, y, x, params)
    SparseStaticG1TT!(T, y, x, params)
    SparseStaticG1!(T, g1.nzval, y, x, params)
    return nothing
end

function static_derivatives2!(
    T::Vector{<:Real},
    g2::AbstractMatrix{<:Real},
    y::Vector{<:Real},
    x::AbstractVector{<:Real},
    params::Vector{<:Real},
)
    SparseStaticResidTT!(T, y, x, params)
    SparseStaticG1TT!(T, y, x, params)
    SparseStaticG2TT!(T, y, x, params)
    SparseStaticG2!(T, g2.nzval, y, x, params)
    return nothing
end

function static_derivatives3!(
    T::Vector{<:Real},
    g3::AbstractMatrix{<:Real},
    y::Vector{<:Real},
    x::AbstractVector{<:Real},
    params::Vector{<:Real},
)
    SparseStaticResidTT!(T, y, x, params)
    SparseStaticG1TT!(T, y, x, params)
    SparseStaticG2TT!(T, y, x, params)
    SparseStaticG3TT!(T, y, x, params)
    SparseStaticG3!(T, g3.nzval, y, x, params)
    return nothing
end

function static!(
    T::AbstractVector{<:Real},
    residual::AbstractVector{<:Real},
    y::AbstractVector{<:Real},
    x::AbstractVector{<:Real},
    params::AbstractVector{<:Real},
)
    static_resid!(T, residual, y, x, params)
    return nothing
end

function static!(
    T::AbstractVector{<:Real},
    residual::AbstractVector{<:Real},
    g1::AbstractMatrix{<:Real},
    y::AbstractVector{<:Real},
    x::AbstractVector{<:Real},
    params::AbstractVector{<:Real},
)
    static_resid!(T, residual, y, x, params)
    static_derivatives!(T, g1, y, x, params)
    return nothing
end

function static!(
    T::AbstractVector{<:Real},
    residual::AbstractVector{<:Real},
    g1::AbstractMatrix{<:Real},
    g2::AbstractMatrix{<:Real},
    y::AbstractVector{<:Real},
    x::AbstractVector{<:Real},
    params::AbstractVector{<:Real},
)
    static_resid!(T, residual, y, x, params)
    static_derivatives!(T, g1, y, x, params)
    static_derivatives2!(T, g2, y, x, params)
    return nothing
end

function static!(
    T::AbstractVector{<:Real},
    residual::AbstractVector{<:Real},
    g1::AbstractMatrix{<:Real},
    g2::AbstractMatrix{<:Real},
    g3::AbstractMatrix{<:Real},
    y::AbstractVector{<:Real},
    x::AbstractVector{<:Real},
    params::AbstractVector{<:Real},
)
    static_resid!(T, residual, y, x, params)
    static_derivatives!(T, g1, y, x, params)
    static_derivatives2!(T, g2, y, x, params)
    static_derivatives3!(T, g3, y, x, params)
    return nothing
end


function load_dynare_function(modname::String; head = 1, tail = 0)::Function
    if isfile(modname)
        fun = readlines(modname)
        return (@RuntimeGeneratedFunction(Meta.parse(join(fun[head:end-tail], "\n"))))
    else
        return (x...) -> nothing
    end

end

function load_set_dynamic_auxiliary_variables(modelname::String)
    source = []
    functionstart = false
    for line in readlines("$(modelname)DynamicSetAuxiliarySeries.jl", keep = true)
        if startswith(line, "function")
            functionstart = true
        end
        if functionstart
            push!(source, line)
            if startswith(line, "end")
                push!(source, "end")
                break
            end
        end
    end
    exp1 = Meta.parse(join(source, "\n"))
    return (@RuntimeGeneratedFunction(exp1))
end

function load_steady_state_function(modname::String)
    if isfile(modname)
        fun = readlines(modname)
        expr = Meta.parse(join(fun, "\n"))
        analytical_variables = get_analytical_variables(expr)
        return (@RuntimeGeneratedFunction(expr), analytical_variables)
    else
        return (nothing, [])
    end
end

function get_analytical_variables(expr::Expr)
    block = expr.args[2].args[3].args[3]
    @assert  block.head == :block
    indices = Int64[]
    for a in block.args
        if (isa(a, Expr)
            && a.head == :(=)
            && isa(a.args[1], Expr)
            && a.args[1].args[1] == :ys_)
            push!(indices, a.args[1].args[2])
        end
    end

    return sort(unique(indices))
end

end # end module
