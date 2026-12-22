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
# the sources the loaded functions were made from (see complex_model_functions)
const loaded_sources = Ref{Vector{Union{Nothing, String}}}(Union{Nothing, String}[])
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
    # the sources of the complex copy (made when first needed, see complex_model_functions)
    loaded_sources[] = sources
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

#
# MATLAB's complex arithmetic: the fallback of a real evaluation that leaves the real domain
#
# In MATLAB, `x^a` with `x < 0` and a non-integer `a`, `log(x)`, `log10(x)` and `sqrt(x)` with
# `x < 0` return complex numbers and the computation goes on; MATLAB stores a result whose
# imaginary part is exactly zero as a real number (after every operation and when an element is
# read from a complex array), so that e.g. `0*h^(1-alpha)` with `h < 0` is the real 0. In Julia the
# same operations on real numbers raise a `DomainError`. The functions below make a second copy of
# the generated model functions in which every arithmetic operation follows MATLAB: the arguments
# and the result of each operation are "narrowed" (a complex number with a zero imaginary part
# becomes real), the domain-extending functions return complex numbers, comparisons compare real
# parts. The copy accepts real or complex arguments and writes into complex arrays. It is made when
# first needed (one `DomainError`), from the sources of the loaded functions; what a caller does with
# a complex result depends on the MATLAB code it ports (see `real_or_nan!` and the callers).

@inline mnarrow(x::Number) = x
@inline mnarrow(z::Complex) = iszero(imag(z)) ? real(z) : z

m_plus(a) = mnarrow(+mnarrow(a))
m_plus(a, b) = mnarrow(mnarrow(a) + mnarrow(b))
m_plus(a, b, c, d...) = m_plus(m_plus(a, b), c, d...)
m_minus(a) = mnarrow(-mnarrow(a))
m_minus(a, b) = mnarrow(mnarrow(a) - mnarrow(b))
m_times(a, b) = mnarrow(mnarrow(a) * mnarrow(b))
m_times(a, b, c, d...) = m_times(m_times(a, b), c, d...)
m_div(a, b) = mnarrow(mnarrow(a) / mnarrow(b))
function m_pow(a, b)
    a = mnarrow(a)
    b = mnarrow(b)
    if a isa Real && b isa Real
        # MATLAB: a negative number to a non-integer power is complex
        return (a < 0 && !isinteger(b)) ? mnarrow(complex(float(a))^b) : a^b
    end
    return mnarrow(complex(float(a))^b)
end
function m_log(a)
    a = mnarrow(a)
    return (a isa Real && a < 0) ? mnarrow(log(complex(float(a)))) : mnarrow(log(a))
end
function m_log10(a)
    a = mnarrow(a)
    return (a isa Real && a < 0) ? mnarrow(log10(complex(float(a)))) : mnarrow(log10(a))
end
function m_sqrt(a)
    a = mnarrow(a)
    return (a isa Real && a < 0) ? mnarrow(sqrt(complex(float(a)))) : mnarrow(sqrt(a))
end
# functions that are real on the real line: the complex function for complex arguments
for f in (:exp, :abs, :sign, :sin, :cos, :tan, :atan, :sinh, :cosh, :tanh, :asinh, :cbrt)
    mf = Symbol(:m_, f)
    @eval $mf(a) = mnarrow($f(mnarrow(a)))
end
# MATLAB compares the real parts of complex numbers
for (op, mop) in ((:<, :m_lt), (:>, :m_gt), (:<=, :m_le), (:>=, :m_ge))
    @eval $mop(a, b) = $op(real(mnarrow(a)), real(mnarrow(b)))
end
# MATLAB's max and min of complex numbers compare their moduli
function m_max(a, b)
    a = mnarrow(a)
    b = mnarrow(b)
    (a isa Real && b isa Real) && return max(a, b)
    return abs(a) >= abs(b) ? a : b
end
function m_min(a, b)
    a = mnarrow(a)
    b = mnarrow(b)
    (a isa Real && b isa Real) && return min(a, b)
    return abs(a) <= abs(b) ? a : b
end
m_max(a, b, c, d...) = m_max(m_max(a, b), c, d...)
m_min(a, b, c, d...) = m_min(m_min(a, b), c, d...)
# atan(y, x) (MATLAB's atan2, which rejects complex arguments: a MethodError here)
m_atan(a, b) = atan(mnarrow(a), mnarrow(b))
# getPowerDeriv.m (Dynare 7.2), in MATLAB's arithmetic
function m_get_power_deriv(x, p, k)
    x = mnarrow(x)
    p = mnarrow(p)
    if abs(x) < 1e-12 && real(p) >= 0 && k > real(p) && abs(p - round(real(p))) < 1e-12
        return 0.0
    end
    dxp = m_pow(x, m_minus(p, k))
    for i in 0:k-1
        dxp = m_times(dxp, p)
        p = m_minus(p, 1)
    end
    return dxp
end

const MATLAB_OPERATIONS = Dict{Symbol,Symbol}(
    :+ => :m_plus, :- => :m_minus, :* => :m_times, :/ => :m_div, :^ => :m_pow,
    :log => :m_log, :log10 => :m_log10, :sqrt => :m_sqrt,
    :exp => :m_exp, :abs => :m_abs, :sign => :m_sign, :sin => :m_sin, :cos => :m_cos, :tan => :m_tan,
    :atan => :m_atan, :sinh => :m_sinh, :cosh => :m_cosh, :tanh => :m_tanh, :asinh => :m_asinh,
    :cbrt => :m_cbrt, :< => :m_lt, :> => :m_gt, :<= => :m_le, :>= => :m_ge, :max => :m_max,
    :min => :m_min, :get_power_deriv => :m_get_power_deriv)

"""
    matlab_arithmetic(expr)

The source of a generated model function rewritten for MATLAB's arithmetic: the type annotations
of the arguments are removed (the function accepts real or complex arrays), and every call of an
arithmetic operation or elementary function of `MATLAB_OPERATIONS` calls its MATLAB counterpart.
`@assert` lines are kept as they are; the calls of a temporary-terms function to those of lower
order are removed (the callers of the copy call them in order). Other functions (`erf`, `normcdf`, `asin`, `acos`, `acosh`,
`atanh`, external functions, ...) are not rewritten: with complex arguments they raise an error,
which the callers treat as a failed evaluation (MATLAB's `erf` rejects complex arguments too; for
the inverse trigonometric functions MATLAB would return complex numbers: not ported).
"""
function matlab_arithmetic(ex)
    ex isa Expr || return ex
    if ex.head === :function
        sig = ex.args[1]
        if sig isa Expr && sig.head === :call
            sig = Expr(:call, sig.args[1], (a isa Expr && a.head === :(::) ? a.args[1] : a for a in sig.args[2:end])...)
        end
        return Expr(:function, sig, matlab_arithmetic(ex.args[2]))
    elseif ex.head === :macrocall && ex.args[1] === Symbol("@assert")
        return ex
    elseif ex.head === :call && ex.args[1] isa Symbol && occursin(r"^Sparse(Dynamic|Static)(Resid|G[0-9])TT!$", String(ex.args[1]))
        # a TT function calls the TT functions of lower order (the real ones, which take real
        # arguments): the callers of the copy call them in order (complex_dynamic_derivatives!, ...)
        return nothing
    elseif ex.head === :call && ex.args[1] isa Symbol && haskey(MATLAB_OPERATIONS, ex.args[1])
        return Expr(:call, MATLAB_OPERATIONS[ex.args[1]], (matlab_arithmetic(a) for a in ex.args[2:end])...)
    end
    return Expr(ex.head, (matlab_arithmetic(a) for a in ex.args)...)
end

make_complex_function(source::Nothing) = (x...) -> nothing
make_complex_function(source::String) = @RuntimeGeneratedFunction(matlab_arithmetic(Meta.parse(source)))

"""
    ComplexModelFunctions

The generated model functions in MATLAB's arithmetic (see [`matlab_arithmetic`](@ref)), for the
loaded functions whose fingerprint is `fingerprint`: residuals and first, second and third
derivatives of the dynamic and static models, with their temporary terms; the
`steady_state_model` block (`steady_state!`, `nothing`-returning if there is none) and the static
auxiliary variables.
"""
struct ComplexModelFunctions
    fingerprint::UInt64
    SparseDynamicG1!::Any
    SparseDynamicG1TT!::Any
    SparseDynamicG2!::Any
    SparseDynamicG2TT!::Any
    SparseDynamicG3!::Any
    SparseDynamicG3TT!::Any
    SparseDynamicResid!::Any
    SparseDynamicResidTT!::Any
    SparseStaticG1!::Any
    SparseStaticG1TT!::Any
    SparseStaticG2!::Any
    SparseStaticG2TT!::Any
    SparseStaticG3!::Any
    SparseStaticG3TT!::Any
    SparseStaticResid!::Any
    SparseStaticResidTT!::Any
    steady_state!::Any
    static_auxiliary_variables!::Any
end

const complex_functions = Ref{Any}(nothing)

"""
    complex_model_functions() -> ComplexModelFunctions

The loaded model functions in MATLAB's arithmetic, made from the same sources the first time they
are needed for the loaded functions (under `load_lock`; the copy belongs to the loaded functions'
fingerprint and is made again after another model's functions are loaded). Making it doesn't
replace the real functions, so it is allowed inside a parallel region.
"""
function complex_model_functions()
    cf = complex_functions[]
    (cf isa ComplexModelFunctions && cf.fingerprint == loaded_fingerprint[] && cf.fingerprint != 0) && return cf
    return lock(load_lock) do
        fp = loaded_fingerprint[]
        fp == 0 && error("no model functions are loaded")
        cf = complex_functions[]
        (cf isa ComplexModelFunctions && cf.fingerprint == fp) && return cf
        sources = loaded_sources[]
        cf = ComplexModelFunctions(fp, (make_complex_function(sources[i]) for i in (1:16..., 19, 21))...)
        complex_functions[] = cf
        return cf
    end
end

"""
    complex_dynamic_resid!(T, residual, y, x, params, steady_state)
    complex_dynamic_derivatives!(T, nzval, y, x, params, steady_state)
    complex_static_resid!(T, residual, y, x, params)
    complex_static_derivatives!(T, nzval, y, x, params)

The residuals, or the nonzero values of the Jacobian, of the dynamic or static model evaluated in
MATLAB's arithmetic (`T`, `residual`, `nzval`: `Vector{ComplexF64}`; `y`, `x`, `params`,
`steady_state`: real or complex).
"""
function complex_dynamic_resid!(T, residual, y, x, params, steady_state)
    cf = complex_model_functions()
    cf.SparseDynamicResidTT!(T, y, x, params, steady_state)
    cf.SparseDynamicResid!(T, residual, y, x, params, steady_state)
    return nothing
end

function complex_dynamic_derivatives!(T, nzval, y, x, params, steady_state)
    cf = complex_model_functions()
    cf.SparseDynamicResidTT!(T, y, x, params, steady_state)
    cf.SparseDynamicG1TT!(T, y, x, params, steady_state)
    cf.SparseDynamicG1!(T, nzval, y, x, params, steady_state)
    return nothing
end

function complex_static_resid!(T, residual, y, x, params)
    cf = complex_model_functions()
    cf.SparseStaticResidTT!(T, y, x, params)
    cf.SparseStaticResid!(T, residual, y, x, params)
    return nothing
end

function complex_static_derivatives!(T, nzval, y, x, params)
    cf = complex_model_functions()
    cf.SparseStaticResidTT!(T, y, x, params)
    cf.SparseStaticG1TT!(T, y, x, params)
    cf.SparseStaticG1!(T, nzval, y, x, params)
    return nothing
end

"""
    fallback_failure(e) -> Bool

Whether an exception raised by the model functions in MATLAB's arithmetic is a failure of the
evaluation (a `DomainError` of a function that is not rewritten, `asin(2)`, ..., or a function
that doesn't take complex arguments, as MATLAB's `erf`) rather than an error of the copy itself (a
`MethodError` of a generated function: the copy calls a real one), which is rethrown.
"""
fallback_failure(e) = e isa DomainError ||
    (e isa MethodError && !(e.f isa RuntimeGeneratedFunctions.RuntimeGeneratedFunction))

"""
    complex_steady_state!(ys, exo, params)

The `steady_state_model` block in MATLAB's arithmetic (`ys` and `params`: `Vector{ComplexF64}`),
then the static auxiliary variables.
"""
function complex_steady_state!(ys, exo, params)
    cf = complex_model_functions()
    cf.steady_state!(ys, exo, params)
    return ys
end

function complex_static_auxiliary_variables!(ys, exo, params)
    cf = complex_model_functions()
    cf.static_auxiliary_variables!(ys, exo, params)
    return ys
end

"""
    real_or_nan!(dest, z) -> dest

`dest[i] = real(z[i])` where the imaginary part of `z[i]` is exactly zero, `NaN` elsewhere: what
the MEX file `perfect_foresight_problem` of Dynare 7.2 does with the complex residuals and
Jacobian that the MATLAB model functions return (`cmplxToReal` in
`mex/sources/perfect_foresight_problem/DynamicModelCaller.cc`).
"""
function real_or_nan!(dest::AbstractArray{<:Real}, z::AbstractArray)
    @inbounds for i in eachindex(dest, z)
        dest[i] = iszero(imag(z[i])) ? real(z[i]) : NaN
    end
    return dest
end

"""
    dynamic_resid_real_or_nan!(T, residual, y, x, params, steady_state) -> Bool
    dynamic_derivatives_real_or_nan!(T, nzval, y, x, params, steady_state) -> Bool
    static_resid_real_or_nan!(T, residual, y, x, params) -> Bool
    static_derivatives_real_or_nan!(T, nzval, y, x, params) -> Bool

The fallback of a real evaluation that raised a `DomainError`: the evaluation in MATLAB's
arithmetic, with a complex element replaced by `NaN` ([`real_or_nan!`](@ref)). Returns `false`
(and fills the output with `NaN`) when the evaluation in MATLAB's arithmetic fails too. `T` is the
real work vector of the temporary terms (only its length is used).
"""
function dynamic_resid_real_or_nan!(T, residual, y, x, params, steady_state)
    Tc = zeros(ComplexF64, length(T))
    rc = zeros(ComplexF64, length(residual))
    try
        complex_dynamic_resid!(Tc, rc, y, x, params, steady_state)
    catch e
        fallback_failure(e) || rethrow()
        fill!(residual, NaN)
        return false
    end
    real_or_nan!(residual, rc)
    return true
end

function dynamic_derivatives_real_or_nan!(T, nzval, y, x, params, steady_state)
    Tc = zeros(ComplexF64, length(T))
    zc = zeros(ComplexF64, length(nzval))
    try
        complex_dynamic_derivatives!(Tc, zc, y, x, params, steady_state)
    catch e
        fallback_failure(e) || rethrow()
        fill!(nzval, NaN)
        return false
    end
    real_or_nan!(nzval, zc)
    return true
end

function static_resid_real_or_nan!(T, residual, y, x, params)
    Tc = zeros(ComplexF64, length(T))
    rc = zeros(ComplexF64, length(residual))
    try
        complex_static_resid!(Tc, rc, y, x, params)
    catch e
        fallback_failure(e) || rethrow()
        fill!(residual, NaN)
        return false
    end
    real_or_nan!(residual, rc)
    return true
end

function static_derivatives_real_or_nan!(T, nzval, y, x, params)
    Tc = zeros(ComplexF64, length(T))
    zc = zeros(ComplexF64, length(nzval))
    try
        complex_static_derivatives!(Tc, zc, y, x, params)
    catch e
        fallback_failure(e) || rethrow()
        fill!(nzval, NaN)
        return false
    end
    real_or_nan!(nzval, zc)
    return true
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
