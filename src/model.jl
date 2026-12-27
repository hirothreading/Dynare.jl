using LinearAlgebra
using SparseArrays
using Suppressor

export get_de, get_abc, inverse_order_of_dynare_decision_rule

struct DynamicWs
    dynamic_variables::Vector{Float64}
    exogenous_variables::Vector{Float64}
    residuals::Vector{Float64}
    derivatives::Vector{SparseMatrixCSC{Float64, Int}}
    temporary_values::Vector{Float64}
    function DynamicWs(
        endogenous_nbr::Int,
        exogenous_nbr::Int,
        tmp_nbr::Int,
        colptr::AbstractVector{Int},
        rowval::AbstractVector{Int};
        order = 1,
        equation_nbr::Int = endogenous_nbr   # fewer with discretionary_policy
    )
        dynamic_variables = Vector{Float64}(undef, 3*endogenous_nbr)
        exogenous_variables = Vector{Float64}(undef, exogenous_nbr)
        residuals = Vector{Float64}(undef, equation_nbr)
        derivatives = [SparseMatrixCSC(equation_nbr,
                                       (3*endogenous_nbr + exogenous_nbr),
                                       colptr,
                                       rowval,
                                       similar(rowval, Float64))
                       ]
        for i = 2:order
            push!(derivatives,
                  zeros(endogenous_nbr,
                        (3*endogenous_nbr + exogenous_nbr)^i)
                  )
        end
        temporary_values = Vector{Float64}(undef, tmp_nbr)
        new(
            dynamic_variables,
            exogenous_variables,
            residuals,
            derivatives,
            temporary_values,
        )
    end
end

"""
    ModelFunctionsError(msg)

Raised when the generated functions of a context's model can't be loaded (see
[`ensure_model_functions!`](@ref)). The estimation code, which turns most errors of a likelihood
evaluation into a penalty or a rejected draw, rethrows it.
"""
struct ModelFunctionsError <: Exception
    msg::String
end
Base.showerror(io::IO, e::ModelFunctionsError) = print(io, "ModelFunctionsError: ", e.msg)

"""
    ensure_model_functions!(context)

Makes sure that the generated functions of `DFunctions` are those of `context`'s model before they
are evaluated for `context`. They are globals of `DFunctions`, those of the last `.mod` file run (or
of the last context they were loaded for): a context kept from an earlier `.mod` file would
otherwise evaluate the other model's functions (wrong numbers if the sizes happen to agree, a
`BoundsError` or `DimensionMismatch` otherwise).

The parser records which functions are the model's in `context.workspaces[:model_functions]` (a
`DFunctions.ModelFunctionsKey`: the absolute path of the files the preprocessor wrote and a
fingerprint of their sources; `deepcopy` keeps it). If the loaded functions have another
fingerprint, they are loaded again from the files, after checking that the files still have the
context's fingerprint. Raises a [`ModelFunctionsError`](@ref) if the files are gone or have
changed (the `.mod` file was run again after an edit, or with other options: the context is stale
and the model must be run again), or if a reload is needed inside a parallel region (see
[`with_model_functions_frozen`](@ref)). A context without the key (not made by the parser, or saved
by an older version) is left as it is. Running the same unchanged `.mod` file twice gives the same
fingerprint: both contexts use the same functions, with no reload.

Cost when the right functions are loaded: a dictionary lookup and an integer comparison, no
allocation. Every function that evaluates the generated functions for a context calls it first
(the steady state, the first- and higher-order solutions, OccBin, `check`, perfect foresight,
extended path, the global methods, the initialization commands).
"""
@inline function ensure_model_functions!(context::Context)
    key = get(context.workspaces, :model_functions, nothing)
    key isa DFunctions.ModelFunctionsKey || return nothing
    key.fingerprint == DFunctions.loaded_fingerprint[] && return nothing
    reload_model_functions!(key)
    return nothing
end

@noinline function reload_model_functions!(key::DFunctions.ModelFunctionsKey)
    lock(DFunctions.load_lock) do
        # another task may have loaded them while this one waited
        key.fingerprint == DFunctions.loaded_fingerprint[] && return nothing
        DFunctions.parallel_regions[] > 0 &&
            throw(ModelFunctionsError("the generated functions loaded are not those of the model of $(key.path), " *
                                      "and they can't be loaded again while several tasks evaluate them: call " *
                                      "Dynare.ensure_model_functions!(context) before the parallel computation"))
        dir = joinpath(key.path, "model", "julia")
        isdir(dir) ||
            throw(ModelFunctionsError("the generated functions of the model of $(key.path) are not loaded (another " *
                                      ".mod file was run since), and the files the preprocessor wrote for it are gone " *
                                      "($dir doesn't exist): run the .mod file again"))
        sources = DFunctions.read_model_sources(key.path)
        DFunctions.sources_fingerprint(sources) == key.fingerprint ||
            throw(ModelFunctionsError("the generated functions of the model of $(key.path) are not loaded (another " *
                                      ".mod file was run since), and the files in $dir are no longer those this " *
                                      "context was made with (the .mod file was run again after a change, or files " *
                                      "were deleted): the context is stale; run the .mod file again and use the new context"))
        DFunctions.install_model_functions!(sources, key.path, key.fingerprint)
        return nothing
    end
    return nothing
end

"""
    with_model_functions_frozen(f)

Runs `f()`, during which several tasks evaluate the generated functions (copies of one context, as
the parallel finite differences of the mode search and of the Hessian, the parallel MCMC chains and
the parallel solves of the global methods): no reload of the functions may happen in that time,
since it would replace them under the other tasks. All copies of a context share its key, so none
needs a reload when the caller has called [`ensure_model_functions!`](@ref) on the context before;
a reload attempted inside `f` raises a [`ModelFunctionsError`](@ref) instead.
"""
function with_model_functions_frozen(f)
    Threads.atomic_add!(DFunctions.parallel_regions, 1)
    try
        return f()
    finally
        Threads.atomic_sub!(DFunctions.parallel_regions, 1)
    end
end

function DynamicWs(context::Context; order = 1)
    m = context.models[1]
    tmp_nbr = sum(m.dynamic_tmp_nbr[1:(order + 1)])
    # the preprocessor's dynamic functions take the deterministic exogenous variables (varexo_det)
    # after the stochastic ones: the Jacobian has 3n + nx + nxd columns
    return DynamicWs(m.endogenous_nbr,
                     m.exogenous_nbr + m.exogenous_deterministic_nbr,
                     tmp_nbr,
                     m.dynamic_g1_sparse_colptr,
                     m.dynamic_g1_sparse_rowval,
                     order = order,
                     equation_nbr = equation_nbr(context))
end

"""
    exogenous_with_det(context, xs) -> x

The exogenous argument of the preprocessor's static and dynamic functions: the stochastic exogenous
variables `xs` followed by the steady state of the deterministic exogenous variables (`varexo_det`;
MATLAB's `[oo_.exo_steady_state; oo_.exo_det_steady_state]` of resol.m and stochastic_solvers.m,
Dynare 7.2; zero when no `initval` sets them); `xs` itself in a model without `varexo_det`.
"""
function exogenous_with_det(context::Context, xs::AbstractVector{<:Real})
    nxd = context.models[1].exogenous_deterministic_nbr
    nxd == 0 && return xs
    length(xs) == context.models[1].exogenous_nbr ||
        error("exogenous_with_det: $(length(xs)) values for $(context.models[1].exogenous_nbr) exogenous variables")
    xds = context.results.model_results[1].trends.exogenous_det_steady_state
    return vcat(Vector{Float64}(xs), isempty(xds) ? zeros(nxd) : Vector{Float64}(xds))
end

struct StaticWs
    residuals::Vector{Float64}
    derivatives::Vector{SparseMatrixCSC}
    temporary_values::Vector{Float64}
    function StaticWs(
        endogenous_nbr::Int,
        tmp_nbr::Int,
        colptr::AbstractVector{Int},
        rowval::AbstractVector{Int};
        order = 1,
        equation_nbr::Int = endogenous_nbr   # fewer with discretionary_policy
    )
        residuals = Vector{Float64}(undef, equation_nbr)
        derivatives = [SparseMatrixCSC(equation_nbr,
                                       endogenous_nbr^i,
                                       colptr,
                                       rowval,
                                       similar(rowval, Float64))
                       for i = 1:order]
        temporary_values = Vector{Float64}(undef, tmp_nbr)
        new(residuals, derivatives, temporary_values)
    end
end

function StaticWs(context::Context; order = 1)
    m = context.models[1]
    tmp_nbr = sum(m.static_tmp_nbr[1:2])
    return StaticWs(m.endogenous_nbr,
                    tmp_nbr,
                    m.static_g1_sparse_colptr,
                    m.static_g1_sparse_rowval,
                    order = order,
                    equation_nbr = equation_nbr(context))
end

function get_exogenous_matrix(x::Vector{Float64}, exogenous_nbr::Int)
    @debug "any(isnan, x)=$(any(isnan, x)) "
    x1 = reshape(x, Int(length(x) / exogenous_nbr), exogenous_nbr)
    @debug "any(isnan, x1)=$(any(isnan, x1)) "
    return x1
end

function get_static_residuals!(
    ws::StaticWs,
    params::Vector{Float64},
    endogenous::AbstractVector{Float64},
    exogenous::AbstractVector{Float64},
)
    DFunctions.static!(
        ws.temporary_values,
        ws.residuals,
        endogenous,
        exogenous,
        params,
    )
    return ws.residuals
end

"""
`get_dynamic_jacobian!`(ws::DynamicWs, params::Vector{Float64}, endogenous::AbstractVector{Float64}, exogenous::Vector{Float64}, 
steadystate::Vector{Float64}, m::Model, period::Int)

sets the dynamic Jacobian matrix ``ws.derivatives[1]``, evaluated at ``endogenous`` and ``exogenous`` values, identical for all leads and lags
"""
function get_dynamic_jacobian!(
    ws::DynamicWs,
    params::Vector{Float64},
    endogenous::AbstractVector{Float64},
    exogenous::AbstractVector{Float64},
    steadystate::Vector{Float64},
    m::Model,
    period::Int,
)
    # with varexo_det the preprocessor's functions need their values after the other exogenous
    # variables (see exogenous_with_det); commands that don't pass them aren't ported for varexo_det
    m.exogenous_deterministic_nbr > 0 && length(exogenous) != m.exogenous_nbr + m.exogenous_deterministic_nbr &&
        error("This command doesn't support models with varexo_det in Dynare.jl yet")
    try
        DFunctions.dynamic!(
            ws.temporary_values,
            ws.residuals,
            ws.derivatives[1],
            endogenous,
            exogenous,
            params,
            steadystate,
        )
    catch e
        e isa DomainError || rethrow()
        g1 = ws.derivatives[1]
        matlab_complex_jacobian!(ws.temporary_values, ws.residuals, nonzeros(g1), endogenous, exogenous,
                                 params, steadystate)
    end
    return ws.derivatives[1]
end

"""
    ComplexJacobianError(info2)

MATLAB's error 6 (`stochastic_solvers.m`, Dynare 7.2): the Jacobian of the dynamic model evaluated
in MATLAB's complex arithmetic has an imaginary part of modulus `1e-15` or more; `info2` is MATLAB's
`info(2)`, the sum of the squares of the imaginary parts.
"""
struct ComplexJacobianError <: Exception
    info2::Float64
end
Base.showerror(io::IO, e::ComplexJacobianError) =
    print(io, "The Jacobian matrix evaluated at the steady state contains elements that are not real or are infinite.")

"""
    matlab_complex_jacobian!(T, residuals, nzval, y, x, params, steadystate)

The fallback of the first-order Jacobian when its real evaluation raises a `DomainError` (the log or
a non-integer power of a negative number): the dynamic model evaluated in MATLAB's complex
arithmetic, then the test of matlab/stochastic_solver/stochastic_solvers.m (Dynare 7.2, lines
171-183): if every imaginary part of the Jacobian is below `1e-15` in modulus, its real part is
used; otherwise a [`ComplexJacobianError`](@ref) (MATLAB's error 6). The residuals get their real
parts (`NaN` where complex).
"""
function matlab_complex_jacobian!(T, residuals, nzval, y, x, params, steadystate)
    Tc = zeros(ComplexF64, length(T))
    rc = zeros(ComplexF64, length(residuals))
    zc = zeros(ComplexF64, length(nzval))
    DFunctions.complex_dynamic_resid!(Tc, rc, y, x, params, steadystate)
    DFunctions.complex_dynamic_derivatives!(Tc, zc, y, x, params, steadystate)
    DFunctions.real_or_nan!(residuals, rc)
    if maximum(z -> abs(imag(z)), zc; init = 0.0) >= 1e-15
        throw(ComplexJacobianError(sum(z -> imag(z)^2, zc)))
    end
    nzval .= real.(zc)
    return nzval
end

"""
`get_static_jacobian!`(ws::StaticWs, params::Vector{Float64}, endogenous::AbstractVector{Float64}, exogenous::Vector{Float64})

sets the static Jacobian matrix ``ws.derivatives[1]``, evaluated at ``endogenous`` and ``exogenous`` values
"""
function get_static_jacobian!(
    ws::StaticWs,
    params::Vector{Float64},
    endogenous::AbstractVector{Float64},
    exogenous::AbstractVector{Float64},
    m::Model,
)
    @debug "any(isnan, exognous)=$(any(isnan, exogenous))"
    DFunctions.static!(
        ws.temporary_values,
        ws.residuals,
        ws.derivatives[1],
        endogenous,
        exogenous,
        params,
    )
    return ws.derivatives[1]
end

"""
`get_dynamic_derivatives2!`(ws::DynamicWs, params::Vector{Float64}, endogenous::AbstractVector{Float64}, exogenous::Vector{Float64}, 
steadystate::Vector{Float64}, values::Vector{Float64}, indices::Vector{Vector{Int}}, m::Model, period::Int)

sets the dynamic second order derivatives matrix ``ws.derivatives[2]``, evaluated at ``endogenous`` and ``exogenous`` values, identical for all leads and lags
"""
function get_dynamic_derivatives2!(
    ws::DynamicWs,
    params::Vector{Float64},
    endogenous::AbstractVector{Float64},
    exogenous::AbstractVector{Float64},
    steadystate::Vector{Float64},
    values::Vector{Float64},
    m::Model,
)
    DFunctions.dynamic_derivatives2!(
        ws.temporary_values,
        values,
        endogenous,
        exogenous,
        params,
        steadystate,
    )

    n = 3*m.endogenous_nbr + m.exogenous_nbr
    D2 = reshape(ws.derivatives[2], m.endogenous_nbr, n, n) 
    for (j, i) in enumerate(m.dynamic_g2_sparse_indices)
        i1, i2, i3 = i
        x = values[j] 
        D2[i1, i2, i3] = x
        i2 != i3 && (D2[i1, i3, i2] = x)
    end

    return ws.derivatives[2]
end

function get_abc!(
    a::AbstractMatrix{Float64},
    b::AbstractMatrix{Float64},
    c::AbstractMatrix{Float64},
    jacobian::AbstractMatrix{Float64},
    m::Model,
)
    i_rows = (m.n_static+1):m.endogenous_nbr
    fill!(a, 0.0)
    fill!(b, 0.0)
    fill!(c, 0.0)
    ws.a[:, ws.forward_indices_d] .=
        view(jacobian, i_rows, ws.backward_nbr .+ ws.current_nbr .+ (1:ws.forward_nbr))
    ws.b[:, ws.current_dynamic_indices_d] .=
        view(jacobian, i_rows, ws.backward_nbr .+ ws.current_dynamic_indices)
    ws.c[:, ws.backward_indices_d] .= view(jacobian, i_rows, 1:ws.backward_nbr)
end

function get_de!(ws::LinearRationalExpectationsWs, jacobian::AbstractMatrix{Float64})
    n1 = ws.backward_nbr + ws.forward_nbr - ws.both_nbr
    fill!(ws.d, 0.0)
    fill!(ws.e, 0.0)
    i_rows = (ws.static_nbr+1):ws.endogenous_nbr
    ws.d[1:n1, ws.icolsD] .= jacobian[i_rows, ws.jcolsD]
    ws.e[1:n1, ws.icolsE] .= -jacobian[i_rows, ws.jcolsE]
    u = Matrix{Float64}(I, ws.both_nbr, ws.both_nbr)
    i_rows = n1 .+ (1:ws.both_nbr)
    ws.d[i_rows, ws.colsUD] .= u
    ws.e[i_rows, ws.colsUE] .= u
end



