module PardisoSolver

using SparseArrays
using Dynare, Pardiso

# The MKL Pardiso solver is created on first use, not when the extension loads. MKL is not
# available on every platform (MKL_jll has no macOS builds; on Apple silicon there is no MKL
# at all), and creating the solver at load time made `using Pardiso, Dynare` fail there.
# Now the extension always loads, and only an explicit request for Pardiso raises an error.
const MKL_PARDISO_SOLVER = Ref{Union{Nothing, Pardiso.MKLPardisoSolver}}(nothing)

function mkl_pardiso_solver()
    if MKL_PARDISO_SOLVER[] === nothing
        if !Pardiso.mkl_is_available()
            error("The Pardiso linear solver was requested, but MKL Pardiso is not available " *
                  "on this platform ($(Sys.MACHINE)). Use the default linear solver instead.")
        end
        MKL_PARDISO_SOLVER[] = Pardiso.MKLPardisoSolver()
    end
    return MKL_PARDISO_SOLVER[]
end

Dynare.linear_solver!(::Dynare.PardisoLS, x::Vector{Float64}, A::SparseMatrixCSC{Float64, Int64}, b::Vector{Float64}) =
    Pardiso.solve!(mkl_pardiso_solver(), x, A, b)

end
