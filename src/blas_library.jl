"""
    forward_blas_libraries(spec) -> number of entries forwarded

Forwards BLAS and LAPACK libraries over the one Julia uses (through libblastrampoline). `spec` is a list of paths
separated by `:` (`;` on Windows), forwarded in their order; routines that a library lacks stay where they were.
`path#dgges` (or `path#dgges,dgetri`) takes only the named routines from a library. The libraries must have 64-bit
integers and the symbol suffix `64_`, as the ones Julia ships. An empty `spec` changes nothing. The choice holds for the
whole Julia process.

Dynare.jl calls it once, when it is loaded, with the environment variable `DYNARE_BLAS` (unset: nothing changes). Its
use: an OpenBLAS whose buffer allocator takes no lock, so that parallel chains, mode searches and Hessians scale beyond
two tasks (`benchmark/blas/README.md`: how to build it, what was measured, and that the results are bit-identical to
those of Julia's library where it was checked).
"""
function forward_blas_libraries(spec::AbstractString)
    B = LinearAlgebra.BLAS
    items = split(spec, Sys.iswindows() ? ';' : ':'; keepempty = false)
    # every file is checked before anything is forwarded
    for item in items
        path = first(split(item, '#'))
        isfile(path) || error("DYNARE_BLAS: no file $path")
    end
    for item in items
        path, routines... = split(item, '#')
        if isempty(routines)
            n = B.lbt_forward(abspath(path); clear = false, suffix_hint = "64_")
            n > 0 || error("DYNARE_BLAS: $path has no BLAS or LAPACK routine with 64-bit integers (suffix 64_)")
        else
            handle = Base.Libc.Libdl.dlopen(abspath(path))
            for r in split(only(routines), ',')
                address = Base.Libc.Libdl.dlsym(handle, r * "_64_"; throw_error = false)
                address === nothing && error("DYNARE_BLAS: no routine $r in $path")
                B.lbt_set_forward(r * "_", address, B.LBT_INTERFACE_ILP64)
            end
        end
    end
    return length(items)
end

__init__() = (forward_blas_libraries(get(ENV, "DYNARE_BLAS", "")); nothing)
