# Cost of Dynare.check_definiteness_estimation (one call per likelihood evaluation since d1c8d23), on the
# NKM model (no estimated correlation) and on Smets and Wouters (2007) with three estimated correlations.
# Usage: julia -t 1 --project=<Dynare.jl> benchmark/occbin_nkm/check_cost/time_check.jl <Dynare.jl folder>
using Dynare, LinearAlgebra, Statistics, Printf
BLAS.set_num_threads(1)
const D = Dynare
root = ARGS[1]
par = joinpath(root, "test", "parity")
function ctx(files, modfile; strip = false)
    mktempdir() do tmp
        for f in files
            cp(f, joinpath(tmp, basename(f)))
        end
        m = joinpath(tmp, basename(modfile))
        strip && write(m, replace(read(m, String), r"estimation\([^;]*\);" => ""))
        cd(() -> dynare(m, "stoponerror"), tmp)
    end
end
function timeit(name, c)
    D.check_definiteness_estimation(c)
    n = 200_000
    ts = Float64[]
    for _ in 1:7
        t = @elapsed for _ in 1:n
            D.check_definiteness_estimation(c)
        end
        push!(ts, t/n)
    end
    a = @allocated D.check_definiteness_estimation(c)
    @printf("%s: result %s, median %.1f ns per call (min %.1f, max %.1f), %d bytes allocated per call\n",
            name, string(D.check_definiteness_estimation(c)), 1e9*median(ts), 1e9*minimum(ts), 1e9*maximum(ts), a)
end
nkm = joinpath(par, "occbin_nkm")
timeit("NKM, PKF (no estimated correlation)", ctx([joinpath(nkm, f) for f in ("NKM_common.inc", "nkm_data.csv", "nkm_pkf.mod")], joinpath(nkm, "nkm_pkf.mod"); strip = true))
cc = joinpath(par, "covariance_checks")
files = vcat([joinpath(par, "priors_shocks", "ps_model.inc")], filter(f -> endswith(f, ".inc") && startswith(basename(f), "sw_"), readdir(cc; join = true)), [joinpath(cc, "sw_corr.mod")])
timeit("SW2007, three estimated correlations", ctx(files, joinpath(cc, "sw_corr.mod")))
println("Julia ", VERSION, ", ", Sys.MACHINE, ", Julia threads ", Threads.nthreads(), ", BLAS threads ", BLAS.get_num_threads())
