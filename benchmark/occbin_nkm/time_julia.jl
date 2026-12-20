# Julia timing of the OccBin objectives for the NKM model, with the protocol of
# test/parity/occbin_nkm/time_matlab.m (CLAUDE.md §7): one evaluation of the estimation objective
# (minus log posterior), piecewise Kalman filter (pkf) and inversion filter (ivf), at the prior
# mean and at the mode-file point; 5 warm-up calls excluded, then 50 timed calls. Run with one
# Julia thread, e.g.
#   julia -t 1 --project=<env with Dynare and CSV> benchmark/occbin_nkm/time_julia.jl
# Writes benchmark/occbin_nkm/julia_timings.csv.
t_start = time()
using Dynare, CSV, LinearAlgebra, Statistics, Printf
BLAS.set_num_threads(1)
const D = Dynare
dir = joinpath(@__DIR__, "..", "..", "test", "parity", "occbin_nkm")
fx = CSV.File(joinpath(dir, "fixtures.csv"); comment = "#", stringtype = String)
f(pt, q, n) = only(r.value for r in fx if coalesce(r.point, "") == pt && r.quantity == q && coalesce(r.name, "") == n)
rows = String[]
time_to_first = 0.0
for filter in ("pkf", "ivf")
mktempdir() do tmp
    for file in ("NKM_common.inc", "nkm_data.csv", "nkm_$filter.mod")
        cp(joinpath(dir, file), joinpath(tmp, file))
    end
    modfile = joinpath(tmp, "nkm_$filter.mod")
    write(modfile, replace(read(modfile, String), r"estimation\([^;]*\);" => ""))
    context = cd(() -> dynare(modfile, "stoponerror"), tmp)
    ep = context.work.estimated_parameters
    names = D.get_parameter_names(ep)
    obs = D.get_transposed_data!(context, joinpath(tmp, "nkm_data.csv"), D.EstimationOptions().data,
                                 context.work.observed_variables, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
    loglik = filter == "pkf" ? D.occbin_pkf_loglikelihood : D.occbin_ivf_loglikelihood
    objective(θ) = -(loglik(θ, context, obs) + D.logpriordensity(θ, ep))
    for (k, pt) in enumerate(("prior_mean", "mode_file_point"))
        θ = [f(pt, "param", n) for n in names]
        value = objective(θ)
        filter == "pkf" && k == 1 && (global time_to_first = time() - t_start)
        for _ in 1:5
            objective(θ)
        end
        times = [(@elapsed objective(θ)) for _ in 1:50]
        q = quantile(times, [0.25, 0.5, 0.75])
        push!(rows, @sprintf("%s,%s,%.17g,50,%.6g,%.6g,%.6g,%.6g,%.6g", filter, pt, value, minimum(times), q[1], q[2], q[3], maximum(times)))
        @printf("%s %s: objective %.10f, median %.6f s\n", filter, pt, value, q[2])
    end
end
end
open(joinpath(@__DIR__, "julia_timings.csv"), "w") do io
    println(io, "# Written by benchmark/occbin_nkm/time_julia.jl. Julia $(VERSION), $(Sys.MACHINE), " *
                "Julia threads $(Threads.nthreads()), BLAS threads $(BLAS.get_num_threads()) ($(BLAS.get_config().loaded_libs[1].libname |> basename))")
    println(io, "# 5 warm-up calls excluded; time to first objective value (including compilation): $(round(time_to_first, digits = 1)) s")
    println(io, "filter,point,objective,n,min_s,q25_s,median_s,q75_s,max_s")
    foreach(r -> println(io, r), rows)
end
