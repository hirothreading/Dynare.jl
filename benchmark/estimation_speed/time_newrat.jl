# Timing of the posterior mode search (newrat, mode_compute = 5) and of the Hessian after it
# (MATLAB's hessian.m), with the finite differences evaluated by 1, 2, 4, ... parallel tasks
# (FDWorkers: each task on its own deep copy of the context; see src/estimation/newrat.jl).
#
# Protocol (CLAUDE.md §7): a fixed number of newrat iterations from a fixed start (so that the
# compared runs take the same path: the parallel path is bit-identical to the serial one where the
# objective gives the same value at a point on every copy of the context, see check_purity.jl;
# the script reports, for each task count, whether the run equals the first one and if not by how
# much), then the Hessian at the end point; one warm-up run per task count
# (compilation) excluded, then `reps` timed runs, medians reported. BLAS on 1 thread throughout
# (as benchmark/RESULTS.md's other Julia rows); the Julia thread count is the process's.
#
#   Model      filter  start                         iterations
#   NKM        PKF     prior mean (MATLAB's p1)      5
#   NKM        IVF     prior mean                    3
#   SW2007     linear  initial values of estimated_params, riccati_tol = -1 (full Kalman filter)   3
#
# Usage, from the repository root (an environment with Dynare.jl and CSV, e.g. test/):
#   julia --project=test --threads=8 benchmark/estimation_speed/time_newrat.jl [ntasks] [reps] [models]
#   e.g. ... time_newrat.jl 1,2,4,8 5 nkm_pkf,nkm_ivf,sw2007
# Task counts above the thread count run but cannot be faster. Writes
# benchmark/estimation_speed/julia_timings_<threads>threads.csv and prints the medians.
# MATLAB counterpart: time_matlab_newrat.m (through run_matlab.sh), same models, starts,
# iterations and Hessian.
t_start = time()
using Dynare, CSV, LinearAlgebra, Statistics, Printf
const D = Dynare
BLAS.set_num_threads(1)

ntasks_list = length(ARGS) >= 1 ? parse.(Int, split(ARGS[1], ",")) : [1, 2, 4, 8]
reps = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 5
models = length(ARGS) >= 3 ? split(ARGS[3], ",") : ["nkm_pkf", "nkm_ivf", "sw2007"]
# the repository root: this file's, or DYNARE_JL_ROOT when the script is read from stdin (the CSV
# is then written to the current directory)
const PARITY = joinpath(get(ENV, "DYNARE_JL_ROOT", joinpath(@__DIR__, "..", "..")), "test", "parity")

# the model from a copy of its files, without its estimation command, and its observations
function load(srcdir, files, modname, nobs)
    tmp = mktempdir()
    foreach(f -> cp(joinpath(srcdir, f), joinpath(tmp, f)), files)
    modfile = joinpath(tmp, modname * ".mod")
    write(modfile, replace(read(modfile, String), r"estimation\([^;]*\);" => ""))
    context = cd(() -> dynare(modfile, "stoponerror"), tmp)
    varobs = context.work.observed_variables
    datafile = only(filter(f -> endswith(f, ".csv"), files))
    observations = D.get_transposed_data!(context, joinpath(tmp, datafile), D.EstimationOptions().data, varobs,
                                          D.Undated(typemin(Int)), D.Undated(typemin(Int)), nobs)
    return context, observations, varobs
end

function setup(model)
    if startswith(model, "nkm")
        filter = model[5:end]
        context, obs, varobs = load(joinpath(PARITY, "occbin_nkm"), ["NKM_common.inc", "nkm_data.csv", "nkm_$filter.mod"],
                                    "nkm_$filter", 120)
        x0 = D.mean.(context.work.estimated_parameters.prior)        # MATLAB's bayestopt_.p1
        return context, obs, varobs, x0, model == "nkm_pkf" ? 5 : 3
    else
        context, obs, varobs = load(joinpath(PARITY, "sw2007"), ["sw2007_common.inc", "sw2007_default.mod", "usmodel_data.csv"],
                                    "sw2007_default", 230)
        x0 = D.get_initial_value_or_mean(context = context)
        return context, obs, varobs, collect(Float64, x0), 3
    end
end

machine = "$(Sys.MACHINE), $(Sys.CPU_NAME), $(Sys.CPU_THREADS) logical cores"
println("Julia $(VERSION), $(Threads.nthreads()) Julia threads, BLAS $(BLAS.get_num_threads()) thread; $machine")
rows = String[]
for model in models
    context, obs, varobs, x0, maxiter = setup(model)
    ep = context.work.estimated_parameters
    perm = D.matlab_parameter_order(ep)
    iperm = invperm(perm)
    bounds = hcat(ep.lower_bound, ep.upper_bound)[perm, :]
    f = D.newrat_objective(context, obs, varobs)
    fm = x -> f(x[iperm])
    problem = D.DSGELogPosteriorDensity(context, obs, varobs)
    opts = D.NewratOptions(maxiter = maxiter)
    reference = nothing
    for ntasks in ntasks_list
        # the workers, as posterior_mode_newrat! builds them (once per search)
        t_copies = @elapsed search, hessian = D.mode_search_workers(context, obs, varobs, fm, iperm, ntasks)
        run_search() = D.newrat(fm, x0[perm], bounds, opts; workers = search)
        run_hessian(x) = D.dynare_hessian(θ -> -problem(θ), x; workers = hessian)
        res = run_search()                        # warm-up (compilation)
        H = run_hessian(res.x[iperm])
        # the same path and results for every task count? (if not: the objective is not
        # bit-reproducible across copies of the context on this machine, see check_purity.jl)
        reference === nothing && (reference = (res, H))
        ref, Href = reference
        same = all(isequal(getfield(res, k), getfield(ref, k)) for k in fieldnames(D.NewratResult)) && isequal(H, Href)
        rel(a, b) = size(a) == size(b) ? maximum(abs.(a .- b) ./ max.(1.0, abs.(b)); init = 0.0) : NaN
        dx, dH = rel(res.x, ref.x), rel(H, Href)
        dfval = abs(res.fval - ref.fval)
        same || @printf("%-8s %2d tasks: DIFFERS from the run with %d tasks: evaluations %d (%d), iterations %d (%d), end point max relative difference %.2e, |fval difference| %.2e, Hessian max relative difference %.2e\n",
                        model, ntasks, ntasks_list[1], res.fcount, ref.fcount, res.iterations, ref.iterations, dx, dfval, dH)
        load_before = strip(read(`uptime`, String))
        ts = Float64[]
        th = Float64[]
        for _ in 1:reps
            push!(ts, @elapsed run_search())
            push!(th, @elapsed run_hessian(res.x[iperm]))
        end
        n = length(x0)
        @printf("%-8s %2d tasks: newrat %d iterations, %d evaluations: median %.3f s (%.3f s per iteration, min %.3f, max %.3f); Hessian (%d evaluations): median %.3f s (min %.3f, max %.3f); copies %.3f s\n",
                model, ntasks, res.iterations, res.fcount, median(ts), median(ts) / res.iterations, minimum(ts), maximum(ts),
                1 + 2n + n * (n - 1), median(th), minimum(th), maximum(th), t_copies)
        push!(rows, @sprintf("%s,%d,%d,%d,%d,%.17g,%d,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%s,%.3g,%.3g,%.3g,\"%s\"", model, ntasks, Threads.nthreads(),
                             res.iterations, res.fcount, res.fval, reps, median(ts), minimum(ts), maximum(ts),
                             median(th), minimum(th), maximum(th), t_copies, same, dx, dfval, dH, load_before))
    end
end
out = joinpath(@__DIR__, "julia_timings_$(Threads.nthreads())threads.csv")
open(out, "w") do io
    println(io, "# Written by benchmark/estimation_speed/time_newrat.jl. Julia $(VERSION), $machine, " *
                "Julia threads $(Threads.nthreads()), BLAS threads $(BLAS.get_num_threads()) ($(basename(BLAS.get_config().loaded_libs[1].libname)))")
    println(io, "# one warm-up run per task count excluded; total script time $(round(time() - t_start, digits = 1)) s")
    println(io, "model,ntasks,julia_threads,iterations,fcount,fval,reps,newrat_median_s,newrat_min_s,newrat_max_s,hessian_median_s,hessian_min_s,hessian_max_s,copies_s,identical_to_first,max_rel_diff_x,abs_diff_fval,max_rel_diff_hessian,load_before")
    foreach(r -> println(io, r), rows)
end
println("written: $out")
