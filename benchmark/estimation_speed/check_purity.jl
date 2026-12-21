# Is the estimation objective a pure function of the parameters on this machine? The parallel
# finite differences (FDWorkers, src/estimation/newrat.jl) give the serial results bit for bit
# only if the objective gives the same value at a point on every copy of the context, whatever
# was evaluated before. This script checks that on the points of a short serial newrat run, and
# where it fails, finds the first intermediate result that differs.
#
# For each model: newrat (`maxiter` iterations, 1 task) from the start of time_newrat.jl, its trace
# recorded; then every point of the trace evaluated again, serially, BLAS on 1 thread:
#   A. on the same context, in the same order (repeatability within the process);
#   B. on a deep copy of the context, in the same order (another copy: other memory addresses);
#   C. on the same context, in reverse order (another history);
#   D. on the same context, a new likelihood workspace for every point (other memory addresses
#      for the workspace only);
#   E. on a deep copy, each evaluation in a task of its own (`Threads.@spawn`, one at a time: other
#      Julia threads, no concurrency);
#   F. on deep copies, by 4 concurrent tasks (as FDWorkers does);
#   G. the mode search's own objective (newrat_objective: every evaluation starts its steady-state
#      computation from the same point) on a deep copy, in reverse order, against the trace.
# A to F evaluate the likelihood as it is, the steady state starting from wherever the previous
# evaluation left it; G as the mode search does.
# E and F need Julia started with several threads.
# Differences are counted, with the largest in units in the last place (ulps). For the first
# point where A and B differ, the intermediate results are compared: steady state, decision rule
# (g1_1, g1_2), unconditional variance, the state space handed to the Kalman filter (T, R, P) and
# the filter's per-period terms.
#
# Usage, from the repository root (an environment with Dynare.jl and CSV, e.g. test/):
#   julia --project=test benchmark/estimation_speed/check_purity.jl [models] [maxiter]
#   e.g. ... check_purity.jl sw2007 1       (models: sw2007, nkm_pkf, nkm_ivf, fs2000)
# Writes nothing; prints a report.
using Dynare, LinearAlgebra, Printf
const D = Dynare
BLAS.set_num_threads(1)

models = length(ARGS) >= 1 ? split(ARGS[1], ",") : ["sw2007"]
maxiter = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 1
# the repository root: this file's, or DYNARE_JL_ROOT (when the script is read from stdin, e.g.
# `ssh host 'cd <checkout> && DYNARE_JL_ROOT=$PWD julia --project=. - sw2007 3' < check_purity.jl`)
const PARITY = joinpath(get(ENV, "DYNARE_JL_ROOT", joinpath(@__DIR__, "..", "..")), "test", "parity")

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
        c, o, v = load(joinpath(PARITY, "occbin_nkm"), ["NKM_common.inc", "nkm_data.csv", "nkm_$filter.mod"], "nkm_$filter", 120)
        return c, o, v, D.mean.(c.work.estimated_parameters.prior)
    elseif model == "fs2000"
        c, o, v = load(joinpath(PARITY, "fs2000_likelihood"), ["fs2000_rho005.mod", "fs2000_data.csv"], "fs2000_rho005", 192)
        return c, o, v, D.mean.(c.work.estimated_parameters.prior)
    else
        c, o, v = load(joinpath(PARITY, "sw2007"), ["sw2007_common.inc", "sw2007_default.mod", "usmodel_data.csv"],
                       "sw2007_default", 230)
        return c, o, v, collect(Float64, D.get_initial_value_or_mean(context = c))
    end
end

# distance in units in the last place (Inf if one is not finite and they differ)
function ulps(a::Float64, b::Float64)
    isequal(a, b) && return 0.0
    (isfinite(a) && isfinite(b)) || return Inf
    return abs(a - b) / eps(max(abs(a), abs(b)))
end
ulps(a::AbstractArray, b::AbstractArray) = size(a) == size(b) ? maximum(ulps.(Float64.(a), Float64.(b)); init = 0.0) : Inf
reldiff(a, b) = maximum(abs.(a .- b) ./ max.(1.0, abs.(b)); init = 0.0)

function summarize(label, vals, ref)
    nd = count(k -> !isequal(vals[k], ref[k]), eachindex(ref))
    finite = [k for k in eachindex(ref) if isfinite(ref[k]) && isfinite(vals[k])]
    mu = isempty(finite) ? 0.0 : maximum(ulps(vals[k], ref[k]) for k in finite)
    mr = isempty(finite) ? 0.0 : maximum(abs(vals[k] - ref[k]) / max(1.0, abs(ref[k])) for k in finite)
    @printf("  %-58s %4d of %d differ; largest %.0f ulps, relative %.2e\n", label, nd, length(ref), mu, mr)
    return nd
end

alignment(a) = Int(UInt(pointer(a)) % 64)

println("Julia $(VERSION), $(Sys.MACHINE), $(Sys.CPU_NAME), $(Threads.nthreads()) Julia threads, BLAS $(BLAS.get_num_threads()) ",
        "($(basename(BLAS.get_config().loaded_libs[1].libname)), $(BLAS.get_config().loaded_libs[1].interface))")
for model in models
    context, obs, varobs, x0 = setup(model)
    ep = context.work.estimated_parameters
    perm = D.matlab_parameter_order(ep)
    iperm = invperm(perm)
    bounds = hcat(ep.lower_bound, ep.upper_bound)[perm, :]
    f = D.newrat_objective(context, obs, varobs)
    points = Vector{Vector{Float64}}()
    values = Float64[]
    traced = x -> (out = f(x[iperm]); push!(points, x[iperm]); push!(values, out[1]); out)
    copy1 = deepcopy(context)           # before the run, as mode_search_workers copies
    copy3 = deepcopy(context)
    res = D.newrat(traced, x0[perm], bounds, D.NewratOptions(maxiter = maxiter))
    println("\n== $model: newrat $(res.iterations) iterations, $(length(points)) evaluations, minus log posterior $(res.fval)")
    println("  steady_state_model block: ", context.modfileinfo.has_steadystate_file ?
            "assigns $(length(context.work.analytical_steadystate_variables)) of $(context.models[1].endogenous_nbr) variables" : "none")
    linear = isempty(context.work.occbin.constraints)
    # the objective as newrat_objective computes it, on a given context and likelihood workspace
    function value(c, θ, ws)
        (any(θ .< ep.lower_bound) || any(θ .> ep.upper_bound)) && return Inf
        if linear
            v = try
                -(D.loglikelihood(θ, c, obs, ws) + D.logpriordensity(θ, c.work.estimated_parameters))
            catch
                Inf
            end
            return isfinite(v) ? v : Inf
        else
            return D.newrat_objective(c, obs, varobs)(θ)[1]
        end
    end
    ws0 = linear ? D.SSWs(context, obs, varobs) : nothing
    ws1 = linear ? D.SSWs(copy1, obs, varobs) : nothing
    vA = [value(context, θ, ws0) for θ in points]
    vB = [value(copy1, θ, ws1) for θ in points]
    vC = reverse([value(context, θ, ws0) for θ in reverse(points)])
    vD = linear ? [value(context, θ, D.SSWs(context, obs, varobs)) for θ in points] : vA
    vT = [isfinite(v) && v < 1e7 ? v : Inf for v in values]     # the trace (penalized values set to Inf)
    copy2 = deepcopy(copy1)
    ws2 = linear ? D.SSWs(copy2, obs, varobs) : nothing
    vE = [fetch(Threads.@spawn value(copy2, θ, ws2)) for θ in points]
    copies = [deepcopy(copy1) for _ in 1:4]
    wss = [linear ? D.SSWs(c, obs, varobs) : nothing for c in copies]
    vF = fill(NaN, length(points))
    next = Threads.Atomic{Int}(1)
    @sync for w in 1:4
        Threads.@spawn while true
            j = Threads.atomic_add!(next, 1)
            j > length(points) && break
            vF[j] = value(copies[w], points[j], wss[w])
        end
    end
    g = D.newrat_objective(copy3, obs, varobs)
    vG = reverse([g(θ)[1] for θ in reverse(points)])
    summarize("A. same context, same order, vs the newrat trace", vA, vT)
    summarize("B. deep copy, same order, vs A", vB, vA)
    summarize("C. same context, reverse order, vs A", vC, vA)
    linear && summarize("D. same context, new workspace per point, vs A", vD, vA)
    summarize("E. deep copy, each point in a spawned task, vs A", vE, vA)
    summarize("F. 4 deep copies, 4 concurrent tasks, vs A", vF, vA)
    summarize("G. newrat_objective, deep copy, reverse order, vs the trace", vG, values)
    k = findfirst(i -> !isequal(vA[i], vB[i]), eachindex(vA))
    if k !== nothing && linear
        θ = points[k]
        println("  first point where A and B differ: evaluation $k; A $(repr(vA[k])), B $(repr(vB[k]))")
        snap(c, ws) = begin
            value(c, θ, ws)
            r = c.results.model_results[1]
            lre = r.linearrationalexpectations
            (steady_state = copy(r.trends.endogenous_steady_state), g1_1 = copy(lre.g1_1), g1_2 = copy(lre.g1_2),
             variance = copy(lre.endogenous_variance), T = copy(ws.T), R = copy(ws.R), P = copy(ws.P),
             lik = copy(ws.kalman_ws.lik))
        end
        sA = snap(context, ws0)
        sB = snap(copy1, ws1)
        for name in keys(sA)
            a, b = sA[name], sB[name]
            @printf("    %-12s identical %-5s largest %.0f ulps, relative %.2e\n", name, isequal(a, b), ulps(a, b), reldiff(a, b))
        end
        @printf("    alignment mod 64 of T, P, g1_1, variance: main %s, copy %s\n",
                string(alignment.((ws0.T, ws0.P, context.results.model_results[1].linearrationalexpectations.g1_1,
                                   context.results.model_results[1].linearrationalexpectations.endogenous_variance))),
                string(alignment.((ws1.T, ws1.P, copy1.results.model_results[1].linearrationalexpectations.g1_1,
                                   copy1.results.model_results[1].linearrationalexpectations.endogenous_variance))))
    elseif k === nothing
        println("  the objective is a pure function of the parameters on these points (A = B = C" * (linear ? " = D)" : ")"))
    end
end
