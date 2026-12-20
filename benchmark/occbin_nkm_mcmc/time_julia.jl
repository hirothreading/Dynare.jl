# Julia timing of the MCMC of the estimation command on the NKM model with the OccBin PKF, with the
# protocol of time_matlab.m (CLAUDE.md §7): random-walk Metropolis-Hastings, 2 chains of 2000
# draws, from MATLAB's newrat end point, proposal covariance from the prior variances,
# mh_jscale = 0.05. Timed: the sampling stage only (Dynare.rwmh_sampler, with the per-chain
# copies of the context that posterior_sampler! makes when Julia has several threads); one
# warm-up call of 2 chains of 50 draws excluded, then 3 timed calls. With one Julia thread the
# chains run one after the other, as MATLAB's without its parallel pool; with several, in
# parallel. Run e.g.
#   julia -t 1 --project=<env with Dynare and CSV> benchmark/occbin_nkm_mcmc/time_julia.jl
# Writes benchmark/occbin_nkm_mcmc/julia_timings_<threads>threads.csv.
using Dynare, CSV, LinearAlgebra, Printf, Random
BLAS.set_num_threads(1)
const D = Dynare
dir = joinpath(@__DIR__, "..", "..", "test", "parity", "occbin_nkm")
fx = CSV.File(joinpath(dir, "fixtures_mode.csv"); comment = "#", stringtype = String)
rows = String[]
mktempdir() do tmp
    for file in ("NKM_common.inc", "nkm_data.csv", "nkm_pkf.mod")
        cp(joinpath(dir, file), joinpath(tmp, file))
    end
    context = cd(() -> dynare(joinpath(tmp, "nkm_pkf.mod"), "stoponerror"), tmp)   # mode_compute = 0
    ep = context.work.estimated_parameters
    varobs = context.work.observed_variables
    obs = D.get_transposed_data!(context, joinpath(tmp, "nkm_data.csv"), D.EstimationOptions().data,
                                 varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
    names = D.get_parameter_names(ep)
    mode = [only(r.value for r in fx if r.point == "newrat_end" && r.quantity == "param" && r.name == n) for n in names]
    invhess = D.mcmc_jumping_covariance(nothing, ep, "prior_variance")
    perm = D.matlab_parameter_order(ep)
    iperm = invperm(perm)
    problem = D.DSGELogPosteriorDensity(context, obs, varobs)
    logpost = x -> problem(x[iperm])
    threaded = Threads.nthreads() > 1
    function sample(replic, seed)
        options = D.MHOptions(replic = replic, jscale = 0.05)
        rng = D.MHDefaultRandom(Xoshiro(seed))
        chain_logposts = threaded ? map(1:options.nblck) do _
            p = D.DSGELogPosteriorDensity(deepcopy(context), obs, varobs)
            x -> p(x[iperm])
        end : nothing
        return D.rwmh_sampler(logpost, mode[perm], invhess[perm, perm], ep.prior_lower_bound[perm], ep.prior_upper_bound[perm];
                              options = options, rng = rng, chain_logposts = chain_logposts,
                              chain_rngs = () -> D.MHDefaultRandom(Xoshiro(rand(rng.rng, UInt64))), threaded = threaded)
    end
    sample(50, 1)   # warm-up
    for k in 1:3
        local chains
        t = @elapsed chains = sample(2000, k)
        push!(rows, @sprintf("%d,2000,2,%.4f,%.4f,%.4f", k, t, chains.accepted[1] / 2000, chains.accepted[2] / 2000))
        @printf("run %d: %.2f s, acceptance %s\n", k, t, string(chains.accepted ./ 2000))
    end
end
open(joinpath(@__DIR__, "julia_timings_$(Threads.nthreads())threads.csv"), "w") do io
    println(io, "# Written by time_julia.jl. Julia $(VERSION), $(Sys.MACHINE), Julia threads $(Threads.nthreads()), BLAS threads 1")
    println(io, "run,draws_per_chain,chains,seconds,acceptance_1,acceptance_2")
    foreach(r -> println(io, r), rows)
end
