# The parallel finite differences of the posterior mode search (newrat's mr_hessian and mr_gstep,
# csminwel's numgrad2, the Hessian of hessian.m) against the serial code: with an FDWorkers of
# several objectives, each on its own deep copy of the context, a search must evaluate the same
# points in the same order, get the same values, and end with the same results, bit for bit.
#
# Meaningful with any number of Julia threads: the parallel path runs NRP_NTASKS tasks whatever
# Threads.nthreads() is (with one thread they interleave on it: same code path, no concurrency),
# and the serial path is the one that runs without workers. Run with `julia --threads=4` (or
# more) for real concurrency. The serial traces are themselves pinned to MATLAB's by the replays
# of test_newrat.jl.
using Dynare
using CSV
using LinearAlgebra
using Test

const NRP_DIR = @__DIR__
const NRP_NTASKS = 4

# every evaluation (point and full output), in order
struct NRPTrace{F}
    f::F
    log::Vector{Any}
end
function (t::NRPTrace)(x)
    out = t.f(x)
    push!(t.log, (copy(x), out))
    return out
end

nrp_fixture(run, q) = begin
    fx = CSV.File(joinpath(NRP_DIR, "fixtures_$run.csv"); comment = "#", stringtype = String, types = Dict(:value => Float64))
    [r.value for r in sort([r for r in fx if r.quantity == q], by = r -> r.index)]
end

# the model from a copy of its files, without its estimation command (this test runs its own
# searches), and its observations
function nrp_load(srcdir, files, modname, nobs)
    tmp = mktempdir()
    for f in files
        cp(joinpath(srcdir, f), joinpath(tmp, f))
    end
    modfile = joinpath(tmp, modname * ".mod")
    write(modfile, replace(read(modfile, String), r"estimation\([^;]*\);" => ""))
    context = cd(() -> dynare(modfile, "stoponerror"), tmp)
    varobs = context.work.observed_variables
    datafile = only(filter(f -> endswith(f, ".csv"), files))
    observations = Dynare.get_transposed_data!(context, joinpath(tmp, datafile), Dynare.EstimationOptions().data, varobs,
                                               Dynare.Undated(typemin(Int)), Dynare.Undated(typemin(Int)), nobs)
    return context, observations, varobs
end

# newrat for `maxiter` iterations from `x0`, serially and with NRP_NTASKS parallel tasks; then the
# Hessian of hessian.m at the end point, serially and in parallel; optionally csminwel
function nrp_compare(name, context, observations, varobs, x0, bounds, maxiter; csminwel_iterations = 0)
    D = Dynare
    ep = context.work.estimated_parameters
    perm = D.matlab_parameter_order(ep)
    iperm = invperm(perm)
    f = D.newrat_objective(context, observations, varobs)
    worker_objective(c) = (g = D.newrat_objective(c, observations, varobs); x -> g(x[iperm]))
    copies = [deepcopy(context) for _ in 1:NRP_NTASKS]
    opts = D.NewratOptions(maxiter = maxiter)

    serial = NRPTrace(x -> f(x[iperm]), Any[])
    res_s = D.newrat(serial, x0, bounds, opts)
    plog = Any[]
    record = (x, out) -> push!(plog, (copy(x), out))
    workers = D.FDWorkers([worker_objective(c) for c in copies]; record = record)
    res_p = D.newrat(NRPTrace(x -> f(x[iperm]), plog), x0, bounds, opts; workers = workers)
    @testset "newrat, $maxiter iterations" begin
        @test res_s.iterations == maxiter
        @test length(serial.log) == res_s.fcount
        @test length(plog) == length(serial.log)
        @test isequal(plog, serial.log)
        for field in fieldnames(D.NewratResult)
            @test isequal(getfield(res_p, field), getfield(res_s, field))
        end
        @info "newrat parallel ($name): $(res_s.fcount) evaluations, traces equal: $(isequal(plog, serial.log)) " *
              "($NRP_NTASKS tasks, $(Threads.nthreads()) Julia threads)"
    end

    @testset "Hessian (hessian.m)" begin
        problem = D.DSGELogPosteriorDensity(context, observations, varobs)
        θ = res_s.x[iperm]
        hs = NRPTrace(θ -> -problem(θ), Any[])
        H_s = D.dynare_hessian(hs, θ)
        hlog = Any[]
        hworkers = D.FDWorkers([(p = D.DSGELogPosteriorDensity(c, observations, varobs); θ -> -p(θ)) for c in copies];
                               record = (x, out) -> push!(hlog, (copy(x), out)))
        H_p = D.dynare_hessian(θ -> -problem(θ), θ; workers = hworkers)
        n = length(θ)
        @test length(hs.log) == 1 + 2n + n * (n - 1)
        @test isequal(hlog, hs.log)
        @test isequal(H_p, H_s)
        # without workers, or with a single objective, the serial code runs
        @test isequal(D.dynare_hessian(θ -> -problem(θ), θ; workers = D.FDWorkers(hworkers.objectives[1:1])), H_s)
    end

    if csminwel_iterations > 0
        @testset "csminwel, $csminwel_iterations iterations" begin
            copts = D.CsminwelOptions(nit = csminwel_iterations)
            cs = NRPTrace(x -> f(x[iperm]), Any[])
            rc_s = D.csminwel1(cs, x0, copts)
            clog = Any[]
            cworkers = D.FDWorkers([worker_objective(c) for c in copies]; record = (x, out) -> push!(clog, (copy(x), out)))
            rc_p = D.csminwel1(NRPTrace(x -> f(x[iperm]), clog), x0, copts; workers = cworkers)
            @test length(cs.log) == rc_s.fcount
            @test isequal(clog, cs.log)
            for field in fieldnames(D.CsminwelResult)
                @test isequal(getfield(rc_p, field), getfield(rc_s, field))
            end
        end
    end
    return nothing
end

@testset "newrat and the Hessian in parallel: same results as serially" begin
    D = Dynare
    @test D.mode_search_workers(nothing, nothing, nothing, identity, Int[], 1) == (nothing, nothing)

    @testset "fs2000_rho005" begin
        context, observations, varobs = nrp_load(joinpath(NRP_DIR, "..", "fs2000_likelihood"),
                                                 ["fs2000_rho005.mod", "fs2000_data.csv"], "fs2000_rho005", 192)
        x0 = nrp_fixture("fs2000_full_filter", "x0")
        bounds = hcat(nrp_fixture("fs2000_full_filter", "lb"), nrp_fixture("fs2000_full_filter", "ub"))
        nrp_compare("fs2000_rho005", context, observations, varobs, x0, bounds, 3; csminwel_iterations = 3)
        # the estimation command's search (posterior_mode_newrat!: the workers on deep copies of the
        # context, one BLAS thread, the Hessian and the Laplace approximation), serially and with
        # NRP_NTASKS tasks, each on its own copy of the context
        @testset "posterior_mode_newrat!, ntasks = 1 and $NRP_NTASKS" begin
            ep = context.work.estimated_parameters
            iperm = invperm(D.matlab_parameter_order(ep))
            out = map((1, NRP_NTASKS)) do ntasks
                c = deepcopy(context)
                r = D.posterior_mode_newrat!(c, x0[iperm], observations, varobs; options = D.NewratOptions(maxiter = 2),
                                             ntasks = ntasks)
                (r, c.results.model_results[1].estimation.marginal_density["LaplaceApproximation"])
            end
            (res1, mode1, std1, cov1), laplace1 = out[1]
            (resn, moden, stdn, covn), laplacen = out[2]
            @test res1.iterations == 2
            for field in fieldnames(D.NewratResult)
                @test isequal(getfield(resn, field), getfield(res1, field))
            end
            @test isequal(moden, mode1)
            @test isequal(stdn, std1)
            @test isequal(covn, cov1)
            @test isequal(laplacen, laplace1)
        end
    end

    for filter in ("pkf", "ivf")
        @testset "NKM with the OccBin $(uppercase(filter))" begin
            context, observations, varobs = nrp_load(joinpath(NRP_DIR, "..", "occbin_nkm"),
                                                     ["NKM_common.inc", "nkm_data.csv", "nkm_$filter.mod"], "nkm_$filter", 120)
            x0 = nrp_fixture("nkm_$filter", "x0")
            bounds = hcat(nrp_fixture("nkm_$filter", "lb"), nrp_fixture("nkm_$filter", "ub"))
            # the IVF gives no per-period contributions: mr_hessian's path without the
            # outer-product Hessian, and BFGS updates
            nrp_compare("NKM $(uppercase(filter))", context, observations, varobs, x0, bounds, filter == "pkf" ? 2 : 1)
        end
    end
end
