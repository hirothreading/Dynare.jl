# The convergence diagnostics after the slice sampler against MATLAB Dynare 7.2 (mcmc_diagnostics.m): with this sampler MATLAB computes them
# whatever the number of draws, and those of Brooks and Gelman at every iteration when there are fewer than 2000. On MATLAB's draws
# (fixtures.csv of this folder: the cases with two or three chains; README.md), then through the estimation command.
using Dynare
using Dynare.Printf: @printf
using Test

@testset "Slice sampler: convergence diagnostics (MATLAB Dynare 7.2)" begin
    D = Dynare
    num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)
    fixtures = Dict{Tuple{String, String, Int}, Vector{Float64}}()
    for l in eachline(joinpath(@__DIR__, "fixtures.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        fixtures[("$(f[1]),$(f[2])", String(f[3]), parse(Int, f[4]))] = num.(f[5:end])
    end
    gap(j, m) = size(j) == size(m) ? maximum((isequal(a, b) ? 0.0 : abs(a - b) / max(1.0, abs(b)) for (a, b) in zip(j, m)); init = 0.0) : Inf
    rows(case, q) = reduce(vcat, [transpose(fixtures[k]) for k in sort([k for k in keys(fixtures) if k[1] == case && k[2] == q]; by = last)])
    for (sessions, nblck) in ((["two,1"], 2), (["two,1", "two,2"], 2), (["uniform,1"], 3), (["nkm_ivf,1"], 2), (["one,1"], 1))
        case = sessions[end]
        chains = [reduce(vcat, [rows(s, "draw$b") for s in sessions]) for b in 1:nblck]
        npar = size(chains[1], 2) - 1
        draws, logpost = cat([c[:, 1:npar] for c in chains]...; dims = 3), reduce(hcat, [c[:, end] for c in chains])
        d = D.mcmc_convergence_diagnostics(draws, logpost; names = ["p$i" for i in 1:npar], mh_drop = only(fixtures[(case, "mh_drop", 0)]),
                                           slice = true, display = false)
        g = [gap(d.inefficiency_factors, reshape(fixtures[(case, "inefficiency", 0)], nblck, npar))]
        for b in 1:nblck
            # fewer than 100 draws: MATLAB's means of empty groups are NaN
            m = rows(case, "geweke$b")
            @test all(isnan, m)
            push!(g, gap(hcat(d.geweke.posterior_mean[:, b], d.geweke.posterior_std[:, b], d.geweke.prob_chi2_test[:, :, b]), m))
        end
        if nblck > 1
            bg = d.brooks_gelman
            @test bg.iterations[[1, end]] == fixtures[(case, "bg_iterations", 0)] && length(bg.iterations) == only(fixtures[(case, "bg_lines", 0)])
            append!(g, [gap(bg.univariate[:, j, i], fixtures[(case, "bg$i", j)]) for i in 1:npar for j in 1:6])
        else
            @test d.brooks_gelman === nothing && !haskey(fixtures, (case, "bg_lines", 0))
        end
        @printf("  %-10s %d draws, %d chains: largest gap %.1e\n", case, size(draws, 1), nblck, maximum(g))
        @test maximum(g) <= 1e-9
    end
    # the random-walk Metropolis-Hastings: none with 2000 draws or fewer
    d = @test_logs (:warn, r"not bigger than 2000") D.mcmc_convergence_diagnostics(rand(30, 2, 2), rand(30, 2); names = ["a", "b"], display = false)
    @test d.geweke === nothing
    # the command
    mktempdir() do tmp
        common = read(joinpath(@__DIR__, "..", "sw2007", "sw2007_common.inc"), String)
        write(joinpath(tmp, "sw2007_model.inc"), first(split(common, r"^estimated_params;"m)))
        cp(joinpath(@__DIR__, "..", "sw2007", "usmodel_data.csv"), joinpath(tmp, "usmodel_data.csv"))
        write(joinpath(tmp, "diag.mod"), read(joinpath(@__DIR__, "sw_uniform.mod"), String) *
              "\nestimation(datafile='usmodel_data.csv', first_obs=1, nobs=80, plot_priors=0, nograph, graph_format=none, mh_replic=8, mh_nblocks=3, mh_drop=0.25, posterior_sampling_method='slice');\n")
        context = redirect_stdout(() -> cd(() -> dynare(joinpath(tmp, "diag.mod"), "stoponerror"), tmp), devnull)
        bg = context.results.model_results[1].estimation.convergence.brooks_gelman
        @test maximum(gap(bg.univariate[:, j, i], fixtures[("uniform,1", "bg$i", j)]) for i in 1:4 for j in 1:6) <= 1e-9
    end
end
