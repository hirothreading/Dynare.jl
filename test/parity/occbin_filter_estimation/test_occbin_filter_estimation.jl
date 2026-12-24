# Parity test: the estimation command from start to end with an occasionally binding constraint and presample, lik_init = 2
# or diffuse_filter (mode search, Hessian and Laplace approximation, MCMC, smoother) against MATLAB Dynare 7.2. Fixtures,
# criteria and how to regenerate them: README.md here.
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @printf, @sprintf   # Printf is not a test dependency
using Test

include(joinpath(@__DIR__, "..", "measured_noise.jl"))

const OFE_DIR = @__DIR__
const OFE_TOL = 1e-9             # values, terms, smoothers: |Julia - MATLAB| <= 1e-9 max(1, |MATLAB|)
const OFE_TOL_POINTS = 1e-10     # points of the replayed search, draws of the replayed chains (../newrat, ../mcmc)
const OFE_TOL_HESSIAN = 1e-6     # entries of the Hessian over sqrt(|H_ii H_jj|) (../hessian)
const OFE_TOL_LAPLACE = 1e-4     # Laplace approximation (../hessian)
const OFE_CASES = ("pkf_presample4", "pkf_lik2", "ivf_presample4", "rw_diffuse")
const OFE_INPUTS = [joinpath(OFE_DIR, "..", "occbin_nkm", "NKM_common.inc"), joinpath(OFE_DIR, "..", "occbin_nkm", "nkm_data.csv"),
                    joinpath(OFE_DIR, "..", "occbin_filter_options", "nkm_rw.inc"),
                    joinpath(OFE_DIR, "..", "occbin_filter_options", "occopt_rw_full.csv")]

# The replayed search of this case: an outer product with condition number 1.4e13 (one step of the finite differences ends at a
# jump of the objective) gives the direction of its second line search, so 25 points from evaluation 246 on differ by up to
# 2e-3 (relative) by roundoff in its inverse: @test_broken for all the points, tested for the evaluations before.
const OFE_REPLAY_EXACT = Dict("pkf_presample4" => 245)

struct OFEFixture
    text::Dict{String, String}
    number::Dict{String, Float64}
    array::Dict{String, Matrix{Float64}}
end

# <case>.csv and the arrays of <case>.f64 (float64, little endian, column-major)
function ofe_fixture(case)
    raw = ltoh.(reinterpret(Float64, read(joinpath(OFE_DIR, "$case.f64"))))
    f = OFEFixture(Dict(), Dict(), Dict())
    for r in CSV.File(joinpath(OFE_DIR, "$case.csv"); comment = "#", types = String, missingstring = nothing)
        if r.kind == "text"
            f.text[r.name] = r.value
        elseif r.kind == "number"
            f.number[r.name] = parse(Float64, r.value)
        else
            o, m, n = parse.(Int, split(r.value, ';'))
            f.array[r.name] = reshape(raw[o+1:o+m*n], m, n)
        end
    end
    return f
end

ofe_gap(j, m) = isequal(j, m) || j == m ? 0.0 : isfinite(m) && isfinite(j) ? abs(j - m) / max(1, abs(m)) : Inf
ofe_gaps(j, m) = size(j) == size(m) ? maximum(ofe_gap.(j, m); init = 0.0) : Inf

# the entries of two Hessians, relative to the scale of the entry (../hessian)
function ofe_hessian_gap(H, Hm)
    isfinite.(H) == isfinite.(Hm) || return Inf
    s = sqrt.(abs.(diag(Hm)))
    return maximum(abs.(H .- Hm) ./ (s * s'))
end

# runs `lines` as a .mod file in a temporary folder with the input files and MATLAB's mode files; the observations too
function ofe_run(name, fx, lines; datafile = fx.text["data"])
    mktempdir() do tmp
        foreach(f -> cp(f, joinpath(tmp, basename(f))), OFE_INPUTS)
        for c in OFE_CASES
            f = joinpath(OFE_DIR, "$(c)_mode.mat")
            isfile(f) && cp(f, joinpath(tmp, basename(f)))
        end
        # stock Dynare 7.2 (PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs")
        write(joinpath(tmp, name * ".mod"),
              join(["@#include \"$(fx.text["include"])\"", "occbin_setup($(fx.text["setup"]));",
                    "options_.occbin.likelihood.trap = false;"], "\n") * "\n" * join(lines, "\n") * "\n")
        context = redirect_stdout(devnull) do
            cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp)
        end
        D = Dynare
        u = D.Undated(typemin(Int))
        Y = D.get_transposed_data!(context, joinpath(tmp, datafile), D.EstimationOptions().data,
                                   context.work.observed_variables, u, u, 120)
        return context, Y
    end
end

ofe_command(fx, options) = "estimation(datafile='$(fx.text["data"])', nobs=120, first_obs=1, nograph, plot_priors=0, " *
                           "consider_all_endogenous, $(fx.text["options"]), $options);"

# records every evaluation of an objective of newrat
struct OFETraced{F}
    f::F
    points::Vector{Vector{Float64}}
end
(t::OFETraced)(x) = (push!(t.points, copy(x)); t.f(x))

# the results of the smoother in `context` against those of MATLAB (step "search" or "mcmc"); returns the largest gap
function ofe_check_smoother(context, fx, step; label)
    s = context.results.model_results[1].estimation.smoother
    o = context.results.model_results[1].occbin.smoother
    m = fx.array["smoother_$step"]
    names(q) = split(fx.text["smoother $step $q"], ';')
    column(all, v) = findfirst(==(v), String.(all))
    J = hcat(s.smoothed_variables[:, [column(s.endogenous_names, v) for v in names("smoothed")]],
             s.updated_variables[:, [column(s.endogenous_names, v) for v in names("updated")]],
             s.smoothed_shocks[:, [column(s.exogenous_names, v) for v in names("shocks")]])
    # every period of the sample, whatever presample is
    @test size(s.smoothed_variables, 1) == size(s.updated_variables, 1) == size(s.smoothed_shocks, 1) == 120
    @test size(m, 1) == 120
    @test size(J) == size(m)
    for q in ("error_flag", "warning_flag")
        haskey(fx.number, "smoother $step $q") && @test getproperty(o, Symbol(q)) == fx.number["smoother $step $q"]
    end
    ints(x) = parse.(Int, split(x))
    nr = count(k -> startswith(k, "regime $step "), keys(fx.text))
    matlab = [(ints(a), ints(b)) for (a, b) in (split(fx.text["regime $step $t"], '|') for t in 1:nr)]
    julia = [(Int.(h.regime[1]), Int.(h.regimestart[1])) for h in o.regime_history]
    @test nr >= 119
    @test julia == matlab
    move = get(fx.array, "smoother_$(step)_move", nothing)
    if move === nothing
        g = ofe_gaps(J, m)
        @test g <= OFE_TOL
    else
        c = measured_noise_check("$label smoother", vec(J), vec(m), vec(move))
        @test c.ok
        g = ofe_gaps(J, m)
    end
    binding = count(r -> any(!=(0), r[1]), matlab)
    @printf("  %s: smoother after the %s, %d periods, the constraint binds in %d regimes, largest gap %.1e\n", label, step, size(J, 1), binding, g)
    return g
end

@testset "estimation with OccBin and the options of the filter (MATLAB Dynare 7.2)" begin
    D = Dynare
    @testset "$case" for case in OFE_CASES
        fx = ofe_fixture(case)
        A, N = fx.array, fx.number
        noise = case == "pkf_lik2"      # lik_init = 2: everything is listed (../measured_noise.jl)
        # MATLAB's estimation ran with the option
        optionvalue(q) = parse(Float64, fx.text["option $q"])
        expected = Dict("pkf_presample4" => (4, 1, 0), "pkf_lik2" => (0, 2, 0), "ivf_presample4" => (4, 1, 0), "rw_diffuse" => (0, 3, 3))
        @test (optionvalue("presample"), optionvalue("lik_init")) == expected[case][1:2]

        # the estimation command at MATLAB's end point (its mode file), with the smoother
        context, Y = ofe_run("ofe_mode_file", fx, [ofe_command(fx, "mode_compute=0, mode_file='$(case)_mode', mh_replic=0, smoother")])
        varobs = context.work.observed_variables
        ep = context.work.estimated_parameters
        perm = D.matlab_parameter_order(ep)
        iperm = invperm(perm)
        n = length(perm)
        o = context.work.likelihood
        @test (o.presample, o.lik_init) == expected[case][1:2]
        @test D.matlab_parameter_name.(D.get_parameter_names(ep))[perm] == split(fx.text["parameters"], ';')
        x_end = vec(A["x"])
        results = context.results.model_results[1].estimation
        @test results.posterior_mode[perm] == x_end
        @test ofe_gap(results.marginal_density["LaplaceApproximation"], N["laplace"]) <= OFE_TOL_LAPLACE
        V, Vm = results.posterior_mode_covariance[perm, perm], A["variance"]
        @test maximum(abs.(V .- Vm)) <= OFE_TOL * maximum(abs.(Vm))
        ofe_check_smoother(context, fx, "search"; label = case)

        @testset "mode search" begin
            f = D.newrat_objective(context, Y, varobs)
            objective = x -> f(x[iperm])
            T = A["trace"]
            points = [T[k, 1:n] for k in axes(T, 1)]
            values, info1, info4 = T[:, n+1], Int.(T[:, n+2]), T[:, n+3]
            dlik = get(A, "dlik", nothing)
            terms(k) = dlik === nothing || info1[k] != 0 ? Float64[] : dlik[k, :]
            # Dynare.jl's objective at every point that MATLAB's search visited
            out = [objective(p) for p in points]
            @test [q[2] for q in out] == info1
            @test ofe_gaps([q[3] for q in out], info4) <= OFE_TOL
            ok = findall(==(0), info1)
            # every point of the search is listed (README.md, "Ill-conditioned points"): the measured-noise criterion, which keeps
            # the plain rule wherever ten times MATLAB's movement doesn't exceed it
            J, M = [q[1] for q in out[ok]], values[ok]
            move = vec(A["trace_move"])[ok]
            @test measured_noise_check("$case objective", J, M, move).ok
            moving = measured_noise_listable.(M, move)
            quiet = .!moving
            gap, gapq = ofe_gaps(J, M), ofe_gaps(J[quiet], M[quiet])
            # at a jump, where the criterion alone asserts little: MATLAB's value, or that of the other side of the jump, which
            # MATLAB takes in a perturbed run (plain tolerance)
            jump = move .> 1e-2
            @test all(min.(abs.(J .- M), abs.(abs.(J .- M) .- move))[jump] .<= measured_noise_plain.(M[jump]))
            @printf("  %s: %d points on a jump of the objective, Dynare.jl on the other side than MATLAB at %d\n", case, count(jump),
                    count(abs.(J .- M)[jump] .> measured_noise_plain.(M[jump])))
            gapd = 0.0
            if dlik === nothing
                @test all(isempty(q[4]) for q in out)
            else
                # minus the log prior and one term per period after the presample
                @test size(dlik, 2) == 1 + 120 - o.presample
                @test all(length(out[k][4]) == size(dlik, 2) for k in ok)
                Jd, Md = reduce(hcat, [out[k][4] for k in ok]), permutedims(dlik[ok, :])
                gapd = ofe_gaps(Jd[:, quiet], Md[:, quiet])
                @test measured_noise_check("$case terms", vec(Jd), vec(Md), vec(permutedims(A["dlik_move"][ok, :]))).ok
            end
            # replay: newrat gets MATLAB's values and terms and must ask for MATLAB's points
            requested = Vector{Vector{Float64}}()
            replay = function (x)
                push!(requested, copy(x))
                k = length(requested)
                k <= length(points) || return NaN, 0, 0.0, Float64[]
                return values[k], info1[k], info4[k], terms(k)
            end
            options = D.NewratOptions(maxiter = 2)
            res = D.newrat(replay, points[1], A["bounds"], options)
            @test length(requested) == length(points) == N["fcount"]
            m = min(length(requested), length(points))
            gapp, kp = findmax([ofe_gaps(requested[k], points[k]) for k in 1:m])
            if haskey(OFE_REPLAY_EXACT, case)
                @test ofe_gaps(reduce(hcat, requested[1:OFE_REPLAY_EXACT[case]]), reduce(hcat, points[1:OFE_REPLAY_EXACT[case]])) <= OFE_TOL_POINTS
                @test_broken gapp <= OFE_TOL_POINTS
            else
                @test gapp <= OFE_TOL_POINTS
            end
            @test ofe_gaps(res.x, x_end) <= OFE_TOL_POINTS
            @test res.fval == N["fval"]
            @test res.iterations == N["iterations"]
            @test res.exitflag == N["exitflag"]
            @printf("  %s: search of %d evaluations, %d without a value; objective within %.1e; where MATLAB's own value doesn't move (%d points) within %.1e, terms within %.1e; replay asks for %d points, within %.1e (evaluation %d)\n",
                    case, length(points), length(points) - length(ok), gap, count(quiet), gapq, gapd, length(requested), gapp, kp)
            # Dynare.jl's own search: reported, not tested (README.md: the paths part)
            traced = OFETraced(objective, Vector{Float64}[])
            own = D.newrat(traced, points[1], A["bounds"], options)
            k = findfirst(k -> ofe_gaps(traced.points[k], points[k]) > 1e-8, 1:min(length(traced.points), length(points)))
            @printf("  %s: Dynare.jl's own search: %d evaluations, points apart by more than 1e-8 from evaluation %s; minus log posterior %.6f (MATLAB %.6f); end points %.2g apart (relative)\n",
                    case, length(traced.points), k === nothing ? "-" : string(k), own.fval, N["fval"], maximum(abs.(own.x .- x_end) ./ abs.(x_end)))
        end

        @testset "Hessian, Laplace approximation, outer product" begin
            f = D.newrat_objective(context, Y, varobs)
            minus_logpost = D.bounded_minus_log_posterior(context, Y, varobs, D.mode_search_steady_state_start(context))
            objective = x -> minus_logpost(x[iperm])
            npd = 0
            for p in split(fx.text["points"], ';')
                x = vec(A["point $p x"])
                Hm = A["point $p hh"]
                fval = objective(x)
                H = D.dynare_hessian(objective, x)
                g = ofe_hessian_gap(H, Hm)
                # what the command does after a search: the posterior variance and the Laplace approximation
                Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
                    D.posterior_mode_after_search!(context, x[iperm], Y, varobs)
                end
                laplace = results.marginal_density["LaplaceApproximation"]
                V = results.posterior_mode_covariance
                is_pd = all(isfinite, V) && isposdef(Symmetric((V + V') / 2))
                laplace_m = N["point $p laplace"]
                npd += N["point $p is_pd"]
                @test is_pd == N["point $p is_pd"]
                @test isnan(laplace) == isnan(laplace_m)
                # newrat's outer product of gradients (mr_hessian), from the terms of the periods
                opgm = A["point $p opg"]
                hess_info = D.NewratHessInfo(D.NewratOptions().gstep, 1e-5, NaN, fill(1e-6, n), false)
                dum, gg, _, _, opg, _, _ = D.mr_hessian(x, z -> f(z[iperm]), fval, 0, 1e-5, hess_info, A["bounds"])
                @test (dum === nothing) == all(isnan, opgm)
                go = dum === nothing ? 0.0 : ofe_hessian_gap(opg, opgm)
                @test measured_noise_check("$case $p value", fval, N["point $p fval"], N["point $p fval_move"]).ok
                if dum !== nothing
                    s = sqrt.(abs.(diag(opgm)))
                    @test measured_noise_check("$case $p outer product", vec(opg), vec(opgm), vec(A["point $p opg_move"]); plain = OFE_TOL_HESSIAN .* vec(s * s')).ok
                end
                # every Hessian is listed (README.md, "Ill-conditioned points"): second differences of an objective that
                # rounds; the criterion keeps the plain rule wherever ten times MATLAB's movement doesn't exceed it
                s = sqrt.(abs.(diag(Hm)))
                @test measured_noise_check("$case $p Hessian", vec(H), vec(Hm), vec(A["point $p hh_move"]); plain = OFE_TOL_HESSIAN .* vec(s * s')).ok
                isnan(laplace_m) || @test measured_noise_check("$case $p Laplace", laplace, laplace_m, N["point $p laplace_move"]; plain = OFE_TOL_LAPLACE).ok
                @printf("  %s, %s: Hessian gap %.1e, outer product gap %.1e; positive definite %s, Laplace %.6f (MATLAB %.6f)\n",
                        case, p, g, go, is_pd, laplace, laplace_m)
            end
            # at least one point where the Laplace approximation is a number
            @test npd >= 1
        end

        haskey(A, "mcmc_proposals") && @testset "MCMC" begin
            replic = Int(N["mcmc replic"])
            @test (N["mcmc presample"], N["mcmc lik_init"]) == expected[case][1:2]
            s = D.mh_setup(context, Y, varobs)
            P = A["mcmc_proposals"]
            lpm = P[:, n+1]
            # Dynare.jl's log posterior at MATLAB's proposals; -Inf: rejected outside the bounds or without a value
            inside(x) = all(x .> s.proposal_bounds[1]) && all(x .< s.proposal_bounds[2])
            lp = [inside(P[k, 1:n]) ? s.logpost(P[k, 1:n]) : -Inf for k in axes(P, 1)]
            @test isfinite.(lp) == isfinite.(lpm)
            ok = findall(isfinite, lpm)
            gap = ofe_gaps(lp[ok], lpm[ok])
            if noise
                c = measured_noise_check("$case proposals", lp[ok], lpm[ok], vec(A["mcmc_move"])[ok])
                @test c.ok
            else
                @test gap <= OFE_TOL
            end
            # the chains with MATLAB's random numbers and Dynare.jl's own posterior
            invhess = D.mcmc_jumping_covariance(nothing, ep, "prior_variance")
            @test ofe_gaps(invhess[perm, perm], A["mcmc_invhess"]) <= OFE_TOL
            uniforms = filter(!isnan, P[:, n+2])
            rng = D.MHReplayRandom(permutedims(A["mcmc_normals"]), uniforms)
            options = D.MHOptions(replic = replic, nblck = 2, jscale = N["mcmc jscale"], init_scale_factor = N["mcmc init_scale_factor"],
                                  drop = N["mcmc drop"])
            redirect_stdout(devnull) do
                D.posterior_sampler!(context, Y, varobs, vec(A["mcmc_start"])[iperm], invhess; options = options, rng = rng, display = false)
            end
            @test rng.iuniform == length(uniforms)
            chains = results.mh_chains
            gapd = maximum(ofe_gaps(chains.draws[:, perm, b], A["mcmc_draws$b"]) for b in 1:2)
            @test gapd <= OFE_TOL_POINTS
            moved = [count(k -> chains.draws[k, :, b] != chains.draws[k-1, :, b], 2:replic) for b in 1:2]
            @test moved == [count(k -> A["mcmc_draws$b"][k, :] != A["mcmc_draws$b"][k-1, :], 2:replic) for b in 1:2]
            gaplp = maximum(ofe_gaps(chains.logpost[:, b], vec(A["mcmc_logpost$b"])) for b in 1:2)
            @test gaplp <= OFE_TOL
            gapm = ofe_gaps(ep.posterior_mean[perm], vec(A["mcmc_mean"]))
            @test gapm <= OFE_TOL
            @test ofe_gaps(ep.posterior_mean[perm], vec(A["mcmc_smoother_point"])) <= OFE_TOL
            mhm = results.marginal_density["ModifiedHarmonicMean"]
            @test ofe_gap(mhm, N["mcmc harmonic mean"]) <= OFE_TOL
            @printf("  %s: MCMC, %d proposals (%d without a value), log posterior within %.1e; %d and %d accepted, draws within %.1e, their log posterior within %.1e, posterior mean within %.1e, harmonic mean %.6f within %.1e\n",
                    case, length(lp), count(!isfinite, lpm), gap, moved..., gapd, gaplp, gapm, mhm, ofe_gap(mhm, N["mcmc harmonic mean"]))
            # the smoother that the command runs after an MCMC, at the posterior mean
            D.estimation_smoother!(context, collect(Float64, ep.posterior_mean), Y, varobs, D.EstimationOptions(nograph = true, display = false))
            ofe_check_smoother(context, fx, "mcmc"; label = case)
        end

        # the command makes that search, with the options in force (last: another .mod file replaces the model's functions)
        @testset "estimation command with the search" begin
            context2, _ = ofe_run("ofe_search", fx, [ofe_command(fx, "mode_compute=5, optim=('MaxIter', 2), mh_replic=0, smoother")])
            r2 = context2.results.model_results[1].estimation
            @test (context2.work.likelihood.presample, context2.work.likelihood.lik_init) == expected[case][1:2]
            @test size(r2.smoother.smoothed_variables, 1) == 120
            fval = D.newrat_objective(context2, Y, varobs)(r2.posterior_mode)[1]
            @test isfinite(fval) && fval < A["trace"][1, n+1]
            @printf("  %s: the estimation command ends at minus log posterior %.6f\n", case, fval)
        end
    end
end
