# Parity test: a model whose unit root is that of a forward-looking variable (unit_forward.inc) with lik_init = 1, where MATLAB
# Dynare 7.2 counts it as unstable (qz_criterium = 1 - 1e-6) and solves the model: the smoother, calib_smoother and the objective.
# Fixtures and how to regenerate them: README.md here, "A forward-looking unit root".
using Dynare
using Test

const OFF_DIR = @__DIR__
const OFF_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

off_gap(j, m) = length(j) != length(m) ? Inf :
    maximum((isnan(a) && isnan(b)) || a == b ? 0.0 : abs(a - b) / max(1, abs(b)) for (a, b) in zip(j, m); init = 0.0)

function off_run(name, lines)
    mktempdir() do tmp
        foreach(f -> cp(joinpath(OFF_DIR, f), joinpath(tmp, f)), ("unit_forward.inc", "occopt_rw_full.csv"))
        write(joinpath(tmp, name * ".mod"), join(lines, "\n") * "\n")
        redirect_stdout(() -> cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp), devnull)
    end
end

@testset "a forward-looking unit root with lik_init = 1 (MATLAB Dynare 7.2)" begin
    D = Dynare
    fx = Dict{String, Dict{String, Vector{Float64}}}()
    for l in eachline(joinpath(OFF_DIR, "fixtures_forward.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        get!(Dict{String, Vector{Float64}}, fx, String(f[1]))[String(f[2])] = parse.(Float64, f[3:end])
    end
    cases = Pair{String, Vector{String}}[]
    for l in eachline(joinpath(OFF_DIR, "cases_forward.txt"))
        startswith(l, "===") ? push!(cases, String(strip(split(l[4:end], "|")[1])) => String[]) :
            startswith(l, "#") || isempty(strip(l)) || push!(cases[end].second, l)
    end

    @testset "$name" for (name, lines) in cases
        results = off_run("f_" * name, lines).results.model_results[1]
        est = results.estimation
        s = est.smoother
        info = name == "estimation" ? est.smoother_info : est.calib_smoother
        endo = String.(s.endogenous_names)
        gaps = Dict{String, Float64}()
        for (object, m) in fx[name]
            q, v = String.(split(object, ':'))
            i = findfirst(==(v), endo)
            r = match(r"^(\D+?)(\d*)(?:_(\d+))?$", q)
            step = isempty(r[2]) ? 0 : findfirst(==(parse(Int, r[2])), s.filter_step_ahead)
            j = r[3] === nothing ? 0 : parse(Int, r[3])
            jl = q == "SmoothedVariables" ? s.smoothed_variables[:, i] :
                 q == "UpdatedVariables" ? s.updated_variables[:, i] :
                 q == "SmoothedShocks" ? s.smoothed_shocks[:, findfirst(==(v), String.(s.exogenous_names))] :
                 q == "initial_state" ? s.initial_state :
                 r[1] == "filtered" ? s.filtered_variables_k_step_ahead[step, i, :] :
                 r[1] == "variance" ? s.state_uncertainty[i, j, :] :
                 step == 0 ? info.variance[i, j, :] : info.k_step_ahead_variances[step, i, j, :]
            gaps[r[1]] = max(get(gaps, r[1], 0.0), off_gap(jl, m))
        end
        println("  $name: ", join(["$q $(round(g, sigdigits = 2))" for (q, g) in sort!(collect(gaps))], ", "))
        @test haskey(gaps, "SmoothedVariables")
        for (q, g) in gaps
            @test g <= OFF_TOL
        end
    end

    @testset "the objective" begin
        context = off_run("f_objective", ["@#include \"unit_forward.inc\""])
        varobs = context.work.observed_variables
        Y = D.get_transposed_data!(context, joinpath(OFF_DIR, "occopt_rw_full.csv"), D.EstimationOptions().data, varobs,
                                   D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
        maxgap = 0.0
        for tag in sort!(unique(first.(split.(keys(fx["objective"]), ':'))))
            m = Dict(q => get(fx["objective"], "$tag:$q", Float64[]) for q in ("param", "objective", "dlik"))
            context.work.likelihood = D.check_likelihood_options(D.LikelihoodOptions(lik_init = parse(Int, tag[4])))
            fval, code, penalty, lik = D.newrat_objective(context, Y, varobs)(m["param"])
            info1, info2, info4, mfval = m["objective"]
            @test code == info1
            @test off_gap([penalty], [info4]) <= OFF_TOL
            @test off_gap([fval], [mfval]) <= OFF_TOL
            # the posterior density of the MCMC and of the Hessian
            lp = D.DSGELogPosteriorDensity(context, Y, varobs)(m["param"])
            @test info1 == 0 ? off_gap([-lp], [mfval]) <= OFF_TOL : !isfinite(lp)
            isempty(m["dlik"]) || @test off_gap(lik[2:end], m["dlik"]) <= OFF_TOL
            info1 == 0 && (maxgap = max(maxgap, off_gap([fval], [mfval])))
        end
        println("  objective: largest gap $(round(maxgap, sigdigits = 2))")
    end
end
