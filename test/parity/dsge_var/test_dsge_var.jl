# Parity test: the estimation of a DSGE-VAR (estimation(dsge_var, dsge_varlag)) against MATLAB Dynare 7.2.
# Fixtures, tolerances and how to regenerate them: README.md here.
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # pp_last_error_message
include(joinpath(@__DIR__, "..", "measured_noise.jl"))        # the criterion for ill-conditioned points

const DV_DIR = @__DIR__

dv_csv(file) = CSV.File(joinpath(DV_DIR, file); comment = "#", stringtype = String, types = Dict(:value => Float64, :name => String), validate = false)

# fixtures_<case>.csv: quantity => values
function dv_fixture(case)
    d = Dict{String, Vector{Float64}}()
    for r in dv_csv("fixtures_$case.csv")
        push!(get!(d, r.quantity, Float64[]), r.value)
    end
    return d
end
dv_square(v) = (n = isqrt(length(v)); reshape(v, n, n))

# points_<case>.csv, in order: point => (quantity => values)
function dv_points(case)
    points = Pair{String, Dict{String, Vector{Float64}}}[]
    for r in dv_csv("points_$case.csv")
        (isempty(points) || first(points[end]) != r.point) && push!(points, r.point => Dict{String, Vector{Float64}}())
        push!(get!(last(points[end]), r.quantity, Float64[]), r.value)
    end
    return points
end

# the plain rule of the parity tests (an infinite or missing value of MATLAB only matches the same value)
dv_close(julia, matlab; tol = 1e-9) = length(julia) == length(matlab) &&
    all(isequal(a, b) || (isfinite(a) && isfinite(b) && abs(a - b) <= tol*max(1, abs(b))) for (a, b) in zip(julia, matlab))
dv_gap(julia, matlab) = maximum(abs(a - b)/max(1, abs(b)) for (a, b) in zip(julia, matlab) if isfinite(b); init = 0.0)

# cases.txt: case => (model file, estimation command)
const DV_CASES = Dict(begin
    case, source, command = strip.(split(l, "|"))
    String(case) => (String(source), String(command))
end for l in eachline(joinpath(DV_DIR, "cases.txt")) if !startswith(l, "#"))

# the model of a case with its estimation command (or `command`), as make_fixtures.m writes it
function dv_text(case; command = DV_CASES[case][2])
    src = read(joinpath(DV_DIR, DV_CASES[case][1]), String)
    return src[1:first(findfirst("\nestimation(", src))] * command * "\n"
end

function dv_run_text(name, text, tmp; output = devnull)
    for (dir, file) in ((DV_DIR, "datarabanal_hybrid.csv"), (DV_DIR, "growth_data.csv"), (joinpath(DV_DIR, "..", "sw2007"), "sw2007_common.inc"),
                        (joinpath(DV_DIR, "..", "sw2007"), "usmodel_data.csv"))
        isfile(joinpath(tmp, file)) || cp(joinpath(dir, file), joinpath(tmp, file))
    end
    path = joinpath(tmp, "$name.mod")
    write(path, text)
    return redirect_stdout(output) do
        cd(() -> dynare(path, "stoponerror"), tmp)
    end
end

# runs a case in a temporary folder; returns the context, the sample and the orders of the parameters
function dv_run(case, tmp)
    D = Dynare
    context = dv_run_text(case, dv_text(case), tmp)
    context isa D.Context || error(pp_last_error_message())
    lags = context.workspaces[:dsge_varlag]
    observations = Matrix{Union{Missing, Float64}}(permutedims(Matrix(context.work.data)))
    context.work.likelihood.loglinear && D.log_observations!(observations)
    context.work.likelihood.prefilter == 1 && D.demean_observations!(observations)
    perm = D.matlab_parameter_order(context.work.estimated_parameters)
    return context, D.DsgeVarSample(observations, lags), perm, invperm(perm)
end

dv_weight_index(context) = context.symboltable["dsge_prior_weight"].orderintype

# The checks listed as ill conditioned, by their cause, and compared with the measured-noise criterion (../measured_noise.jl; noise.csv by make_noise.m). An
# entry whose measured noise doesn't exceed its plain tolerance keeps the plain rule.
# - The Hessian of the two cases of Smets and Wouters, and what follows from it: the likelihood inverts the second moments of the regressors of a VAR in seven
#   observed variables (29 regressors, or 15), nearly collinear in the DSGE model, so that rounding moves the objective by about 1e-11, and the second
#   differences of hessian.m divide that by the product of two small steps.
const DV_NOISY_HESSIAN = ("sw_calibrated", "sw_estimated")
# - The end of the search of rabanal_infinite: newrat works with finite differences and stops when the improvement is small, here on the upper bound of a prior.
const DV_NOISY_SEARCH = ("rabanal_infinite",)
# - The points of growth.mod: the moments are not centred, and the variables move by about 2% around means of 0.8 and 2, so that the covariance matrix of the
#   innovations is a difference of numbers 1e4 times larger; the likelihood multiplies the logarithm of its determinant by the weight times the sample size.
const DV_NOISY_POINTS = ("levels", "loglinear")
dv_noise(case, quantity) = [t.move for t in dv_csv("noise.csv") if t.case == case && t.quantity == quantity]

# starting values, bounds, sample moments
function dv_check_sample(context, sample, perm, fx)
    D = Dynare
    lb, ub = D.mode_search_bounds(context)
    @test dv_close(lb[perm], fx["lb"]) && dv_close(ub[perm], fx["ub"])
    @test dv_close(D.get_initial_value_or_mean(context = context)[perm], fx["x0"])
    @test size(sample, 2) == only(fx["nobs"]) && sample.lags == only(fx["lags"])
    @test dv_close(vec(sample.mYY), fx["mYY"]) && dv_close(vec(sample.mYX), fx["mYX"]) && dv_close(vec(sample.mXX), fx["mXX"])
end

# the objective at MATLAB's points, and the VAR
function dv_check_points(context, sample, iperm, case)
    D = Dynare
    varobs = context.work.observed_variables
    params = context.work.params
    iw = dv_weight_index(context)
    saved = params[iw]
    f = D.newrat_objective(context, sample, varobs)
    problem = D.DSGELogPosteriorDensity(context, sample, varobs)
    ssws = D.SSWs(context, sample.data, varobs)
    gap = var_gap = 0.0
    codes = Int[]
    for (point, p) in dv_points(case)
        x = p["x"][iperm]
        @testset "$case, $point" begin
            params[iw] = only(p["weight"])
            fval, code, penalty, dlik = f(x)
            @test code == only(p["info1"])
            @test isempty(dlik)
            check(q, julia) = case in DV_NOISY_POINTS && code == 0 ?
                (@test measured_noise_check("$case, $point, $q", julia, p[q], dv_noise(case, "$point $q"); io = devnull).ok) : (@test dv_close(julia, p[q]))
            check("fval", [fval])
            @test dv_close([penalty], p["info4"])
            push!(codes, code)
            if code == 0
                gap = max(gap, dv_gap([fval], p["fval"]))
                @test problem(x) == -fval
                @test dv_close([D.logpriordensity(x, context.work.estimated_parameters)], p["lnprior"])
            else
                @test problem(x) == -Inf || code in (41, 42)      # (the density has the bounds of the priors only)
            end
            if haskey(p, "PHI_tilde")
                v = D.dsge_var_evaluation(x, context, sample, ssws)
                for q in ("PHI_tilde", "SIGMA_u_tilde", "iXX", "PHI_star", "SIGMA_u_star")
                    check(q, vec(getproperty(v, Symbol(q))))
                    var_gap = max(var_gap, dv_gap(vec(getproperty(v, Symbol(q))), p[q]))
                end
            end
        end
    end
    params[iw] = saved
    @printf("  %-20s %d points (codes %s): value within %.1e, VAR within %.1e\n", case, length(codes), join(sort(unique(codes)), ", "), gap, var_gap)
end


# the Hessian (relative to the scale of each entry), the standard deviations and the Laplace approximation at MATLAB's mode, with the tolerances
# of ../hessian, and the VAR there (oo_.dsge_var.posterior_mode)
function dv_check_mode(context, sample, perm, iperm, case, fx)
    D = Dynare
    varobs = context.work.observed_variables
    mode = fx["mode"][iperm]
    start = D.mode_search_steady_state_start(context)
    objective = D.bounded_minus_log_posterior(context, sample, varobs, start)
    @test dv_close([objective(mode)], fx["fval"])
    H = reshape(D.dynare_hessian(x -> objective(x[iperm]), fx["mode"]), length(mode), length(mode))
    Hm = dv_square(fx["hessian"])
    # at a mode on a bound (rabanal_infinite), the objective is infinite on one side: infinite and NaN entries, the same as MATLAB's
    finite = isfinite.(Hm)
    @test isfinite.(H) == finite
    s = [isfinite(x) ? sqrt(abs(x)) : 1.0 for x in diag(Hm)]
    gap = maximum((abs.(H .- Hm) ./ (s*s'))[finite])
    listed = case in DV_NOISY_HESSIAN
    if listed
        @test measured_noise_check("$case, Hessian", vec(H), fx["hessian"], dv_noise(case, "hessian"); plain = vec(1e-6*(s*s'))).ok
    else
        @test gap <= 1e-6
    end
    D.store_dsge_var_mode!(context, mode, sample, varobs)
    r = D.dsge_var_results(context)
    for (q, julia) in (("PHI_tilde", r.PHI_tilde), ("SIGMA_u_tilde", r.SIGMA_u_tilde), ("iXX", r.iXX), ("PHI_star", r.PHI_star),
                       ("SIGMA_u_star", r.SIGMA_u_star), ("iGXX_star", r.iGXX_star), ("ArtificialSampleSize", r.artificial_sample_size), ("DF", r.df))
        @test dv_close(vec(collect(julia)), fx[q])
    end
    message = @sprintf("at MATLAB's mode: Hessian gap %.1e", gap)
    if isfinite(only(fx["laplace"]))
        invhess = D.dynare_inverse_hessian(H)
        std = sqrt.(diag(invhess))
        std_gap = maximum(abs.(std ./ fx["std"] .- 1))
        approximation = D.laplace_approximation(invhess, objective(mode))
        laplace = approximation - only(fx["laplace"])
        if listed
            @test measured_noise_check("$case, standard deviations", std, fx["std"], dv_noise(case, "std"); plain = 1e-5*fx["std"]).ok
            @test measured_noise_check("$case, Laplace", approximation, only(fx["laplace"]), only(dv_noise(case, "laplace")); plain = 1e-4).ok
        else
            @test std_gap <= 1e-5
            @test abs(laplace) <= 1e-4
        end
        message *= @sprintf(", standard deviations %.1e, Laplace %.1e", std_gap, abs(laplace))
    end
    println("  $case: $message")
end

# MATLAB's search replayed (the optimizer gets MATLAB's value at each point it asks for, and must ask for MATLAB's points in order), and
# Dynare.jl's own objective at these points
function dv_check_trace(context, sample, iperm, case, fx)
    D = Dynare
    tab = dv_csv("trace_$case.csv")
    names = propertynames(tab)
    n = length(iperm)
    points = [[Float64(getproperty(t, names[k])) for k in 1:n] for t in tab]
    asked = Vector{Float64}[]
    replay = function (x)
        push!(asked, copy(x))
        k = length(asked)
        k <= length(points) || return NaN, 0, 0.0, Float64[]
        # (the recorded value of a rejected point has the penalty of the search in it; the optimizer adds it itself)
        return tab[k].info1 != 0 ? Inf : tab[k].fval, Int(tab[k].info1), tab[k].info4, Float64[]
    end
    res = occursin("mode_compute=5", DV_CASES[case][2]) ? D.newrat(replay, fx["x0"], hcat(fx["lb"], fx["ub"]), D.NewratOptions()) :
          D.csminwel1(replay, fx["x0"], D.CsminwelOptions())
    @test length(asked) == length(points)
    @test all(dv_close(a, b) for (a, b) in zip(asked, points))
    @test dv_close(res.x, fx["mode"])
    f = D.newrat_objective(context, sample, context.work.observed_variables)
    values = [f(x[iperm]) for x in points]
    @test [v[2] for v in values] == [t.info1 for t in tab]
    @test dv_close([v[3] for v in values], [t.info4 for t in tab])
    ok = [t.info1 == 0 for t in tab]
    @test dv_close([v[1] for v in values][ok], [t.fval for t in tab][ok])
    @printf("  %-20s replay of %d evaluations (%d rejected); own objective there within %.1e\n", case, length(tab), count(!, ok),
            dv_gap([v[1] for v in values][ok], [t.fval for t in tab][ok]))
end

# the end of Dynare.jl's own search (the criteria of ../newrat: 0.01 standard deviation, and 1e-6 for the log posterior; ../hessian: 1e-2 for the
# standard deviations and the Laplace approximation)
function dv_check_end(context, perm, case, fx)
    r = context.results.model_results[1].estimation
    fval = -Dynare.DSGELogPosteriorDensity(context, context.workspaces[:dv_sample], context.work.observed_variables)(r.posterior_mode)
    if case in DV_NOISY_SEARCH
        @test measured_noise_check("$case, end of the search, value", fval, only(fx["fval"]), only(dv_noise(case, "fval")); plain = 1e-6).ok
        @test measured_noise_check("$case, end of the search, mode", r.posterior_mode[perm], fx["mode"], dv_noise(case, "mode")).ok
    else
        @test abs(fval - only(fx["fval"])) <= 1e-6
    end
    laplace = r.marginal_density["LaplaceApproximation"]
    if isfinite(only(fx["laplace"]))
        z = maximum(abs.(r.posterior_mode[perm] .- fx["mode"]) ./ fx["std"])
        @test z <= 0.01
        @test maximum(abs.(r.posterior_mode_std[perm] ./ fx["std"] .- 1)) <= 1e-2
        @test abs(laplace - only(fx["laplace"])) <= 1e-2
        @printf("  %-20s own search: mode within %.1e standard deviation, value %.10g (MATLAB %.10g), Laplace %.6f (%.6f)\n", case, z, fval,
                only(fx["fval"]), laplace, only(fx["laplace"]))
    else
        @test isnan(laplace)
        @printf("  %-20s own search: value %.10g (MATLAB %.10g), no Laplace approximation (nor in MATLAB)\n", case, fval, only(fx["fval"]))
    end
end

# the MCMC on MATLAB's draws, from MATLAB's mode and covariance matrix
function dv_check_mcmc(context, sample, perm, iperm, case, fx)
    D = Dynare
    est = context.results.model_results[1].estimation
    npar = length(perm)
    normals = [Float64(getproperty(t, k)) for k in Symbol.("z", 1:npar), t in dv_csv("normals_$case.csv")]
    iterations = dv_csv("iterations_$case.csv")
    uniforms = [Float64(t.u) for t in iterations if !isnan(t.u)]
    chains = dv_csv("chains_$case.csv")
    cols = propertynames(chains)[2:npar + 1]
    nblck = maximum(t.block for t in chains)
    replic = length(chains) ÷ nblck
    draws = zeros(replic, npar, nblck)
    logpost = zeros(replic, nblck)
    for (l, t) in enumerate(chains)
        i = (l - 1) % replic + 1
        draws[i, :, t.block] = [getproperty(t, c) for c in cols]
        logpost[i, t.block] = t.logpost
    end
    rng = D.MHReplayRandom(normals, uniforms)
    @test all(==(fx["jscale"][1]), fx["jscale"])
    @test D.mh_jscale(D.MHOptions(replic = replic, nblck = nblck), npar) ≈ fx["jscale"][1] rtol = 1e-14
    redirect_stdout(devnull) do
        D.posterior_sampler!(context, sample, context.work.observed_variables, fx["mode"][iperm], dv_square(fx["covariance"])[iperm, iperm];
                             options = D.MHOptions(replic = replic, nblck = nblck), rng = rng)
    end
    @test rng.inormal == size(normals, 2) && rng.iuniform == length(uniforms)
    gap = maximum(abs.(est.mh_chains.draws .- draws))
    @test gap <= 1e-10
    @test maximum(abs.(est.mh_chains.logpost .- logpost)) <= 1e-6
    @test dv_close(est.mh_statistics.mean, fx["metropolis_mean"])
    @test abs(est.mh_statistics.log_marginal_density_mhm - only(fx["mhm"])) <= 1e-8
    @printf("  %-20s MCMC replay: %d proposals, draws within %.1e, log posterior within %.1e\n", case, length(iterations), gap,
            maximum(abs.(est.mh_chains.logpost .- logpost)))
end

# the posterior IRFs of the DSGE model and of the VAR on MATLAB's draws
function dv_check_irf(context, sample, iperm, case, fx, horizon)
    D = Dynare
    varobs = String.(context.work.observed_variables)
    npar = length(iperm)
    draws = reshape(fx["irf_draws"], :, npar)[:, iperm]
    z = [Float64(t.z) for t in dv_csv("irf_normals_$case.csv")]
    position = Ref(0)
    function normal(m, n)
        position[] += m*n
        return reshape(z[(position[] - m*n + 1):position[]], m, n)
    end
    dsge = D.posterior_irf(context, draws, sample, varobs; variables = varobs, irf = horizon, normal = normal, display = false)
    @test position[] == length(z)
    var = D.posterior_irf_bvardsge_results(context)
    n = length(varobs)
    gaps = Float64[]
    for (model, r) in (("dsge", dsge), ("bvardsge", var))
        @test r.variables == varobs && length(r.shocks) == n
        for (q, field) in (("Mean", :mean), ("Median", :median), ("Var", :var), ("HPDinf", :hpd_inf), ("HPDsup", :hpd_sup))
            julia = vec(getproperty(r.irf, field))
            matlab = fx["irf_$(model)_$q"]
            @test dv_close(julia, matlab)
            push!(gaps, dv_gap(julia, matlab))
        end
        # MATLAB: periods × deciles for each variable and shock
        julia = vec(permutedims(r.irf.deciles, (2, 1, 3, 4)))
        @test dv_close(julia, fx["irf_$(model)_deciles"])
    end
    @printf("  %-20s posterior IRFs on MATLAB's draws (%d parameter draws): within %.1e\n", case, size(draws, 1), maximum(gaps))
end

@testset "DSGE-VAR parity (MATLAB Dynare 7.2)" begin
    D = Dynare
    mktempdir() do tmp
        for case in ("rabanal_calibrated", "rabanal_estimated", "rabanal_infinite", "rabanal_prefilter", "sw_calibrated", "sw_estimated", "levels", "loglinear")
            @testset "$case" begin
                fx = dv_fixture(case)
                t = @elapsed ((context, sample, perm, iperm) = dv_run(case, tmp))
                @printf("  %-20s command: %.1f s\n", case, t)
                context.workspaces[:dv_sample] = sample
                est = context.results.model_results[1].estimation
                haskey(fx, "mode") && dv_check_end(context, perm, case, fx)
                own_irf = D.posterior_irf_bvardsge_results(context)
                dv_check_sample(context, sample, perm, fx)
                dv_check_points(context, sample, iperm, case)
                haskey(fx, "mode") && dv_check_mode(context, sample, perm, iperm, case, fx)
                isfile(joinpath(DV_DIR, "trace_$case.csv")) && dv_check_trace(context, sample, iperm, case, fx)
                if haskey(fx, "mhm")
                    # the command's own draws
                    @test size(est.mh_chains.draws, 3) == (case == "rabanal_calibrated" ? 1 : 2)
                    @test own_irf !== nothing && all(isfinite, own_irf.irf.mean)
                    dv_check_mcmc(context, sample, perm, iperm, case, fx)
                    dv_check_irf(context, sample, iperm, case, fx, case == "rabanal_calibrated" ? 12 : 8)
                end
                if haskey(fx, "smoothed_y")
                    # the smoother of the DSGE model at MATLAB's mode, on the sample with its initial observations
                    D.estimation_smoother!(context, fx["mode"][iperm], sample, context.work.observed_variables, D.EstimationOptions(smoother = true))
                    s = est.smoother
                    gap = 0.0
                    for (names, values) in ((s.exogenous_names, s.smoothed_shocks), (s.endogenous_names, s.smoothed_variables)), (k, name) in enumerate(names)
                        haskey(fx, "smoothed_$name") || continue
                        @test dv_close(values[:, k], fx["smoothed_$name"])
                        gap = max(gap, dv_gap(values[:, k], fx["smoothed_$name"]))
                    end
                    @printf("  %-20s smoother within %.1e\n", case, gap)
                end
            end
        end
    end
end

# matlab_behaviour.txt: name => outcome
dv_behaviour() = Dict(String(strip(first(p))) => String(strip(last(p)))
                      for p in (split(l, " | "; limit = 2) for l in eachline(joinpath(DV_DIR, "matlab_behaviour.txt")) if !startswith(l, "#")))

# growth.mod with the replacements of a line of behaviour_cases.txt
function dv_behaviour_text(replacements)
    text = read(joinpath(DV_DIR, "growth.mod"), String)
    for r in split(replacements, ";;")
        old, new = strip.(split(r * " ", "=> "; limit = 2))
        old = replace(old, "@" => "\n")
        @assert length(findall(old, text)) == 1 "\"$old\" not found once"
        text = replace(text, old => new)
    end
    return text
end

@testset "DSGE-VAR: other options, and what MATLAB rejects" begin
    D = Dynare
    matlab = dv_behaviour()
    # MATLAB's dates of a file without dates, 1Y, 2Y, ... are the row numbers here
    squeeze(s) = strip(replace(s, r"\s+" => " ", r"\((\d+)Y\)" => s"(\1)"))
    mktempdir() do tmp
        lines = readlines(joinpath(DV_DIR, "growth_data.csv"))
        lines[40] = replace(lines[40], r",.*" => ",NaN")
        write(joinpath(tmp, "growth_missing.csv"), join(lines, "\n") * "\n")
        for l in eachline(joinpath(DV_DIR, "behaviour_cases.txt"))
            startswith(l, "#") && continue
            name, replacements = String.(strip.(split(l, "|"; limit = 2)))
            @testset "$name" begin
                local context
                message = try
                    context = dv_run_text("b_$name", dv_behaviour_text(replacements), tmp)
                    context isa D.Context ? "runs" : pp_last_error_message()
                catch e
                    sprint(showerror, e)
                end
                m = match(r"^runs (\S+)$", matlab[name])
                if m !== nothing
                    @test message == "runs"
                    sample = D.DsgeVarSample(permutedims(Matrix(context.work.data)), context.workspaces[:dsge_varlag])
                    f = D.newrat_objective(context, sample, context.work.observed_variables)
                    # a point of the likelihood of growth.mod, listed as ill conditioned (DV_NOISY_POINTS): the measured-noise criterion with MATLAB's own
                    # move at this point (behaviour_noise.csv, by make_behaviour.m); a point whose move is small keeps the plain rule
                    @test measured_noise_check("behaviour $name", f(D.get_initial_value_or_mean(context = context))[1], parse(Float64, m.captures[1]),
                                               only(t.move for t in dv_csv("behaviour_noise.csv") if t.case == name)).ok
                elseif startswith(name, "irf_")
                    # MATLAB stops with an error of its own arithmetic; a message that says why here
                    @test occursin("is not supported", message)
                else
                    @test occursin(squeeze(matlab[name]), squeeze(message))
                end
            end
        end
        for code in (52, 53)
            @test D.estimation_error_message(code) == matlab["code$code"]
        end

        growth(replacements...) = dv_behaviour_text(join(("first_obs=4 => first_obs=5", replacements...), " ;; "))
        message(name, text) = try
            dv_run_text(name, text, tmp) isa D.Context ? "no error" : pp_last_error_message()
        catch e
            sprint(showerror, e)
        end
        @testset "errors of Dynare.jl and of the preprocessor" begin
            @test occursin("heteroskedastic_filter with dsge_var is not supported", message("e1", growth("dsge_var=.9 => dsge_var=.9, heteroskedastic_filter")))
            @test occursin("dsge_var option", message("e2", growth("dsge_var=.9 => dsge_varlag=2")))
            # more shocks than observed variables: the posterior IRFs need as many
            irf = "mode_compute=0, mh_replic=0, => mode_compute=4, mh_replic=50, bayesian_irf,"
            @test occursin("the number of shocks must equal the number of observed variables", message("e3", growth("varexo ea eb; => varexo ea eb ec;", "y = 2*a* => y = 2*a*exp(ec)*", irf)))
        end

        @testset "a second command without the option, and the data command" begin
            # dynare_estimation.m: a model with the parameter dsge_prior_weight is estimated as a DSGE-VAR, with the lags of the command before
            text = growth("dsge_var=.9 => dsge_var=.9, dsge_varlag=3")
            again = "estimation(datafile='growth_data.csv', first_obs=5, mode_compute=4, mh_replic=0, plot_priors=0, nograph);\n"
            context = dv_run_text("again", text * again, tmp)
            r = D.dsge_var_results(context)
            @test r.lags == 3 && r.weight == 0.9
            @test size(r.PHI_tilde) == (7, 2)
            sample = permutedims(Matrix(context.work.data))
            @test size(sample) == (2, 99)
            # the same sample from a data command
            dated = replace(text, "estimation(datafile='growth_data.csv', first_obs=5," => "data(file='growth_data.csv', first_obs=5Y, last_obs=100Y);\nestimation(")
            @test dated != text
            context = dv_run_text("dated", dated, tmp)
            @test permutedims(Matrix(context.work.data)) == sample
            @test occursin("cannot be less than the first date", message("dated0", replace(dated, "first_obs=5Y, " => "")))
        end

        @testset "mode_file, the posterior analyses and the graphs" begin
            fx = dv_fixture("rabanal_calibrated")
            names = String[t.name for t in dv_csv("fixtures_rabanal_calibrated.csv") if t.quantity == "mode"]
            D.MAT.matwrite(joinpath(tmp, "matlab_mode.mat"), Dict("xparam1" => reshape(fx["mode"], :, 1), "hh" => dv_square(fx["hessian"]),
                                                                 "parameter_names" => reshape(names, :, 1), "fval" => only(fx["fval"])))
            command = "estimation(datafile='datarabanal_hybrid.csv', first_obs=50, nobs=90, dsge_var=.8, mode_compute=0, mode_file=matlab_mode, mh_nblocks=1, " *
                      "mh_replic=100, sub_draws=30, irf=10, bayesian_irf, moments_varendo, smoother, nodiagnostic, plot_priors=0) y;"
            context = dv_run_text("graphs", dv_text("rabanal_calibrated"; command = command), tmp)
            est = context.results.model_results[1].estimation
            @test abs(est.marginal_density["LaplaceApproximation"] - only(fx["laplace"])) <= 1e-6
            @test dv_close(vec(D.dsge_var_results(context).PHI_tilde), fx["PHI_tilde"])
            # check_list_of_variables.m: the observed variables, whatever the list of the command
            varobs = ["pie", "r", "rw", "y"]
            @test D.posterior_irf_results(context).variables == D.posterior_irf_bvardsge_results(context).variables == varobs
            @test D.posterior_moments_results(context).variables == varobs
            # the smoother runs on the initial observations too
            @test est.posterior_smoother !== nothing && size(context.work.data, 1) == 94
            figs = D.posterior_irf_graph_results(context)
            @test length(figs) == 4 && all(f -> length(f.panels) == 4 && all(isfile, f.files) && !isempty(f.files), figs)
            var = D.posterior_irf_bvardsge_results(context)
            for (k, f) in enumerate(figs), (j, panel) in enumerate(f.panels)
                # two areas, the mean of the DSGE model, then the mean and the HPD band of the VAR in dashed lines (PosteriorIRF_core2.m)
                @test [s.kind for s in panel.series] == [:area, :area, :line, :line, :line, :line]
                @test [s.linestyle for s in panel.series[3:end]] == ["-", "--", "--", "--"] && [s.width for s in panel.series[3:end]] == [3, 2, 1, 1]
                @test panel.series[4].y == var.irf.mean[:, j, k] && panel.series[5].y == var.irf.hpd_inf[:, j, k]
                @test panel.series[1].base == min(minimum(var.irf.hpd_inf[:, j, k]), minimum(D.posterior_irf_results(context).irf.hpd_inf[:, j, k]))
            end
        end
    end
end
