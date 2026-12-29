# Parity test of the posterior analyses of estimation(order = 2) and estimation(order = 3) (bayesian_irf, moments_varendo) against MATLAB Dynare 7.2, on MATLAB's
# posterior draws and random numbers. Fixtures, method and tolerances: README.md here.
using Dynare
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf
using Test

include("../preprocessor_binary.jl")
include("../measured_noise.jl")

const PO_DIR = @__DIR__
const PO_TOL = 1e-9          # |Julia - MATLAB| <= PO_TOL * the scale of the quantity (README.md; max(1, |MATLAB|) where none is given)

po_num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)
po_gap(j::Real, m::Real) = (isnan(j) && isnan(m)) || j == m ? 0.0 : isfinite(j) && isfinite(m) ? abs(j - m) / max(1.0, abs(m)) : Inf
po_gap(j::AbstractArray, m::AbstractArray) = size(j) == size(m) ? maximum(po_gap.(j, m); init = 0.0) : Inf
# relative to `scale`, by default the largest number of MATLAB's array: the responses and moments of the NKM are far below 1
po_largest(m) = maximum(abs, Iterators.filter(isfinite, m); init = 0.0)
function po_scaled_gap(j::AbstractArray, m::AbstractArray, scale::Real = po_largest(m))
    size(j) == size(m) || return Inf
    return maximum((isnan(a) && isnan(b)) || a == b ? 0.0 : isfinite(a) && isfinite(b) ? abs(a - b)/scale : Inf for (a, b) in zip(j, m); init = 0.0)
end
function po_cases(file)
    lines = [String.(strip.(split(l, '|'))) for l in eachline(joinpath(PO_DIR, file)) if !startswith(l, "#") && !isempty(strip(l))]
    return [c[1] => c[2:end] for c in lines]
end
po_error(f) = try
    f()
    ""
catch e
    sprint(showerror, e)
end

# <case>.csv and <case>.f64
function po_fixture(case)
    v = ltoh.(collect(reinterpret(Float64, read(joinpath(PO_DIR, "$case.f64")))))
    scalars, text, arrays, messages = Dict{String, Vector{Float64}}(), Dict{String, Vector{String}}(), Dict{String, Matrix{Float64}}(), String[]
    for l in eachline(joinpath(PO_DIR, "$case.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        if f[1] == "array"
            off, r, c = parse.(Int, f[end-2:end])
            arrays[join(f[2:end-3], ',')] = reshape(v[off+1:off+r*c], r, c)
        elseif f[1] in ("names", "varlist", "irf_shocks")
            text[f[1]] = String.(f[2:end])
        elseif f[1] == "message"
            push!(messages, join(f[2:end], ','))
        else
            scalars[f[1]] = po_num.(f[2:end])
        end
    end
    return (scalars = scalars, text = text, arrays = arrays, messages = messages)
end

const PO_TMP = mktempdir()
for f in (("../particle_filters/" .* ["nkm.inc", "nkm_states.inc", "sw.inc", "sw_growth.inc", "dsge.inc", "small.inc", "dsge_data.csv", "small_data.csv"])...,
          "../sw2007/usmodel_data.csv", "../sw2007/sw2007_common.inc", "../occbin_nkm/nkm_data.csv")
    cp(joinpath(PO_DIR, f), joinpath(PO_TMP, basename(f)))
end
cp(joinpath(PO_DIR, "unit_root.inc"), joinpath(PO_TMP, "unit_root.inc"))
# the data of the models, as po_lib.m
const PO_DATA = Dict("nkm" => "datafile='nkm_data.csv', nobs=40", "sw" => "datafile='usmodel_data.csv', first_obs=71, nobs=20",
                     "dsge" => "datafile='dsge_data.csv', nobs=30", "small" => "datafile='small_data.csv'",
                     "unit_root" => "datafile='small_data.csv'")

function po_run(name, model, define, before, options, variables = ""; data = PO_DATA[model])
    write(joinpath(PO_TMP, "$name.mod"), (define == "-" ? "" : "@#define $define\n") * "@#include \"$model.inc\"\n" * (before == "-" ? "" : before * "\n") *
          "estimation($options, $data, plot_priors=0) $variables;\n")
    return cd(() -> dynare("$name.mod", "stoponerror"), PO_TMP)
end

# the statistics over the draws, in MATLAB's fields
po_fields(pm; variance = "Variance") = (("Mean", pm.mean), ("Median", pm.median), (variance, pm.var), ("HPDinf", pm.hpd_inf), ("HPDsup", pm.hpd_sup))

const PO_HERE = pwd()
try
cd(PO_TMP)
@testset "posterior analyses at order 2 and 3 (MATLAB Dynare 7.2)" begin
D = Dynare
cases = po_cases("cases.txt")
normals = D.MAT.matread(joinpath(PO_DIR, "irf_draws.mat"))
# listed as ill conditioned: the responses with relative_irf (README.md)
moves = Dict((String(r[1]), String(r[2]), String(r[3])) => po_num.(r[4:end]) for r in (split(l, ',') for l in eachline(joinpath(PO_DIR, "noise.csv")) if !startswith(l, "#")))

@testset "bayesian_irf and moments_varendo on MATLAB's draws: $name" for (name, c) in cases
    fx = po_fixture(name)
    scalar(q) = only(fx.scalars[q])
    model, define, before, _, options, _ = c
    # the model and the filter (no MCMC)
    order = Int(scalar("order"))
    initialization = occursin("nonlinear_filter_initialization=3", options) ? ", nonlinear_filter_initialization=3" : ""
    # (the explosive model has no likelihood with some random numbers of a particle filter)
    algorithm = model == "small" ? "filter_algorithm=nlkf" : "number_of_particles=60"
    context = po_run("po_" * name, model, define, before, "order=$order, $algorithm, mode_compute=0, mh_replic=0, cova_compute=0, nograph$initialization")
    varobs = context.work.observed_variables
    ep = context.work.estimated_parameters
    perm = D.matlab_parameter_order(ep)
    iperm = invperm(perm)
    npar = length(ep)
    @test fx.text["names"] == D.matlab_parameter_name.(D.get_parameter_names(ep))[perm]
    filter_options = D.NonlinearFilterOptions(order = order, initialization = isempty(initialization) ? 1 : 3)
    # the posterior analyses don't use the data
    sample = D.NonlinearSample(zeros(length(varobs), 1), filter_options)
    # as during the command, which sets it back at its end (nonlinear_estimation_options)
    context.work.likelihood = D.with_fields(context.work.likelihood; lik_init = isempty(initialization) ? 1 : 2)
    # MATLAB's chains and the statistics of the parameters
    nblck, replic, drop = Int(scalar("nblck")), Int(scalar("mhdraws")), scalar("mh_drop")
    conf_sig = scalar("mh_conf_sig")
    raw = cat((fx.arrays["chain_$b"] for b in 1:nblck)...; dims = 3)
    @test size(raw) == (replic, npar + 1, nblck)
    chains = D.MHChains(raw[:, iperm, :], raw[:, end, :], zeros(nblck, npar), zeros(nblck), zeros(Int, nblck), NaN)
    mh = D.MHOptions(replic = replic, nblck = nblck, drop = drop, conf_sig = conf_sig, max_number_of_bytes = scalar("MaxNumberOfBytes"))
    B, flag, = D.posterior_number_of_subdraws(replic, nblck, drop, Int(scalar("sub_draws")), 1200)
    @test !flag && B == scalar("sub_draws")
    gaps = Dict{String, Float64}()
    gap!(k, j, m, g = po_scaled_gap(j, m)) = (gaps[k] = max(get(gaps, k, 0.0), g))
    stats = D.mh_posterior_statistics(D.MHChains(raw[:, 1:npar, :], chains.logpost, chains.initial, chains.initial_logpost, chains.accepted, NaN), mh)
    # (NaN or Inf where the kept draws of these short chains have a singular covariance matrix)
    isfinite(scalar("log_marginal_density_mhm")) && gap!("log marginal density", [stats.log_marginal_density_mhm], fx.scalars["log_marginal_density_mhm"])
    gap!("posterior mean", stats.mean, vec(fx.arrays["metropolis_mean"]))
    # MATLAB's choice of the draws
    S, subdraws = fx.arrays["subsample"], fx.arrays["subdraws"]
    function draws_of(call)
        u = vec(permutedims(S[Int.(S[:, 1]) .== call, 3:4]))
        k = Ref(0)
        draws, = D.posterior_subsample(chains, drop, B; uniform = () -> u[k[] += 1], max_nruns = D.mh_max_nruns(npar, mh))
        @test k[] == length(u) == 2B
        @test draws == subdraws[Int.(subdraws[:, 1]) .== call, 2:end][:, iperm]
        return draws
    end
    variables = fx.text["varlist"]
    exo = String.(D.get_exogenous(context.symboltable))
    pruning = scalar("pruning") == 1
    # bayesian_irf
    draws = draws_of(1)
    horizon, periods, replications = Int(scalar("irf")), Int(scalar("drop")), Int(scalar("replic"))
    horizon == 0 && (horizon = 40)
    z = vec(normals[name]) ./ 1e6
    position = Ref(0)
    function irf_draws(b, i, j)
        Σ = context.models[1].Sigma_e
        T, n = horizon + periods, size(Σ, 1)
        x = reshape(z[position[]+1:position[]+T*n], T, n)
        position[] += T*n
        return x * cholesky(Symmetric(Matrix(Σ))).U
    end
    explosive = startswith(name, "explosive")
    run_irf() = D.posterior_irf(context, draws, sample, varobs; variables = variables, irf = Int(scalar("irf")), irf_shocks = fx.text["irf_shocks"],
                                relative_irf = scalar("relative_irf") == 1, conf_sig = conf_sig, display = false, pruning = pruning, replic = replications,
                                drop = periods, irf_draws = irf_draws)
    irf = explosive ? (@test_logs (:warn, r"were explosive") match_mode = :any run_irf()) : run_irf()
    @test position[] == length(z)
    @test irf.shocks == (isempty(fx.text["irf_shocks"]) ? exo : filter(in(fx.text["irf_shocks"]), exo))
    @test count(startswith("oo:PosteriorIRF.dsge.Mean."), keys(fx.arrays)) == length(irf.shocks)*length(variables)
    @test size(irf.irf.mean, 1) == horizon
    listed = Dict{String, NTuple{4, Vector{Float64}}}()      # statistic => (Julia, MATLAB, MATLAB's moves, plain tolerance)
    function check_response(f, response, julia, matlab)
        # the scale: the size of the response; of its variance over the draws: the square of that
        scale = f == "Var" ? po_largest(fx.arrays["oo:PosteriorIRF.dsge.Mean.$response"])^2 : po_largest(matlab)
        if scalar("relative_irf") == 1
            entry = get!(() -> (Float64[], Float64[], Float64[], Float64[]), listed, f)
            foreach(append!, entry, (vec(julia), vec(matlab), moves[(name, f, response)], fill(PO_TOL*scale, length(matlab))))
        else
            gap!("PosteriorIRF.$f", julia, matlab, po_scaled_gap(julia, matlab, scale))
        end
    end
    for (k, shock) in enumerate(irf.shocks), (j, v) in enumerate(variables)
        for (f, a) in po_fields(irf.irf; variance = "Var")
            check_response(f, "$(v)_$shock", a[:, j, k], vec(fx.arrays["oo:PosteriorIRF.dsge.$f.$(v)_$shock"]))
        end
        check_response("deciles", "$(v)_$shock", permutedims(irf.irf.deciles[:, :, j, k]), fx.arrays["oo:PosteriorIRF.dsge.deciles.$(v)_$shock"])
    end
    ok = Dict(f => measured_noise_check("$name, PosteriorIRF.$f", julia, matlab, move; plain = plain).ok
              for (f, (julia, matlab, move, plain)) in sort(collect(listed); by = first))
    if name == "nkm3"
        # simult_! (src/stoch_simul.jl) at order 3 without pruning goes on in levels: its gaps to k_order_simul (MATLAB) are 20 to 40 times those of a recursion in deviations from the steady state (README.md)
        @test_broken ok["Mean"] && ok["Median"] && ok["deciles"]
        @test all(ok[f] for f in ("Var", "HPDinf", "HPDsup"))
    else
        foreach(f -> (@test ok[f]), sort(collect(keys(ok))))
    end
    # the explosive responses are zero in MATLAB, and nothing else is
    @test all(iszero, irf.irf.mean) == explosive
    # moments_varendo
    if occursin("moments_varendo", options)
        ar = Int(scalar("ar"))
        run_moments(draws) = D.posterior_theoretical_moments(context, draws, sample, varobs; variables = variables, ar = ar, pruning = pruning,
                                                             contemporaneous_correlation = scalar("contemporaneous_correlation") == 1, conf_sig = conf_sig, display = false)
        if pruning
            mom = run_moments(draws_of(2))
            P = "oo:PosteriorTheoreticalMoments.dsge"
            compared = 0
            # the scale of a covariance: the product of the standard deviations; of its variance over the draws: the square of that
            sd = [sqrt(only(fx.arrays["$P.covariance.Mean.$v.$v"])) for v in variables]
            largest_variance = maximum(po_largest(a) for (k, a) in fx.arrays if startswith(k, "$P.correlation.Variance."); init = 0.0)
            for i in eachindex(variables), j in eachindex(variables)
                key = "$(variables[i]).$(variables[j])"
                for (quantity, pm) in (("covariance", mom.covariance), ("contemporeaneous_correlation", mom.contemporaneous_correlation))
                    j < i || pm === nothing || for (f, a) in (po_fields(pm)..., ("deciles", nothing))
                        a = f == "deciles" ? pm.deciles[:, i, j] : [a[i, j]]
                        m = vec(fx.arrays["$P.$quantity.$f.$key"])
                        scale = quantity == "covariance" ? (f == "Variance" ? (sd[i]*sd[j])^2 : sd[i]*sd[j]) : f == "Variance" ? largest_variance : 1.0
                        gap!("$quantity.$f", a, m, po_scaled_gap(a, m, scale))
                        compared += 1
                    end
                end
                ar == 0 && continue
                for (f, a) in po_fields(mom.correlation)
                    m = vec(fx.arrays["$P.correlation.$f.$key"])
                    gap!("correlation.$f", a[i, j, :], m, po_scaled_gap(a[i, j, :], m, f == "Variance" ? largest_variance : 1.0))
                    compared += 1
                end
                for k in 1:ar
                    m = vec(fx.arrays["$P.correlation.deciles.$key{$k}"])
                    gap!("correlation.deciles", mom.correlation.deciles[:, i, j, k], m, po_scaled_gap(mom.correlation.deciles[:, i, j, k], m, 1.0))
                    compared += 1
                end
            end
            # every number of MATLAB's structure is compared (with ar = 0 it has empty fields)
            @test compared == count(k -> startswith(k, P) && !isempty(fx.arrays[k]), keys(fx.arrays))
            @test mom.variance_decomposition === mom.conditional_variance_decomposition === nothing
            @test any(contains("(conditional) variance decomposition only available at order=1. Skipping computations"), fx.messages)
        else
            @test run_moments(draws) === nothing
            @test scalar("has_PosteriorTheoreticalMoments") == 0
            @test any(contains("theoretical moments at order>1 require pruning. Skipping computations."), fx.messages)
        end
    end
    for (k, g) in sort(collect(gaps))
        @test g <= PO_TOL
        @printf("  %-16s %-42s gap %.1e\n", name, k, g)
    end
end

@testset "the commands of behaviour_cases.txt" begin
    # MATLAB's behaviour (matlab_behaviour.txt), then Dynare.jl's with its own random numbers
    behaviour, current = Dict{String, String}(), ""
    for l in eachline(joinpath(PO_DIR, "matlab_behaviour.txt"))
        startswith(l, "#") && continue
        startswith(l, " ") ? (behaviour[current] *= l * "\n") : (current = String(l); behaviour[current] = "")
    end
    list = Dict(po_cases("behaviour_cases.txt"))
    @test keys(list) == keys(behaviour)
    mcmc = "filter_algorithm=nlkf, mode_compute=0, cova_compute=0, mcmc_jumping_covariance=prior_variance, mh_nblocks=1, mh_jscale=0.05, nodiagnostic, nodisplay"
    function run(name)
        model, define, options = list[name]
        return po_run("b_" * name, model, define, "-", (occursin("mh_replic", options) ? "" : "mh_replic=30, ") * mcmc *
                      (occursin("graph", options) ? "" : ", nograph") * ", " * options)
    end
    # the pinned preprocessor doesn't know the option pruning of estimation
    runs_here(name) = PP_72 || !occursin("pruning", list[name][3])
    if !PP_72
        po_error(() -> run("moments_unit_root"))
        @test occursin("syntax error, unexpected PRUNING", pp_last_error_message())
    end
    tested = Set{String}()
    matlab(name) = (push!(tested, name); behaviour[name])
    for (name, message) in ("smoother" => "Particle Smoothers are not yet implemented.", "filtered_vars" => "Estimation::mcmc: Particle Smoothers are not yet implemented.",
                            "filter_step_ahead" => "Estimation::mcmc: Particle Smoothers are not yet implemented.", "forecast" => "Estimation::mcmc: Particle Smoothers are not yet implemented.",
                            "forecast_order3" => "Estimation::mcmc: Particle Smoothers are not yet implemented.", "sub_draws_irf" => "Estimation::mcmc: I cannot compute the posterior IRFs!",
                            "sub_draws_moments" => "Estimation::mcmc: I cannot compute the posterior moments for the endogenous variables!",
                            "moments_unit_root" => "the pruned state space currently does not support unit roots at higher order")
        @test occursin("  error:", matlab(name)) && occursin(message, behaviour[name])
        runs_here(name) && @test occursin(message, po_error(() -> run(name)))
    end
    # one state with a unit root: MATLAB's Lyapunov solver doesn't see it (a scalar equation), and the moments are NaN; an error in Dynare.jl
    @test occursin("mean of var(a): NaN", matlab("moments_unit_root_one_state"))
    runs_here("moments_unit_root_one_state") &&
        @test occursin("does not support unit roots at higher order", po_error(() -> run("moments_unit_root_one_state")))
    # options of the smoother alone
    for name in ("filter_covariance", "smoothed_state_uncertainty", "smoother_redux")
        @test startswith(matlab(name), "  runs")
        logs, context = Test.collect_test_logs(() -> run(name); min_level = D.Logging.Info)
        @test any(l -> occursin("$name: no effect with order > 1", string(l.message)), logs)
        @test context.results.model_results[1].estimation.posterior_smoother === nothing
    end
    # these run, with the same outputs
    results = Dict{String, Any}()
    for name in ("filtered_vars_sub_draws0", "moments_no_pruning", "irf_unit_root", "posterior_nograph", "posterior_graph", "posterior_mode", "no_mcmc")
        @test startswith(matlab(name), "  runs")
        runs_here(name) || continue
        results[name] = context = run(name)
        @test (D.posterior_irf_results(context) !== nothing) == occursin("PosteriorIRF,", behaviour[name])
        @test (D.posterior_moments_results(context) !== nothing) == occursin("PosteriorTheoreticalMoments", behaviour[name])
    end
    # the graphs of the IRFs: as many as MATLAB's
    @test length(D.posterior_irf_graph_results(results["posterior_graph"])) == count("_Bayesian_IRF_", behaviour["posterior_graph"]) == 3
    @test !occursin("graphs:", behaviour["posterior_nograph"]) && isempty(D.posterior_irf_graph_results(results["posterior_nograph"]))
    @test tested == keys(list)
end

@testset "the command on MATLAB's draws" begin
    # load_mh_file with MATLAB's files (mh_replic = 0), then the posterior analyses with Dynare.jl's own random numbers
    fx = po_fixture("nkm2_pruning")
    folder = mkpath(joinpath(PO_TMP, "nkm2_pruning", "metropolis"))
    for f in readdir(joinpath(PO_DIR, "metropolis_nkm2_pruning"))
        cp(joinpath(PO_DIR, "metropolis_nkm2_pruning", f), joinpath(folder, f))
    end
    options = replace(Dict(cases)["nkm2_pruning"][5], "mh_replic=60" => "mh_replic=0, load_mh_file")
    PP_72 || (options = replace(options, " pruning," => ""))
    context = po_run("nkm2_pruning", "nkm", "-", "-", options * ", nograph", "yg pi inom c")
    ep = context.work.estimated_parameters
    iperm = invperm(D.matlab_parameter_order(ep))
    npar = length(ep)
    chains = context.results.model_results[1].estimation.mh_chains.draws
    @test all(chains[:, :, b] == fx.arrays["chain_$b"][:, iperm] for b in 1:2)
    @test po_gap(ep.posterior_mean, vec(fx.arrays["metropolis_mean"])[iperm]) <= PO_TOL
    # the estimated parameters of the model after the command: the posterior mean (chi, which the steady state of the model sets, keeps the value of the last evaluation in both)
    estimated = [context.symboltable[v].orderintype for v in fx.text["names"]]
    @test po_gap(context.work.params[estimated], vec(fx.arrays["final_params"])[estimated]) <= PO_TOL
    @test po_gap(vec(fx.arrays["final_params"])[estimated], vec(fx.arrays["metropolis_mean"])) <= PO_TOL
    irf, mom = D.posterior_irf_results(context), D.posterior_moments_results(context)
    kept = Set(chains[i, :, b] for i in size(chains, 1) ÷ 2 + 1:size(chains, 1), b in 1:2)
    @test size(irf.irf.mean) == (6, 4, 3) && size(irf.draws) == (25, npar) && all(in(kept), eachrow(irf.draws))
    @test all(isfinite, irf.irf.mean) && !any(iszero, irf.irf.mean)
    @test (mom === nothing) == !PP_72
    if PP_72
        @test all(in(kept), eachrow(mom.draws))
        sample = D.NonlinearSample(zeros(3, 1), D.NonlinearFilterOptions(order = 2))
        again = D.posterior_theoretical_moments(context, mom.draws, sample, context.work.observed_variables; variables = ["yg", "pi", "inom", "c"], ar = 3,
                                                contemporaneous_correlation = true, conf_sig = 0.8, display = false, pruning = true)
        # (the steady state starts from another point: not bit for bit)
        @test po_scaled_gap(again.covariance.mean, mom.covariance.mean) <= PO_TOL && po_gap(again.correlation.deciles, mom.correlation.deciles) <= PO_TOL &&
              po_gap(again.contemporaneous_correlation.median, mom.contemporaneous_correlation.median) <= PO_TOL
        @test mom.variance_decomposition === mom.conditional_variance_decomposition === nothing
    end
end

@testset "posterior_moments.m with NaN and Inf" begin
    rows = [split(l, ',') for l in eachline(joinpath(PO_DIR, "posterior_moments.csv")) if !startswith(l, "#")]
    for k in 1:2:length(rows)
        @test rows[k][1] == "sample" && rows[k+1][1] == "result"
        x, m = po_num.(rows[k][2:end]), po_num.(rows[k+1][2:end])
        r = D.mh_posterior_moments(x[2:end], x[1])
        @test po_gap([r.mean, r.median, r.var, r.hpd_interval..., r.deciles...], m) <= PO_TOL
    end
end
end
finally
    cd(PO_HERE)
end
