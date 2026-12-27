# Bits of the OccBin objectives, for speed work that must not change any result (CLAUDE.md section 7):
#   julia -t1 --project=<tree> --startup-file=no benchmark/occbin_nkm/check_bits.jl <tree>/test/parity <out file>
# Run it on the code before and after a change, on the same machine and Julia version, and compare the two files
# with cmp: they must be identical. Written by the agent of the speed pass of 2026-12-25 (benchmark/RESULTS.md).
# One line per evaluation: id, then Float64 values in hexadecimal; arrays (per-period terms, states, shocks,
# regimes, solver output) as a 64-bit FNV-1a digest over the bits of every element (sizes included).
using Dynare, CSV, LinearAlgebra, Random
BLAS.set_num_threads(1)
const D = Dynare
const PAR = ARGS[1]
const OUT = open(ARGS[2], "w")
# every NaN as one value: its sign and payload aren't a result (x86 gives another sign with another compiler of the library)
hx(x::Float64) = string(isnan(x) ? 0x7ff8000000000000 : reinterpret(UInt64, x), base = 16, pad = 16)
hx(x::Real) = hx(Float64(x))
mutable struct Fnv; h::UInt64; end
add!(f::Fnv, u::UInt64) = (f.h = (f.h ⊻ u) * 0x00000100000001b3; f.h = f.h ⊻ (f.h >> 29); nothing)
add!(f::Fnv, x::Float64) = add!(f, reinterpret(UInt64, x))
add!(f::Fnv, x::Integer) = add!(f, UInt64(Int(x) % UInt64))
add!(f::Fnv, x::Nothing) = add!(f, 0x9)
add!(f::Fnv, x::Missing) = add!(f, 0x8)
add!(f::Fnv, x::AbstractString) = foreach(c -> add!(f, Int(c)), x)
add!(f::Fnv, x::D.OccbinRegime) = (add!(f, x.regime); add!(f, x.regimestart))
add!(f::Fnv, x::AbstractArray) = (foreach(s -> add!(f, s), size(x)); foreach(e -> add!(f, e), x))
add!(f::Fnv, x) = foreach(n -> add!(f, getfield(x, n)), fieldnames(typeof(x)))
dg(xs...) = (f = Fnv(0xcbf29ce484222325); foreach(x -> add!(f, x), xs); string(f.h, base = 16, pad = 16))
rec(id, xs...) = println(OUT, id, " ", join(xs, " "))
guard(f, id) = try; Random.seed!(1234); f(); catch e; rec(id, "EXC", typeof(e)); end

fx(path; kw...) = CSV.File(joinpath(PAR, path); comment = "#", stringtype = String, kw...)
const VT = (types = Dict(:value => Float64),)
function setup(inputs, mod; text = nothing, data = nothing, strip_est = true)
    tmp = mktempdir()
    foreach(f -> cp(joinpath(PAR, f), joinpath(tmp, basename(f))), inputs)
    modfile = joinpath(tmp, basename(mod))
    s = text === nothing ? read(joinpath(PAR, mod), String) : text
    write(modfile, strip_est ? replace(s, r"estimation\([^;]*\);" => "") : s)
    context = redirect_stdout(() -> cd(() -> dynare(modfile, "stoponerror"), tmp), devnull)
    data === nothing && return context
    return context, getdata(context, data)
end
getdata(context, data) = D.get_transposed_data!(context, joinpath(PAR, data), D.EstimationOptions().data, context.work.observed_variables,
                                                D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)

# every output of the two likelihoods, of the direct call of time_julia.jl and of newrat's objective
function point(id, context, obs, θ, filter; full = true)
    ep = context.work.estimated_parameters
    ll = filter == "pkf" ? D.occbin_pkf_loglikelihood : D.occbin_ivf_loglikelihood
    guard(id * " value") do
        rec(id * " value", hx(-(ll(θ, context, obs) + D.logpriordensity(θ, ep))))
    end
    full || return
    guard(id * " trace") do
        l, t = ll(θ, context, obs; trace = true)
        if filter == "pkf"
            t === nothing ? rec(id * " trace", hx(l), "nothing") :
                haskey(t, :a0) ? rec(id * " trace", hx(l), dg(t.lik), dg(t.regimes), dg(t.a0), dg(t.a1), dg(t.P1), dg(t.rv)) :
                rec(id * " trace", hx(l), dg(t.lik))
        else
            rec(id * " trace", hx(l), t.error_code, hx(t.penalty), dg(t.shocks), dg(t.regimes), dg(t.states))
        end
    end
    guard(id * " newrat") do
        f, i1, i4, lik = D.newrat_objective(context, obs, context.work.observed_variables)(θ)
        rec(id * " newrat", hx(f), i1, hx(i4), length(lik), dg(lik))
    end
end
draws_of(f) = sort(unique(r.point for r in f if startswith(coalesce(r.point, ""), "draw_")), by = p -> parse(Int, p[6:end]))
θof(f, pt, names) = [only(r.value for r in f if coalesce(r.point, "") == pt && r.quantity == "param" && coalesce(r.name, "") == n) for n in names]

common = ["occbin_nkm/NKM_common.inc", "occbin_nkm/nkm_data.csv"]
nm = fx("occbin_nkm/fixtures.csv")
scan = fx("occbin_nkm/pkf_branch_scan.csv")
named = ("prior_mean", "mode_file_point")
const NAMES = Ref(String[])
t0 = time()
stage(s) = (println(s, " ", round(time() - t0, digits = 1), " s"); flush(OUT))

# 1. PKF and IVF, named points and the 200 prior draws; then 30 draws in reverse order (the value depends on the point alone)
ctx = Dict()
for filter in ("pkf", "ivf")
    context, obs = setup(common, "occbin_nkm/nkm_$filter.mod"; data = "occbin_nkm/nkm_data.csv")
    ctx[filter] = (context, obs)
    names = NAMES[] = D.get_parameter_names(context.work.estimated_parameters)
    for p in named
        point("$filter $p", context, obs, θof(nm, p, names), filter)
    end
    if filter == "ivf"
        fi = fx("occbin_ivf/fixtures.csv"; VT...)
        for p in ("matlab_newrat_end", "julia_newrat_end")
            point("ivf $p", context, obs, θof(fi, p, names), "ivf")
        end
    end
    θs = [[Float64(getproperty(r, Symbol(n))) for n in names] for r in scan]
    for (k, θ) in enumerate(θs)
        point("$filter draw_$k", context, obs, θ, filter)
    end
    for k in 30:-1:1
        point("$filter reversed draw_$k", context, obs, θs[k], filter; full = false)
    end
    stage(filter)
end
# 2. missing observations (IVF), measurement errors, estimated measurement error, missing observations (PKF)
let (context, _) = ctx["ivf"]
    obs = getdata(context, "occbin_ivf/nkm_data_missing_ivf.csv")
    f = fx("occbin_ivf/fixtures_missing.csv"; VT...)
    for p in [collect(named); draws_of(f)]
        point("ivf_missing $p", context, obs, θof(f, p, NAMES[]), "ivf")
    end
end
let (context, obs) = setup(common, "occbin_pkf_me/nkm_pkf_me.mod"; data = "occbin_nkm/nkm_data.csv")
    f = fx("occbin_pkf_me/fixtures.csv"; VT...)
    for p in [collect(named); draws_of(f)]
        point("pkf_me $p", context, obs, θof(f, p, NAMES[]), "pkf")
    end
end
let (context, obs) = setup(["occbin_nkm/nkm_data.csv", "occbin_pkf_me/NKM_common_me_est.inc"], "occbin_pkf_me/nkm_pkf_me_est.mod"; data = "occbin_nkm/nkm_data.csv")
    f = fx("occbin_pkf_me/fixtures_estimated.csv"; VT...)
    iperm = invperm(D.matlab_parameter_order(context.work.estimated_parameters))
    for p in unique(r.point for r in f if r.quantity == "param")
        x = [r.value for r in sort([r for r in f if r.point == p && r.quantity == "param"], by = r -> r.index)]
        point("pkf_me_est $p", context, obs, x[iperm], "pkf")
    end
end
let (context, obs) = setup(["occbin_nkm/NKM_common.inc", "occbin_pkf_missing/nkm_data_missing.csv"], "occbin_pkf_missing/nkm_pkf_missing.mod"; data = "occbin_pkf_missing/nkm_data_missing.csv")
    f = fx("occbin_pkf_missing/fixtures.csv"; VT...)
    for p in [collect(named); draws_of(f)]
        point("pkf_missing $p", context, obs, θof(f, p, NAMES[]), "pkf")
    end
end
stage("missing, measurement errors")
# 3. the options of the filter, NKM and the model with a unit root
settings = ["lik2" => (0, 2, false, 0), "lik3" => (0, 3, false, 0), "lik4" => (0, 4, false, 0), "lik5" => (0, 5, false, 0),
            "algo1" => (1, 1, false, 0), "presample4" => (0, 1, false, 4), "presample50" => (0, 1, false, 50),
            "lik2_presample4" => (1, 2, false, 4), "algo3_presample4" => (3, 1, false, 4), "presample2_lik3" => (0, 3, false, 2)]
θ_opt = [[θof(nm, p, NAMES[]) for p in named]; [[Float64(getproperty(r, Symbol(n))) for n in NAMES[]] for r in first(collect(scan), 25)]]
function options_run(id, context, obs, filter, npoints)
    default = context.work.likelihood
    for (s, (ka, li, df, pre)) in settings
        guard("$id $s options") do
            context.work.likelihood = D.check_likelihood_options(D.LikelihoodOptions(kalman_algo = ka, lik_init = li, diffuse_filter = df, presample = pre))
            for (k, θ) in enumerate(θ_opt[1:npoints])
                point("$id $s p$k", context, obs, θ, filter)
            end
        end
    end
    context.work.likelihood = default
end
for filter in ("pkf", "ivf")
    context, obs = ctx[filter]
    options_run("$filter opt", context, getdata(context, "occbin_nkm/nkm_data.csv"), filter, 27)
    options_run("$filter opt missing", context, getdata(context, "occbin_ivf/nkm_data_missing_ivf.csv"), filter, 8)
end
osetup = Dict("pkf" => "likelihood_piecewise_kalman_filter", "ivf" => "likelihood_inversion_filter")
me = "shocks;\nvar pi; stderr 0.001;\nvar ylev; stderr 0.002;\nend;\n"
for (model, extra, filters, datas) in (("rw", "", ("pkf", "ivf"), ("full", "late", "start")), ("rwgap", "", ("pkf",), ("gap",)), ("rwme", me, ("pkf",), ("full", "start"))), filter in filters
    context = setup(["occbin_filter_options/nkm_rw.inc"], "$(model)_$filter.mod"; text = "@#include \"nkm_rw.inc\"\n$(extra)occbin_setup($(osetup[filter]));\n")
    D.set_occbin_likelihood_trap!(context, false)
    for d in datas
        options_run("$model $filter $d", context, getdata(context, "occbin_filter_options/occopt_rw_$d.csv"), filter, 6)
    end
end
stage("filter options")
# 4. the solvers: the declared simulations, then one- and two-constraint calls with every option on random shocks
solrec(id, s) = rec(id, s.error_flag, dg(s.piecewise), dg(s.linear), dg(s.regime_history), dg(s.T), dg(s.R), dg(s.C))
for model in ("nkm_solver", "rbc_occbin", "rbc_occbin_swapped")
    context = setup(["occbin_solver/NKM_common.inc"], "occbin_solver/$model.mod"; strip_est = false)
    simul = context.results.model_results[1].occbin.simul
    solrec("solver $model", simul.solution)
    s = context.work.occbin
    DM = D.OccbinDM(context, s.constraints)
    ys = context.results.model_results[1].trends.endogenous_steady_state
    nx = context.models[1].exogenous_nbr
    solve = length(s.constraints) == 1 ? D.occbin_solve_one_constraint : D.occbin_solve_two_constraints
    rng = MersenneTwister(7)
    scale = model == "nkm_solver" ? 0.012 : 0.03
    for k in 1:150
        opts = deepcopy(s.simul)
        opts.exo_pos = collect(1:nx)
        ns = rand(rng, 1:12)
        opts.SHOCKS = scale .* randn(rng, ns, nx)
        rand(rng) < 0.5 && (opts.SHOCKS[rand(rng, 1:ns):end, :] .= 0)
        opts.endo_init = 0.003 .* randn(rng, length(ys))
        opts.curb_retrench = rand(rng, Bool)
        opts.periodic_solution = rand(rng, Bool)
        opts.periodic_solution_strict = rand(rng, Bool)
        opts.periodic_solution_threshold = rand(rng, 0:3)
        opts.maxit = rand(rng, (1, 3, 30))
        opts.algo_truncation = rand(rng, (1, 40))
        opts.periods = rand(rng, (1, 3, 40, 250))
        opts.check_ahead_periods = rand(rng, (5, 30, 200))
        opts.max_check_ahead_periods = rand(rng, (Inf, Inf, 200.0, 40.0))
        opts.piecewise_only = rand(rng, Bool)
        nc = length(s.constraints)
        opts.init_binding_indicator = rand(rng) < 0.3 ? rand(rng, Bool, rand(rng, 1:8), nc) : Matrix{Bool}(undef, 0, 0)
        if nc == 1 && rand(rng) < 0.4
            opts.init_regime = [rand(rng, Bool) ? D.OccbinRegime([[false, true, false]], [[1, 1 + i, 3 + i + rand(rng, 0:20)]]) :
                                D.OccbinRegime([[true, false]], [[1, 2 + rand(rng, 0:30)]]) for i in 1:rand(rng, 1:4)]
        end
        before = dg(opts)
        guard("solver $model random_$k") do
            r1 = solve(DM, s.difference, context.work.params, ys, opts)
            solrec("solver $model random_$k", r1)
            d1 = dg(r1)
            # a second call with the same DM must not touch the first result, nor any call the options
            solve(DM, s.difference, context.work.params, ys, s.simul)
            dg(r1) == d1 || rec("solver $model random_$k", "ALIASED")
            dg(opts) == before || rec("solver $model random_$k", "OPTIONS CHANGED")
        end
    end
end
stage("solvers")
# 5. the smoothers, which share the solver and the engine
let (context, _) = ctx["pkf"]
    obs = getdata(context, "occbin_nkm/nkm_data.csv")
    for (k, θ) in enumerate(θ_opt[1:12]), redux in (false, true), curb in (false, true)
        id = "smoother p$k redux=$redux curb=$curb"
        guard(id) do
            D.set_estimated_parameters!(context, copy(θ))
            s, o = D.occbin_dsge_smoother(context, obs, context.work.observed_variables; filter_step_ahead = [1, 4], state_uncertainty = true,
                                          redux = redux, options = D.OccbinSmootherOptions(curb_retrench = curb))
            rec(id, o.error_flag, o.warning_flag, dg(o.regime_history), dg(o.regime_history_iter), s === nothing ? "none" :
                join((dg(s.smoothed_variables), dg(s.updated_variables), dg(s.filtered_variables), dg(s.smoothed_shocks),
                      dg(s.filtered_variables_k_step_ahead), dg(s.state_uncertainty)), " "))
        end
    end
end
stage("smoothers")
close(OUT)
