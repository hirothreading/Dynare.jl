# Bits of the MCMC, the mode searches and the Hessian (the layers around the estimation objective):
#   OUT=<file> julia -t<n> --project=<tree> --startup-file=no benchmark/estimation_speed/check_bits_search.jl
# For speed work that must not change any result (CLAUDE.md section 7): run it before and after a change, on the same
# machine and Julia version, and compare the files with cmp. The file must also be the same for every number of threads.
# Written by the agent of the speed pass of 2026-12-25 (benchmark/RESULTS.md). Hexadecimal values and
# FNV-1a digests, as benchmark/occbin_nkm/check_bits.jl.
include(joinpath(@__DIR__, "check_bits_common.jl"))
const OUT = open(ENV["OUT"], "w")
# every NaN as one value: its sign and payload aren't a result (x86 gives another sign with another compiler of the library)
hx(x::Real) = string(isnan(x) ? 0x7ff8000000000000 : reinterpret(UInt64, Float64(x)), base = 16, pad = 16)
mutable struct Fnv; h::UInt64; end
add!(f::Fnv, u::UInt64) = (f.h = (f.h ⊻ u) * 0x00000100000001b3; f.h = f.h ⊻ (f.h >> 29); nothing)
add!(f::Fnv, x::Float64) = add!(f, reinterpret(UInt64, x))
add!(f::Fnv, x::Integer) = add!(f, UInt64(Int(x) % UInt64))
add!(f::Fnv, ::Nothing) = add!(f, 0x9 % UInt64)
add!(f::Fnv, x::AbstractString) = foreach(c -> add!(f, Int(c)), x)
add!(f::Fnv, x::AbstractArray) = (foreach(s -> add!(f, s), size(x)); foreach(e -> add!(f, e), x))
add!(f::Fnv, x::Tuple) = foreach(e -> add!(f, e), x)
add!(f::Fnv, x) = foreach(n -> add!(f, getfield(x, n)), fieldnames(typeof(x)))
dg(xs...) = (f = Fnv(0xcbf29ce484222325); foreach(x -> add!(f, x), xs); string(f.h, base = 16, pad = 16))
rec(id, xs...) = println(OUT, id, " ", join(xs, " "))
guard(f, id) = try; Random.seed!(1234); f(); catch e; rec(id, "EXC", typeof(e)); end
row(x) = join(hx.(x), " ")
t0 = time()
stage(s) = (println(s, " ", round(time() - t0, digits = 1), " s"); flush(OUT); flush(stdout))
quiet(f) = redirect_stdout(f, devnull)

function chains_out(id, ch)
    for b in axes(ch.draws, 3)
        rec("$id chain $b accepted", ch.accepted[b], hx(ch.jscale), hx(ch.initial_logpost[b]), row(ch.initial[b, :]))
        for i in axes(ch.draws, 1)
            rec("$id chain $b draw $i", hx(ch.logpost[i, b]), row(ch.draws[i, :, b]))
        end
    end
end
function stats_out(id, ch, o)
    for f in (0.5, 0.0), conf in (0.9, 0.5)
        oo = D.MHOptions(replic = o.replic, nblck = o.nblck, jscale = o.jscale, drop = f, conf_sig = conf)
        s = Base.CoreLogging.with_logger(() -> D.mh_posterior_statistics(ch, oo), Base.CoreLogging.NullLogger())
        for n in fieldnames(typeof(s))
            rec("$id statistics drop=$f conf=$conf $n", row(vec(collect(getfield(s, n)))))
        end
        mu, sig, mode, k = D.mh_covariance_matrix(ch, oo)
        rec("$id covariance drop=$f", row(mu), dg(sig), row(mode), hx(k))
    end
    # several files per chain
    oo = D.MHOptions(replic = o.replic, nblck = o.nblck, drop = 0.3, max_number_of_bytes = 40.0 * 8 * (size(ch.draws, 2) + 2))
    rec("$id covariance files", dg(D.mh_covariance_matrix(ch, oo)))
    guard(() -> rec("$id density files", hx(D.mh_marginal_density(ch, oo))), "$id density files")
end
searchout(id, res) = foreach(n -> rec("$id result $n", getfield(res, n) isa AbstractArray ? row(vec(collect(getfield(res, n)))) :
                                      getfield(res, n) isa Float64 ? hx(getfield(res, n)) : getfield(res, n)), fieldnames(typeof(res)))
traceout(id, log) = foreach(((k, (x, o)),) -> rec("$id eval $k", row(x), o isa Tuple ? "$(hx(o[1])) $(o[2]) $(hx(o[3])) $(length(o[4])) $(dg(o[4]))" : hx(o)), enumerate(log))

for name in MODELS
    m = model(name); c, obs, v = m.context, m.obs, m.varobs
    ep = c.work.estimated_parameters
    perm = D.matlab_parameter_order(ep); iperm = invperm(perm)
    n = length(perm)
    start = D.mode_search_steady_state_start(c)
    P2 = D.declared_prior_stds(ep)
    prvar = D.mcmc_jumping_covariance(nothing, ep, "prior_variance")
    bounds = hcat(D.mode_search_bounds(c)...)[perm, :]
    f = D.newrat_objective(c, obs, v; steady_state_start = start)
    fm = x -> f(x[iperm])

    # 1. the objectives as functions of the point: feasible points after points that fail, in two orders, on two contexts,
    # after another data set, other options of the likelihood and a smoother
    rng = Xoshiro(11)
    pts = Vector{Float64}[m.x0, m.mode]
    for k in 1:60
        θ = (isodd(k) ? m.mode : m.x0) .+ (0.05, 0.3, 1.0, 2.0)[mod1(k, 4)] .* P2 .* randn(rng, n)
        k % 5 == 0 || (θ = clamp.(θ, ep.lower_bound .+ 1e-6, ep.upper_bound .- 1e-6))
        push!(pts, θ)
    end
    # points spread over the bounds (Blanchard-Kahn failures)
    for k in 1:20
        lo = max.(ep.lower_bound, m.mode .- 3 .* P2); hi = min.(ep.upper_bound, m.mode .+ 3 .* P2)
        push!(pts, lo .+ (hi .- lo) .* rand(rng, n))
    end
    # with a fixed random stream at each point (the inversion filter's csolve may draw)
    onep(g, θ) = try; Random.seed!(99); o = g(θ); o isa Tuple ? "$(hx(o[1])) $(o[2]) $(hx(o[3])) $(length(o[4])) $(dg(o[4]))" : hx(o); catch e; "EXC $(typeof(e))"; end
    logp = let p = D.DSGELogPosteriorDensity(c, obs, v); D.mh_log_posterior(p, c, start, iperm); end
    hobj = D.bounded_minus_log_posterior(c, obs, v, start)
    c2 = deepcopy(c)
    f2 = D.newrat_objective(c2, obs, v; steady_state_start = start)
    logp2 = D.mh_log_posterior(D.DSGELogPosteriorDensity(c2, obs, v), c2, start, iperm)
    for k in eachindex(pts)
        rec("$name point $k", onep(f, pts[k]), onep(x -> logp(x[perm]), pts[k]), onep(hobj, pts[k]))
    end
    for k in reverse(eachindex(pts))
        rec("$name copy point $k", onep(f2, pts[k]), onep(x -> logp2(x[perm]), pts[k]))
    end
    Y2 = copy(obs)[:, 1:80]; Y2 .*= 1.01
    Y3 = Matrix{Union{Missing, Float64}}(obs); Y3[1, 5] = missing; Y3[2, 17:18] .= missing
    default = c.work.likelihood
    for (tag, Y, lo) in (("data2", Y2, default), ("presample4", obs, D.LikelihoodOptions(presample = 4)),
                         ("lik2", obs, D.LikelihoodOptions(lik_init = 2)), ("uni", obs, D.LikelihoodOptions(kalman_algo = 2)),
                         ("lik3", obs, D.LikelihoodOptions(lik_init = 3, diffuse_filter = true)),
                         ("missing", Y3, default), ("back", obs, default))
        name == "sw2007" && tag == "missing" && (Y = Y3)
        startswith(name, "nkm") && tag == "uni" && continue
        c.work.likelihood = lo
        lp = D.mh_log_posterior(D.DSGELogPosteriorDensity(c, Y, v), c, start, iperm)
        g = try; D.newrat_objective(c, Y, v; steady_state_start = start); catch; nothing; end
        for k in 1:14
            rec("$name $tag point $k", onep(x -> lp(x[perm]), pts[k]), g === nothing ? "none" : onep(g, pts[k]))
        end
    end
    c.work.likelihood = default
    if startswith(name, "nkm")
        guard("$name smoother") do
            D.set_estimated_parameters!(c, copy(m.mode))
            s, o = D.occbin_dsge_smoother(c, obs, v)
            rec("$name smoother", o.error_flag, dg(s.smoothed_variables), dg(s.smoothed_shocks))
        end
    end
    for k in 1:14
        rec("$name after point $k", onep(f, pts[k]), onep(x -> logp(x[perm]), pts[k]))
    end
    stage("$name points")

    # 2. the sampler: the estimation command's (with its files), the serial one with a trace, a proposal that often fails, the tuning
    js = startswith(name, "nkm") ? 0.05 : 0.3
    startswith(name, "nkm") || (prvar = sw_covariance(ep))
    o = D.MHOptions(replic = 300, jscale = js)
    tmp = mktempdir()
    st = D.MHStorage(tmp, "bits")
    ck = deepcopy(c); ck.results.model_results[1].trends.endogenous_steady_state = copy(start)
    Random.seed!(1234)
    quiet(() -> D.posterior_sampler!(ck, obs, v, m.mode, prvar; options = o, rng = D.MHDefaultRandom(Xoshiro(5)), storage = st, display = false))
    r = ck.results.model_results[1].estimation
    chains_out("$name sampler", r.mh_chains)
    stats_out("$name sampler", r.mh_chains, o)
    for b in 1:2
        s = D.deserialize(D.mh_chain_file(st, b))
        rec("$name file $b", s.accepted, dg(s.draws), dg(s.logpost), dg(s.rng.rng))
    end
    quiet(() -> D.posterior_sampler!(ck, obs, v, m.mode, prvar; options = D.MHOptions(replic = 40, jscale = js), rng = D.MHDefaultRandom(Xoshiro(6)),
                                     storage = st, load = true, display = false))
    rec("$name load", dg(ck.results.model_results[1].estimation.mh_chains))
    s = D.mh_setup(c, obs, v)
    for (tag, sc) in (("usual", js), ("wide", 20js))
        tr = Any[]
        Random.seed!(1234)
        ch = D.rwmh_sampler(s.logpost, m.mode[perm], prvar[perm, perm], s.lb, s.ub; proposal_bounds = s.proposal_bounds,
                            options = D.MHOptions(replic = 200, nblck = 1, jscale = sc), rng = D.MHDefaultRandom(Xoshiro(7)), trace = tr)
        chains_out("$name $tag", ch)
        foreach(((k, (lp, u)),) -> rec("$name $tag trace $k", hx(lp), hx(u)), enumerate(tr))
    end
    steps = Any[]
    Random.seed!(1234)
    sc = D.calibrate_mh_scale_parameter(s.logpost, prvar[perm, perm], m.mode[perm], s.lb, s.ub,
                                        D.MHTuneOptions(maxiter = 200, stepsize = 20, guess = js), D.MHDefaultRandom(Xoshiro(8)); steps = steps)
    rec("$name tune", hx(sc), dg(steps))
    stage("$name mcmc")

    # 3. the searches and the Hessian, serial and with 4 tasks: the same evaluations and results
    function search(id, run, serial_f, make_workers; workers_only = false)
        log = Any[]
        tracer(g) = x -> (o = g(x); push!(log, (copy(x), o)); o)
        res = run(tracer(serial_f), nothing)
        res isa AbstractArray ? rec("$id result", row(vec(res))) : searchout(id, res)
        traceout(id, log)
        plog = Any[]
        ptracer(g) = x -> (o = g(x); push!(plog, (copy(x), o)); o)
        rp = run(ptracer(serial_f), D.FDWorkers(make_workers().objectives; record = (x, o) -> push!(plog, (copy(x), o))))
        same = isequal(log, plog) && (res isa AbstractArray ? isequal(res, rp) : all(isequal(getfield(res, q), getfield(rp, q)) for q in fieldnames(typeof(res))))
        rec("$id parallel", same ? "same" : "DIFFERS")
    end
    sw, hw = D.mode_search_workers(c, obs, v, fm, iperm, 4; start = start)
    near = copy(m.x0); near[1] = ep.lower_bound[1] > -Inf ? ep.lower_bound[1] + 2e-6 * max(1, abs(ep.lower_bound[1])) : near[1]
    near[2] = isfinite(ep.upper_bound[2]) ? ep.upper_bound[2] : near[2]
    for (tag, x, it) in (("start", m.x0, m.maxiter), ("mode", m.mode, 1), ("near", near, 1))
        guard("$name newrat $tag") do
            search("$name newrat $tag", (g, w) -> D.newrat(g, x[perm], bounds, D.NewratOptions(maxiter = it); workers = w), fm, () -> sw)
        end
    end
    guard("$name csminwel") do
        search("$name csminwel", (g, w) -> D.csminwel1(g, m.x0[perm], D.CsminwelOptions(nit = 4); workers = w), fm, () -> sw)
    end
    for (tag, x) in (("mode", m.mode), ("x0", m.x0))
        guard("$name hessian $tag") do
            search("$name hessian $tag", (g, w) -> D.dynare_hessian(g, x; workers = w), hobj, () -> hw)
        end
    end
    stage("$name searches")
end
rec("END")
close(OUT)
