# Bits of the linear Kalman filters of the likelihood (KalmanFilterTools through filter_loglikelihood!, and directly):
#   OUT=<file> julia -t1 --project=<tree> --startup-file=no benchmark/estimation_speed/check_bits_filter.jl
# For speed work on the filters that must not change any result (CLAUDE.md section 7): run it before and after a change, on
# the same machine and Julia version, and compare the files with cmp. NPOINTS (default 500): size of the SW2007 cloud.
# Each line: the log likelihood in hexadecimal, the first period of the steady-state filter, and FNV-1a digests of the
# per-period terms, of the final mean and of the final variance of the state (the final state only where the
# multivariate filter ran). Models: Smets and Wouters (2007) with complete and missing data, and the fs2000 and trend
# models of test/parity/likelihood_filters, at the points of the fixtures and at seeded clouds. LAGGED=1: the direct calls
# of the filter pass the range of the lagged states (KalmanFilterTools' lagged_states); the file must stay the same.
include(joinpath(@__DIR__, "check_bits_common.jl"))
const LFDIR = joinpath(PAR, "likelihood_filters")
const OUT = open(ENV["OUT"], "w")
const NPOINTS = parse(Int, get(ENV, "NPOINTS", "500"))
const LAGGED = get(ENV, "LAGGED", "0") == "1"
# every NaN as one value: its sign and payload aren't a result (x86 gives another sign with another compiler of the library)
hx(x::Real) = string(isnan(x) ? 0x7ff8000000000000 : reinterpret(UInt64, Float64(x)), base = 16, pad = 16)
function dg(x::AbstractArray)
    h = 0xcbf29ce484222325
    for e in x
        # every NaN as one value: its payload isn't a result
        h = (h ⊻ (isnan(e) ? 0x7ff8000000000000 : reinterpret(UInt64, Float64(e)))) * 0x00000100000001b3
        h ⊻= h >> 29
    end
    return string(h, base = 16, pad = 16)
end
rec(id, xs...) = println(OUT, id, " ", join(xs, " "))
t0 = time()
stage(s) = (println(s, " ", round(time() - t0, digits = 1), " s"); flush(OUT); flush(stdout))

# one evaluation of the likelihood
function evaluate(id, θ, c, Y, s)
    fill!(s.a1, NaN); fill!(s.P1, NaN)      # left as NaN where the multivariate filter doesn't run
    try
        l = D.loglikelihood(θ, c, Y, s)
        rec(id, hx(l), s.steady_state_start[], dg(s.lik), dg(s.a1), dg(s.P1))
    catch e
        e isa InterruptException && rethrow()
        rec(id, "EXC", typeof(e), dg(s.a1), dg(s.P1))
    end
end

# the filter called directly on the state space of the last evaluation: Z as a matrix and as positions, with and without
# kalman_tol, riccati_tol, a presample, a data pattern, and a start after period 1
function direct(id, s, Y)
    ny, nobs = size(Y); ns = size(s.T, 1)
    any(ismissing, Y) || (Y = Matrix{Float64}(Y))
    pat = [findall(!ismissing, view(Y, :, t)) for t in 1:nobs]
    for (zn, Z) in (("matrix", s.Z), ("positions", s.obs_idx_state)), missing_method in (false, true)
        !missing_method && any(ismissing, Y) && continue
        for (kn, kw) in (("plain", (;)), ("tol", (kalman_tol = 1e-10,)), ("ss", (kalman_tol = 1e-10, riccati_tol = 1e-4)), ("ss2", (riccati_tol = 1e-3,))), (st, pre) in ((1, 0), (3, 4))
            # the initial state of the last evaluation (P keeps it with lik_init 1 and 2)
            a = copy(s.a0); P = copy(s.P); ws = D.KalmanLikelihoodWs(ny, ns, size(s.R, 2), nobs)
            fill!(ws.lik, 0.0); r = Ref(0); cl = Ref(false)
            LAGGED && (kw = (; kw..., lagged_states = D.lagged_range(s)))
            args = (Y, Z, s.H, s.T, s.R, s.Q, a, P, st, nobs, pre, ws)
            # without kalman_tol a period without data isn't handled
            missing_method && kn in ("plain", "ss2") && any(isempty, pat) && continue
            tag = "$id direct $zn $(missing_method ? "pattern" : "complete") $kn $st"
            try
                l = missing_method ? D.kalman_likelihood(args..., pat; steady_state_start = r, complex_likelihood = cl, kw...) :
                                     D.kalman_likelihood(args...; steady_state_start = r, complex_likelihood = cl, kw...)
                rec(tag, hx(l), r[], cl[], dg(ws.lik), dg(a), dg(P))
            catch e
                rec(tag, "EXC", typeof(e), dg(a), dg(P))
            end
        end
    end
end

const LO = D.LikelihoodOptions
const VARIANTS = [("default", LO()), ("full", LO(riccati_tol = -1.0)), ("r4", LO(riccati_tol = 1e-4)), ("r3", LO(riccati_tol = 1e-3)), ("r2", LO(riccati_tol = 1e-2)),
                  ("nouni", LO(use_univariate_filters_if_singularity_is_detected = false)), ("ka1", LO(kalman_algo = 1)), ("ka2", LO(kalman_algo = 2)),
                  ("pre4", LO(presample = 4)), ("li2", LO(lik_init = 2)), ("li2r4", LO(lik_init = 2, riccati_tol = 1e-4)),
                  ("li3", LO(lik_init = 3, diffuse_filter = true)), ("li3ka4", LO(lik_init = 3, kalman_algo = 4, diffuse_filter = true)), ("li3pre3", LO(lik_init = 3, kalman_algo = 3, diffuse_filter = true, presample = 3)),
                  ("li4", LO(lik_init = 4)), ("li5", LO(lik_init = 5)), ("ktol", LO(kalman_tol = 1e-3))]
cloud(ep, centres, n, seed; scales = (0.05, 0.3, 1.0)) = (rng = Xoshiro(seed); s = D.declared_prior_stds(ep);
    [clamp.(centres[mod1(k, length(centres))] .+ scales[mod1(k, length(scales))] .* s .* randn(rng, length(s)), ep.lower_bound .+ 1e-6, ep.upper_bound .- 1e-6) for k in 1:n])
function variants(id, c, Y, points; which = VARIANTS)
    s = D.SSWs(c, Y, c.work.observed_variables)
    keep = c.work.likelihood
    for (tag, o) in which
        c.work.likelihood = o
        foreach(((k, θ),) -> evaluate("$id $tag $k", θ, c, Y, s), enumerate(points))
    end
    for tag in ("default", "li2")
        c.work.likelihood = Dict(VARIANTS)[tag]
        for (k, θ) in enumerate(points[1:min(end, 6)])
            evaluate("$id again $tag $k", θ, c, Y, s)
            s.steady_state_start[] == 0 || direct("$id $tag $k", s, Y)
        end
    end
    c.work.likelihood = keep
end

# 1. Smets and Wouters (2007)
m = model("sw2007"); c = m.context; ep = c.work.estimated_parameters
pts = vcat([m.x0, m.mode], cloud(ep, (m.x0, m.mode), NPOINTS, 11))
s = D.SSWs(c, m.obs, m.varobs)
foreach(((k, θ),) -> evaluate("sw2007 cloud $k", θ, c, m.obs, s), enumerate(pts))
stage("sw2007 cloud")
few = pts[1:14]
variants("sw2007", c, m.obs, few)
Yf = Matrix{Union{Missing, Float64}}(m.obs); Yf[1, 5] = missing; Yf[2, 17:18] .= missing            # the switch stays possible
Ym = copy(Yf); Ym[:, 40] .= missing; Ym[3:7, 60:90] .= missing; Ym[4, 1:20] .= missing; Ym[1:6, end - 1] .= missing
foreach(((k, θ),) -> evaluate("sw2007 few-missing cloud $k", θ, c, Yf, s), enumerate(pts[1:min(end, 100)]))
variants("sw2007 few-missing", c, Yf, few)
variants("sw2007 missing", c, Ym, few)
# measurement errors, uncorrelated and correlated (estimated standard deviations don't change them)
Sm = copy(c.work.Sigma_m)
for (tag, ρ) in (("me", 0.0), ("mecorr", 0.3))
    for i in axes(Sm, 1), j in axes(Sm, 2)
        c.work.Sigma_m[i, j] = 0.01 * (i == j ? 1.0 : ρ)
    end
    variants("sw2007 $tag", c, m.obs, few)
    variants("sw2007 $tag missing", c, Ym, few[1:6])
end
c.work.Sigma_m .= Sm
stage("sw2007 variants")

# 2. the models of test/parity/likelihood_filters
function lfsetup(run)
    tmp = mktempdir()
    for f in vcat([joinpath(LFDIR, f) for f in readdir(LFDIR) if endswith(f, ".inc") || endswith(f, ".csv")],
                  [joinpath(PAR, "estimation_options2", "fs2000_common.inc"), joinpath(PAR, "fs2000_likelihood", "fs2000_data.csv"),
                   joinpath(PAR, "sw2007", "sw2007_common.inc"), joinpath(PAR, "sw2007", "usmodel_data.csv")])
        cp(f, joinpath(tmp, basename(f)); force = true)
    end
    src = read(joinpath(LFDIR, run * ".mod"), String)
    est = match(r"estimation\(([^;]*)\);", src)
    write(joinpath(tmp, run * ".mod"), replace(src, est.match => ""))
    opt(k) = (q = match(Regex("\\b$k\\s*=\\s*'?([^,')]+)'?"), est[1]); q === nothing ? nothing : q[1])
    context = redirect_stdout(() -> cd(() -> dynare(run * ".mod", "stoponerror"), tmp), devnull)
    varobs = context.work.observed_variables
    table = D.read_datafile(joinpath(tmp, opt("datafile")), varobs)
    first_obs = opt("first_obs") === nothing ? 1 : parse(Int, opt("first_obs"))
    nobs = opt("nobs") === nothing ? size(table, 1) - first_obs + 1 : parse(Int, opt("nobs"))
    rows = first_obs:(first_obs + nobs - 1)
    data = Matrix(table); names = D.column_labels(table)
    Y = Matrix{Union{Missing, Float64}}(undef, length(varobs), nobs)
    for (i, v) in enumerate(varobs), (k, r) in enumerate(rows)
        x = data[r, findfirst(==(Symbol(v)), names)]
        Y[i, k] = (ismissing(x) || isnan(x)) ? missing : Float64(x)
    end
    context.work.data = D.AxisArrayTable(Matrix(transpose(Y)), D.row_labels(table)[rows], Symbol.(varobs))
    return context, Y
end
# the points of the fixtures (MATLAB's order and names of the parameters)
function fixture_points(run, names)
    out = Vector{Float64}[]
    for f in ("fixtures", "fixtures_riccati", "fixtures_riccati2")
        order = Dict{Int, String}()
        for l in eachline(joinpath(LFDIR, f * "_info.csv"))
            q = split(l, ','; limit = 4)
            length(q) == 4 && q[1] == run && q[2] == "parameter" && (order[parse(Int, q[3])] = q[4])
        end
        isempty(order) && continue
        mn = [order[i] for i in 1:length(order)]
        for l in eachline(joinpath(LFDIR, f * "_values.csv"))
            q = split(l, ',')
            q[1] == run && q[2] == "point" || continue
            x = parse.(Float64, q[4:end])
            push!(out, [x[findfirst(==(n), mn)] for n in names])
        end
    end
    return unique(out)
end
for f in sort(filter(f -> endswith(f, ".mod"), readdir(LFDIR)))
    run = first(splitext(f))
    context, Y = lfsetup(run)
    e = context.work.estimated_parameters
    p = fixture_points(run, D.matlab_parameter_name.(D.get_parameter_names(e)))
    variants(run, context, Y, vcat(p, run == "sw_lf" ? Vector{Float64}[] : cloud(e, (p[1],), 20, 12; scales = (0.05, 0.3))))
    stage(run)
end
rec("END")
close(OUT)
