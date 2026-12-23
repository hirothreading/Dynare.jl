# Diagnostics behind the README's account of the stock-value gaps at sigz_x0.001, sigs_x0.001 and
# sigi_x0.001 (not a test, not included in runtests.jl). Run from test/:
#     julia --project=.. parity/local_fixes/diagnose_stock_points.jl
# Prints, for each point of fixtures_trap.csv, with Dynare.jl's likelihood bound off (stock 7.2):
# 1. Dynare.jl's per-period trace against stock MATLAB's (stock_trace.csv): periods whose regime
#    differs, the first period whose likelihood contribution is outside 1e-9 max(1, |MATLAB|), the
#    largest gaps in a0, a1 and P1 at a few periods and over the sample;
# 2. cond(F_t), F_t = P1[1:3, 1:3, t] of MATLAB's trace (the observed variables are the first three
#    states, no measurement error);
# 3. Dynare.jl's own move under the perturbations of trap_noise.csv (every parameter times
#    1 + 1e-13 s, MATLAB's signs, rows M_.params then x), next to MATLAB's measured move, and how
#    many periods change regime in each perturbed run.
using Dynare, CSV, Printf, LinearAlgebra
const D = Dynare
const LF = @__DIR__
const NKM = joinpath(LF, "..", "occbin_nkm")

fx = CSV.File(joinpath(LF, "fixtures_trap.csv"); comment = "#", stringtype = String)
value(point, quantity, name = "") =
    only(r.value for r in fx if r.point == point && r.quantity == quantity && coalesce(r.name, "") == name)
tr = CSV.File(joinpath(LF, "stock_trace.csv"); comment = "#", stringtype = String, types = Dict(:value => Float64))
noise = Dict(r.point => r for r in CSV.File(joinpath(LF, "trap_noise.csv"); comment = "#", stringtype = String))
lines = readlines(joinpath(LF, "trap_noise.csv"))
pnames_m = split(match(r"rows M_.params \(([^)]*)\)", lines[1]).captures[1])
xnames_m = split(match(r"then x \(([^)]*)\)", lines[1]).captures[1])
S = hcat([parse.(Int, split(match(r"^# signs of run \d+: (.*)$", l).captures[1])) for l in lines if startswith(l, "# signs")]...)

dir = mktempdir()
for file in ("NKM_common.inc", "nkm_data.csv", "nkm_pkf.mod")
    cp(joinpath(NKM, file), joinpath(dir, file))
end
modfile = joinpath(dir, "nkm_pkf.mod")
write(modfile, replace(read(modfile, String), r"estimation\([^;]*\);" => ""))
context = cd(() -> dynare(modfile, "stoponerror"), dir)
ep = context.work.estimated_parameters
names = D.get_parameter_names(ep)
names == xnames_m || error("estimated parameters: $names, MATLAB $xnames_m")
varobs = context.work.observed_variables
observations = D.get_transposed_data!(context, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data,
                                      varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
pidx = [context.symboltable[String(n)].orderintype for n in pnames_m]
length(pidx) == length(context.work.params) || error("M_.params and context.work.params differ in length")
params0 = copy(context.work.params)
perturb(v, s) = v == 0 ? 1e-13 * s : v * (1 + 1e-13 * s)
np = length(pnames_m)

function matlab_trace(point)
    rows = [r for r in tr if coalesce(r.point, "") == point]
    T = maximum(coalesce(r.period, 0) for r in rows)
    mm = count(r -> r.quantity == "state", tr)
    lik = zeros(T); a0 = zeros(mm, T); a1 = zeros(mm, T); P1 = zeros(mm, mm, T)
    reg = [Bool[] for _ in 1:T]; st = [Int[] for _ in 1:T]
    for r in sort(rows, by = r -> (coalesce(r.period, 0), coalesce(r.col, 0)))
        t = coalesce(r.period, 0)
        t == 0 && continue
        q = r.quantity
        q == "lik" ? (lik[t] = r.value) :
        q == "a0" ? (a0[r.row, t] = r.value) :
        q == "a1" ? (a1[r.row, t] = r.value) :
        q == "P1" ? (P1[r.row, r.col, t] = r.value) :
        q == "regime_1" ? push!(reg[t], r.value == 1) :
        q == "regimestart_1" ? push!(st[t], Int(r.value)) : nothing
    end
    return (lik = lik, a0 = a0, a1 = a1, P1 = P1, reg = reg, st = st, objective = only(r.value for r in rows if r.quantity == "objective"))
end

function evaluate(θ)
    loglik, trace = D.occbin_pkf_loglikelihood(θ, context, observations; trace = true, likelihood_trap = false)
    return -(loglik + D.logpriordensity(θ, ep)), trace
end
nregdiff(trace, m) = count(t -> (trace.regimes[t].regime[1], trace.regimes[t].regimestart[1]) != (m.reg[t], m.st[t]), eachindex(m.lik))

for point in unique([r.point for r in fx])
    θ = [value(point, "param", n) for n in names]
    m = matlab_trace(point)
    nst = size(m.P1, 1)
    context.work.params .= params0
    obj, trace = evaluate(θ)
    size(trace.a0, 1) == nst || error("state vector sizes differ")
    @printf("== %s: Julia %.17g, MATLAB %.17g, gap %.3e (%.2e relative)\n", point, obj, m.objective, obj - m.objective,
            (obj - m.objective) / abs(m.objective))
    # 1. per period
    T = length(m.lik)
    gl = abs.(trace.lik .- m.lik)
    out = findfirst(t -> gl[t] > 1e-9 * max(1, abs(m.lik[t])), 1:T)
    @printf("  periods with a different regime: %d of %d; first period with |lik gap| > 1e-9 max(1, |MATLAB|): %s\n",
            nregdiff(trace, m), T, out === nothing ? "none" : string(out))
    for t in 1:min(T, 5)
        @printf("  t=%d: lik %.6e, gap %.2e; max gap a0 %.1e, a1 %.1e, P1 %.1e (max |P1| %.1e)\n", t, m.lik[t], gl[t],
                maximum(abs, trace.a0[:, t] - m.a0[:, t]), maximum(abs, trace.a1[:, t] - m.a1[:, t]),
                maximum(abs, trace.P1[:, :, t] - m.P1[:, :, t]), maximum(abs, m.P1[:, :, t]))
    end
    @printf("  over the sample: max gap a0 %.1e, a1 %.1e, P1 %.1e (max |P1| %.1e); lik contributions %.1e to %.1e\n",
            maximum(abs, trace.a0 - m.a0), maximum(abs, trace.a1 - m.a1), maximum(abs, trace.P1 - m.P1), maximum(abs, m.P1),
            minimum(abs, m.lik), maximum(abs, m.lik))
    # 2. conditioning of the forecast-error variance (MATLAB's trace)
    c = [cond(m.P1[1:3, 1:3, t]) for t in 1:T]
    @printf("  cond(F_t): min %.2e, median %.2e, max %.2e (t=%d); t=1..5: %s\n", minimum(c), sort(c)[cld(T, 2)],
            maximum(c), argmax(c), join([@sprintf("%.1e", x) for x in c[1:5]], " "))
    # 3. Dynare.jl's own move under MATLAB's perturbations
    deltas = Float64[]; nds = Int[]
    for r in 1:size(S, 2)
        for (k, i) in enumerate(pidx)
            context.work.params[i] = perturb(params0[i], S[k, r])
        end
        objp, tracep = evaluate([perturb(θ[k], S[np+k, r]) for k in eachindex(θ)])
        push!(deltas, objp - obj)
        push!(nds, nregdiff(tracep, m))
    end
    context.work.params .= params0
    n = noise[point]
    @printf("  Julia move %.3e (changes %s); MATLAB move %.3e (changes %s); periods changing regime in Julia's perturbed runs: %s\n",
            maximum(abs, deltas), join([@sprintf("%.3g", d) for d in deltas], " "), n.move,
            join([@sprintf("%.3g", getproperty(n, Symbol("delta$k"))) for k in 1:4], " "), join(nds, " "))
end
