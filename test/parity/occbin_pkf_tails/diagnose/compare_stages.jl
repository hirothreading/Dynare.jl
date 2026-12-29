# Where the gap between MATLAB's and Dynare.jl's piecewise Kalman filter comes from, at some draws of ../fixtures.csv: both against the same filter in
# 256-bit arithmetic, with each side's own matrices and regimes. From the test folder:
#   julia --project=.. parity/occbin_pkf_tails/diagnose/compare_stages.jl <folder with stages.mat>
# with JOSEPH and FILTERED as for make_stages.m (the same changes of the formulas in Dynare.jl). Not a test.
using Dynare, LinearAlgebra, Printf
const D = Dynare
const NKM = joinpath(@__DIR__, "..", "..", "occbin_nkm")
setprecision(BigFloat, 256)

# the functions of src/occbin/pkf.jl with one line changed
const SOURCE = read(joinpath(@__DIR__, "..", "..", "..", "..", "src", "occbin", "pkf.jl"), String)
function change(name, pairs...)
    a = first(findfirst("function $name(", SOURCE))
    body = SOURCE[a:last(findnext("\nend\n", SOURCE, a))]
    for (old, new) in pairs
        occursin(old, body) || error("not found: $old")
        body = replace(body, old => new)
    end
    D.eval(Meta.parse(body))
end
get(ENV, "JOSEPH", "") == "1" && change("occbin_kalman_update0!", "slot.P .= P1 .- mul!(w.KP, K, P1)" => "slot.P .= L * P1 * L'")
get(ENV, "FILTERED", "") == "1" &&
    change("occbin_kalman_update_algo_1", "slot.a[i, t] = (out.piecewise[t, j] + m.ys[j]) - m.ys[j]" => "nothing",
           "regimes_ = regimes_[1:3]" => "regimes_ = regimes_[1:3]; slot.a[:, 1] = slot.a1 + w.K[:, w.second.position] * slot.v; " *
                                         "slot.a[:, 2] = out.T[rv, rv, 2] * slot.a[:, 1] + out.C[rv, 2]")

# the filter with the matrices of each period given, in 256-bit arithmetic: the terms of minus the log likelihood
function exact_filter(T, R, C, Q, P, Y)
    big_(x) = BigFloat.(x)
    Q, P, Y = big_(Q), big_(P), big_(Y)
    a = zeros(BigFloat, size(P, 1))
    return map(axes(Y, 2)) do t
        a1 = big_(T[t]) * a + big_(C[t])
        P1 = big_(T[t]) * P * big_(T[t])' + big_(R[t]) * Q * big_(R[t])'
        F, v = P1[1:3, 1:3], Y[:, t] - a1[1:3]
        K = P1[:, 1:3] * inv(F)
        a = a1 + K * v
        P = P1 - K * P1[1:3, :]
        P = (P + P') / 2
        (log(det(F)) + v' * (F \ v) + 3 * log(2 * big(pi))) / 2
    end
end

context, observations = mktempdir() do dir
    foreach(f -> cp(joinpath(NKM, f), joinpath(dir, f)), ("NKM_common.inc", "nkm_data.csv"))
    modfile = joinpath(dir, "nkm_pkf.mod")
    write(modfile, replace(read(joinpath(NKM, "nkm_pkf.mod"), String), r"estimation\([^;]*\);" => ""))
    c = redirect_stdout(() -> cd(() -> dynare(modfile, "stoponerror"), dir), devnull)
    c, D.get_transposed_data!(c, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data, c.work.observed_variables,
                              D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)[:, 36:51]
end
D.set_occbin_likelihood_trap!(context, false)
stages = D.MAT.matread(joinpath(ARGS[1], "stages.mat"))
gap(a, b) = maximum(abs, a .- b) / maximum(abs, b)
for key in sort([k for k in keys(stages) if startswith(k, "draw_")], by = k -> parse(Int, k[6:end]))
    s = stages[key]
    order = [findfirst(==(n), vec(stages["names"])) for n in D.get_parameter_names(context.work.estimated_parameters)]
    loglik, trace = D.occbin_pkf_loglikelihood(vec(s["x"])[order], context, observations; trace = true)
    m = D.OccbinPKFModel(context)
    own = [D.occbin_regime_matrices(m, trace.regimes[t]) for t in 1:16]
    V = Matrix(context.results.model_results[1].linearrationalexpectations.endogenous_variance[m.rv, m.rv])
    V = tril(V) + tril(V, -1)'
    exact_j = exact_filter(first.(own), getindex.(own, 2), last.(own), m.Q, V, Float64.(observations) .- m.ys[m.rv[1:3]])
    T, R, C = ([s["TT"][:, :, t] for t in 1:16], [s["RR"][:, :, t] for t in 1:16], [s["CC"][:, t] for t in 1:16])
    exact_m = exact_filter(T, R, C, s["Q"], V, s["Y"])
    lik = vec(s["lik"])
    @printf("%s: MATLAB %.13g, Dynare.jl - MATLAB %.1e; MATLAB - exact %.1e, Dynare.jl - exact %.1e, exact with Dynare.jl's matrices - with MATLAB's %.1e; %d updates in MATLAB\n",
            key, -sum(lik), loglik + sum(lik), -sum(lik) + sum(exact_m), loglik + sum(exact_j), sum(exact_m) - sum(exact_j), length(s["calls"]))
    for t in 1:16
        @printf("  t %2d regime %-10s terms: gap %8.1e, MATLAB - exact %8.1e, Dynare.jl - exact %8.1e; relative gaps: T %.0e, a1 %.0e, P1 %.0e; cond(F) %.0e, |T| %.0f\n", t,
                join(Int.(trace.regimes[t].regime[1])) * ":" * join(trace.regimes[t].regimestart[1], " "), trace.lik[t] - lik[t], lik[t] - exact_m[t], trace.lik[t] - exact_j[t],
                gap(own[t][1], T[t]), t == 1 ? 0.0 : gap(trace.a1[:, t], s["a1"][:, t]), gap(trace.P1[:, :, t], s["P1"][:, :, t]), cond(s["P1"][1:3, 1:3, t]), opnorm(T[t]))
    end
end
