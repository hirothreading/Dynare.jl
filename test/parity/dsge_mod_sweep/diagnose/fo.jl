# First-order stages (diagnostic, see README.md). Usage: julia --project=<work> fo.jl <model dir with dump_<case>> <case>
using Dynare, LinearAlgebra, SparseArrays, Printf
const LRE = Dynare.LRE

readm(f) = begin
    rows = [parse.(Float64, filter(!isempty, split(l, ','))) for l in eachline(f) if !isempty(strip(l))]
    reduce(vcat, permutedims.(rows))
end
readv(f) = vec(readm(f))
relgap(a, b) = maximum(abs.(a .- b) ./ max.(1.0, abs.(b)))
absgap(a, b) = maximum(abs.(a .- b))

dir, case = ARGS[1], ARGS[2]
dmp = joinpath(dir, "dump_$case")
tmp = mktempdir()
for f in readdir(dir)
    (endswith(f, ".mod") || endswith(f, ".inc")) && cp(joinpath(dir, f), joinpath(tmp, f))
end
ctx = redirect_stdout(devnull) do
    cd(() -> dynare(joinpath(tmp, "$case.mod"), "stoponerror"), tmp)
end
m = ctx.models[1]
res = ctx.results.model_results[1]
dr = res.stoch_simul.dr
n, nx = m.endogenous_nbr, m.exogenous_nbr
params = ctx.work.params
ysJ = res.trends.endogenous_steady_state
P = readv(joinpath(dmp, "params.txt")); ysM = readv(joinpath(dmp, "ys.txt"))
g1M = readm(joinpath(dmp, "g1.txt")); ghxM = readm(joinpath(dmp, "ghx.txt")); ghuM = readm(joinpath(dmp, "ghu.txt"))
@printf("params: max |J-M| %.3e (bitwise equal: %s)\n", absgap(params, P), params == P)
@printf("ys: max rel |J-M| %.3e; bitwise equal entries %d/%d\n", relgap(ysJ, ysM), count(ysJ .== ysM), n)
for i in 1:n
    ysJ[i] != ysM[i] && @printf("   ys[%d] J %.17g M %.17g rel %.2e\n", i, ysJ[i], ysM[i], abs(ysJ[i]-ysM[i])/max(1,abs(ysM[i])))
end
@printf("ghx (Dynare.jl run): rel gap %.3e   ghu %.3e\n", relgap(dr.ghx, ghxM), relgap(dr.ghu, ghuM))

ws = Dynare.DynamicWs(ctx, order = 1)
x = zeros(nx)
jac(ys) = Matrix(copy(Dynare.get_dynamic_jacobian!(ws, params, repeat(ys, 3), x, ys, m, 2)))
g1J = jac(ysJ); g1JatM = jac(ysM)
@printf("g1 at own ys: max |J-M| %.3e, max rel %.3e; at MATLAB ys: max |J-M| %.3e rel %.3e\n",
        absgap(g1J, g1M), relgap(g1J, g1M), absgap(g1JatM, g1M), relgap(g1JatM, g1M))

function solve(J)
    cj = zeros(n, count(>(0), m.lead_lag_incidence) + nx)
    Dynare.set_compressed_jacobian!(cj, J, ctx)
    lre_ws = LRE.LinearRationalExpectationsWs("GS", m.ids)
    r = LRE.LinearRationalExpectationsResults(n, nx, m.n_states)
    opt = LRE.LinearRationalExpectationsOptions(generalized_schur = LRE.GeneralizedSchurOptions(criterium = 1 + 1e-6))
    LRE.first_order_solver!(r, cj, opt, lre_ws)
    G = r.g1
    p = [findfirst(==(v), m.i_bkwrd_b) for v in dr.state_var]
    return G[dr.order_var, p], G[dr.order_var, m.n_states .+ (1:nx)], r
end
for (lab, J) in (("Julia g1 at Julia ys", g1J), ("Julia g1 at MATLAB ys", g1JatM), ("MATLAB g1", g1M))
    gx, gu, _ = solve(J)
    @printf("%-24s -> ghx rel gap %.3e (abs %.3e)  ghu rel %.3e\n", lab, relgap(gx, ghxM), absgap(gx, ghxM), relgap(gu, ghuM))
end
gx, gu, _ = solve(g1M)
i = argmax(abs.(gx .- ghxM) ./ max.(1, abs.(ghxM)))
@printf("largest ghx entry gap (MATLAB g1): %s J %.17g M %.17g\n", string(Tuple(i)), gx[i], ghxM[i])

# ---------------- extended precision: exact solution for MATLAB's g1 (taken as exact input) ----------------
setprecision(BigFloat, 256)
S = dr.state_var; ov = dr.order_var; ns = length(S)
todecl(gh) = (X = similar(gh); X[ov, :] = gh; X)
function exact_first_order(g1::Matrix{Float64}, gx0::Matrix{Float64})
    A = big.(g1)
    Am, A0, Ap, Au = A[:, 1:n], A[:, n+1:2n], A[:, 2n+1:3n], A[:, 3n+1:3n+nx]
    X = big.(gx0)
    E = zeros(BigFloat, ns, n); for (k, s) in enumerate(S); E[k, s] = 1; end
    resid(X) = Ap*X*X[S, :] + A0*X + Am[:, S]
    for it in 1:30
        R = resid(X)
        L = kron(transpose(X[S, :]), Ap) + kron(Matrix{BigFloat}(I, ns, ns), Ap*X*E + A0)
        dX = reshape(-(L \ vec(R)), n, ns)
        X += dX
        maximum(abs, dX) < big(1e-70) && break
    end
    U = -((A0 + Ap*X*E) \ Au)
    return X, U, resid
end
gxJ, guJ, _ = solve(g1M)
Xe, Ue, resid = exact_first_order(g1M, todecl(ghxM))
ghxE = Float64.(Xe[ov, :]); ghuE = Float64.(Ue[ov, :])
@printf("exact (256-bit) solution for MATLAB's g1: MATLAB ghx rel err %.3e, Julia ghx rel err %.3e; MATLAB ghu %.3e, Julia ghu %.3e\n",
        relgap(ghxM, ghxE), relgap(gxJ, ghxE), relgap(ghuM, ghuE), relgap(guJ, ghuE))
@printf("residual (256-bit) of the first-order equation, max abs: MATLAB %.3e, Julia %.3e, exact rounded to Float64 %.3e\n",
        Float64(maximum(abs, resid(big.(todecl(ghxM))))), Float64(maximum(abs, resid(big.(todecl(gxJ))))),
        Float64(maximum(abs, resid(big.(todecl(ghxE))))))
@printf("   entry %s: exact %.17g  MATLAB %.17g  Julia %.17g\n", string(Tuple(i)), ghxE[i], ghxM[i], gxJ[i])
# componentwise forward-error bound: perturbations |dA| <= eps |A| of the Jacobian, first order in eps
let A = g1M, X = todecl(ghxE)
    Am, A0, Ap = A[:, 1:n], A[:, n+1:2n], A[:, 2n+1:3n]
    E = zeros(ns, n); for (k, s) in enumerate(S); E[k, s] = 1; end
    L = kron(transpose(X[S, :]), Ap) + kron(Matrix(1.0I, ns, ns), Ap*X*E + A0)
    w = eps() .* (abs.(Ap)*abs.(X)*abs.(X[S, :]) + abs.(A0)*abs.(X) + abs.(Am[:, S]))
    b = reshape(abs.(inv(L))*vec(w), n, ns)[ov, :] ./ max.(1, abs.(ghxE))
    @printf("cond(L) = %.2e; componentwise bound (Jacobian entries perturbed by eps relative): max rel %.2e; at entry %s %.2e\n",
            cond(L), maximum(b), string(Tuple(i)), b[i])
    # normwise: QZ is backward stable for the pencil as a whole: perturbation eps*norm(A) on every entry
    wn = eps() * opnorm(A, 1) .* (ones(n, n)*abs.(X)*abs.(X[S, :]) .+ ones(n, n)*abs.(X) .+ 1)
    bn = reshape(abs.(inv(L))*vec(wn), n, ns)[ov, :] ./ max.(1, abs.(ghxE))
    @printf("normwise-scale bound (every entry perturbed by eps*norm1(g1) = %.2e): max rel %.2e; at entry %s %.2e\n",
            eps()*opnorm(A, 1), maximum(bn), string(Tuple(i)), bn[i])
end

# ---------------- other MATLAB first-order solutions against the exact one ----------------
const FXDIR = joinpath(@__DIR__, "..", "fixtures")
function fixture_field(id, case, field)
    vals = dims = nothing
    for l in eachline(joinpath(FXDIR, "$id.csv"))
        f = split(l, ',')
        length(f) < 4 && continue
        if f[1] == case && f[2] == field
            f[3] == "values" && (vals = parse.(Float64, f[4:end]))
            f[3] == "dims" && (dims = parse.(Int, f[4:end]))
        end
    end
    vals === nothing && return nothing
    return reshape(vals, dims...)
end
id = length(ARGS) >= 3 ? ARGS[3] : ""
if !isempty(id)
    for c in ("o1", "o2", "o3")
        F = fixture_field(id, c, "ghx")
        F === nothing && continue
        @printf("x86_64 fixture %s ghx: rel err vs exact %.3e; vs M4 MATLAB %s %.3e; Julia vs fixture %.3e\n",
                c, relgap(F, ghxE), case, relgap(F, ghxM), relgap(gxJ, F))
        Fu = fixture_field(id, c, "ghu")
        @printf("x86_64 fixture %s ghu: rel err vs exact %.3e\n", c, relgap(Fu, ghuE))
    end
end
for c in ("o2", "o3")
    f = joinpath(dir, "dump_$c", "ghx.txt")
    isfile(f) || continue
    G = readm(f)
    @printf("M4 MATLAB %s ghx: rel err vs exact %.3e (vs M4 %s %.3e); ghu %.3e\n", c, relgap(G, ghxE), case, relgap(G, ghxM),
            relgap(readm(joinpath(dir, "dump_$c", "ghu.txt")), ghuE))
end
# row equilibration by powers of two (exact in floating point; the solution is unchanged in exact arithmetic)
let sc = [2.0^(-round(log2(maximum(abs, g1M[r, :])))) for r in 1:n]
    gxS, guS, _ = solve(sc .* g1M)
    @printf("Julia solver on the row-equilibrated MATLAB g1: ghx rel err vs exact %.3e (vs MATLAB %.3e); ghu %.3e\n",
            relgap(gxS, ghxE), relgap(gxS, ghxM), relgap(guS, ghuE))
end
@printf("row max |g1|: %s\n", join([@sprintf("%.1e", maximum(abs, g1M[r, :])) for r in 1:n], " "))
