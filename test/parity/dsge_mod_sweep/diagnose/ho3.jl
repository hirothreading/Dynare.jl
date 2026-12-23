# Order-3 stage with MATLAB's derivatives (diagnostic, see README.md). Usage:
#   julia --project=<checkout> ho3.jl <model dir with dump_o3 incl. g2.txt, g3.txt (g23.m)>
# Compares MATLAB's second and third derivatives of the dynamic model with Dynare.jl's (by index tuple),
# then solves orders 2 and 3 with KOrderPerturbations from MATLAB's first order of the same run with
# (i) Julia's derivatives and (ii) MATLAB's Jacobian, second and third derivatives: is what is left of
# the order-3 gap born in the derivatives or in the order-3 solver?
using Dynare, LinearAlgebra, SparseArrays, Printf
const KOP = Dynare.KOrderPerturbations
readm(f) = begin
    rows = [parse.(Float64, filter(!isempty, split(l, ','))) for l in eachline(f) if !isempty(strip(l))]
    reduce(vcat, permutedims.(rows))
end
readv(f) = vec(readm(f))
relgap(a, b) = maximum(abs.(a .- b) ./ max.(1.0, abs.(b)); init = 0.0)
dir = ARGS[1]; dmp = joinpath(dir, "dump_o3")
tmp = mktempdir()
for f in readdir(dir)
    (endswith(f, ".mod") || endswith(f, ".inc")) && cp(joinpath(dir, f), joinpath(tmp, f))
end
ctx = redirect_stdout(devnull) do
    cd(() -> dynare(joinpath(tmp, "o3.mod"), "stoponerror"), tmp)
end
m = ctx.models[1]; res = ctx.results.model_results[1]; dr0 = res.stoch_simul.dr
n, nx, ns = m.endogenous_nbr, m.exogenous_nbr, m.n_states
ov, S = dr0.order_var, dr0.state_var
p = [findfirst(==(v), m.i_bkwrd_b) for v in S]
P = readv(joinpath(dmp, "params.txt")); ysM = readv(joinpath(dmp, "ys.txt")); g1M = readm(joinpath(dmp, "g1.txt"))
ctx.work.params .= P; res.trends.endogenous_steady_state .= ysM
fields = ("ghxx", "ghxu", "ghuu", "ghs2", "ghxxx", "ghxxu", "ghxuu", "ghuuu", "ghxss", "ghuss")
MF = Dict(f => readm(joinpath(dmp, "$f.txt")) for f in fields)
G1 = res.linearrationalexpectations.g1
G1[ov, p] .= readm(joinpath(dmp, "ghx.txt")); G1[ov, ns .+ (1:nx)] .= readm(joinpath(dmp, "ghu.txt"))
FJ = Dynare.korder_model_derivatives(ctx, g1M, 3)
# MATLAB's derivatives in the same layout
k = Dynare.korder_columns(m); nc = length(k)
pos = zeros(Int, 3n + nx); pos[k] .= 1:nc
g2M = readm(joinpath(dmp, "g2.txt")); g3M = readm(joinpath(dmp, "g3.txt"))
F2 = zeros(n, nc * nc)
for r in eachrow(g2M)
    eq, i1, i2, v = Int(r[1]), Int(r[2]), Int(r[3]), r[4]
    p1, p2 = pos[i1], pos[i2]
    F2[eq, (p1 - 1)*nc + p2] = v; F2[eq, (p2 - 1)*nc + p1] = v
end
entries = Dict{Tuple{Int, Int}, Float64}()
for r in eachrow(g3M)
    eq, v = Int(r[1]), r[5]
    q = (pos[Int(r[2])], pos[Int(r[3])], pos[Int(r[4])])
    for (a, b, c) in ((q[1], q[2], q[3]), (q[1], q[3], q[2]), (q[2], q[1], q[3]), (q[2], q[3], q[1]), (q[3], q[1], q[2]), (q[3], q[2], q[1]))
        entries[(eq, ((a - 1)*nc + b - 1)*nc + c)] = v
    end
end
F3 = sparse([e[1] for e in keys(entries)], [e[2] for e in keys(entries)], collect(values(entries)), n, nc^3)
@printf("derivatives Julia vs MATLAB (at MATLAB's ys and params): F2 max rel %.2e (entries differing %d), F3 max rel %.2e (entries differing %d)\n",
        relgap(Matrix(FJ[2]), F2), count(Matrix(FJ[2]) .!= F2), relgap(Matrix(FJ[3]), Matrix(F3)), count(Matrix(FJ[3]) .!= Matrix(F3)))
function solve3(F)
    N = ns + nx + 1
    G = [copy(G1), zeros(n, N^2), zeros(n, N^3)]
    ws = KOP.KOrderWs(n, m.n_fwrd + m.n_both, ns, m.n_current, nx, m.i_fwrd_b, m.i_bkwrd_b, m.i_current, 1:ns, 3)
    moments = [zeros(1), vec(m.Sigma_e)]
    KOP.k_order_solution!(G, Matrix{Float64}[F[1], F[2]], moments, 2, ws)
    KOP.k_order_solution!(G, F, moments, 3, ws)
    return Dynare.StochSimulDecisionRule(m, G, 3, ysM)
end
report(lab, dr) = println(rpad(lab, 46), join([@sprintf("%s %.1e", f, relgap(vec(getfield(dr, Symbol(f))), vec(MF[f]))) for f in fields], "  "))
report("(i) MATLAB first order, Julia derivatives", solve3(FJ))
report("(ii) MATLAB first order, MATLAB derivatives", solve3(AbstractMatrix{Float64}[Matrix(g1M)[:, k], F2, F3]))
