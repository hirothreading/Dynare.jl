# Higher-order stages (diagnostic, see README.md). Usage: julia --project=<work> ho.jl <model dir with dump_<case>> <case: o2|o3>
# Runs Dynare.jl on <case>.mod; then re-solves the higher orders with KOrderPerturbations from
#  (a) Julia's own inputs (as in the run), (b) MATLAB's ys, params and Jacobian + Julia's first order,
#  (c) MATLAB's ys, params, Jacobian and MATLAB's first-order solution of the same run (ghx, ghu),
#  (d) as (c) with the exact (256-bit) first-order solution for MATLAB's Jacobian,
# and compares every field with MATLAB's (dump_<case>).
using Dynare, LinearAlgebra, SparseArrays, Printf
const LRE = Dynare.LRE
readm(f) = begin
    rows = [parse.(Float64, filter(!isempty, split(l, ','))) for l in eachline(f) if !isempty(strip(l))]
    reduce(vcat, permutedims.(rows))
end
readv(f) = vec(readm(f))
relgap(a, b) = maximum(abs.(a .- b) ./ max.(1.0, abs.(b)); init = 0.0)

dir, case = ARGS[1], ARGS[2]
order = parse(Int, case[2:end])
dmp = joinpath(dir, "dump_$case")
tmp = mktempdir()
for f in readdir(dir)
    (endswith(f, ".mod") || endswith(f, ".inc")) && cp(joinpath(dir, f), joinpath(tmp, f))
end
ctx = redirect_stdout(devnull) do
    cd(() -> dynare(joinpath(tmp, "$case.mod"), "stoponerror"), tmp)
end
m = ctx.models[1]; res = ctx.results.model_results[1]; dr0 = res.stoch_simul.dr
n, nx, ns = m.endogenous_nbr, m.exogenous_nbr, m.n_states
ov, S = dr0.order_var, dr0.state_var
p = [findfirst(==(v), m.i_bkwrd_b) for v in S]
P = readv(joinpath(dmp, "params.txt")); ysM = readv(joinpath(dmp, "ys.txt")); g1M = readm(joinpath(dmp, "g1.txt"))
ghxM = readm(joinpath(dmp, "ghx.txt")); ghuM = readm(joinpath(dmp, "ghu.txt"))
fields = order == 2 ? ("ghx", "ghu", "ghxx", "ghxu", "ghuu", "ghs2") :
         ("ghx", "ghu", "ghxx", "ghxu", "ghuu", "ghs2", "ghxxx", "ghxxu", "ghxuu", "ghuuu", "ghxss", "ghuss")
MF = Dict(f => readm(joinpath(dmp, "$f.txt")) for f in fields if isfile(joinpath(dmp, "$f.txt")))
report(lab, dr) = println(rpad(lab, 52), join([@sprintf("%s %.1e", f, relgap(vec(getfield(dr, Symbol(f))), vec(MF[f]))) for f in fields if haskey(MF, f)], "  "))
report("(a) Julia run as is", dr0)

setprecision(BigFloat, 256)
function exact_first_order(g1, gx0)
    A = big.(g1)
    Am, A0, Ap, Au = A[:, 1:n], A[:, n+1:2n], A[:, 2n+1:3n], A[:, 3n+1:3n+nx]
    X = big.(gx0)
    E = zeros(BigFloat, ns, n); for (k, s) in enumerate(S); E[k, s] = 1; end
    for it in 1:40
        R = Ap*X*X[S, :] + A0*X + Am[:, S]
        L = kron(transpose(X[S, :]), Ap) + kron(Matrix{BigFloat}(I, ns, ns), Ap*X*E + A0)
        dX = reshape(-(L \ vec(R)), n, ns)
        X += dX
        maximum(abs, dX) < big(1e-70) && break
    end
    U = -((A0 + Ap*X*E) \ Au)
    return Float64.(X[ov, :]), Float64.(U[ov, :])
end
todecl(gh) = (X = similar(gh); X[ov, :] = gh; X)
ghxE, ghuE = exact_first_order(g1M, todecl(ghxM))
@printf("first order of this MATLAB run vs exact (256-bit, MATLAB's Jacobian): ghx %.2e ghu %.2e; Julia run: ghx %.2e ghu %.2e\n",
        relgap(ghxM, ghxE), relgap(ghuM, ghuE), relgap(dr0.ghx, ghxE), relgap(dr0.ghu, ghuE))

function resolve(gx, gu; with_matlab_inputs = true)
    if with_matlab_inputs
        ctx.work.params .= P
        res.trends.endogenous_steady_state .= ysM
    end
    G1 = res.linearrationalexpectations.g1
    G1[ov, p] .= gx
    G1[ov, ns .+ (1:nx)] .= gu
    G = redirect_stdout(devnull) do
        Dynare.korder_solution(ctx, with_matlab_inputs ? g1M : Matrix(Dynare.get_dynamic_jacobian!(Dynare.DynamicWs(ctx), ctx.work.params, repeat(res.trends.endogenous_steady_state, 3), zeros(nx), res.trends.endogenous_steady_state, m, 2)), order)
    end
    return Dynare.StochSimulDecisionRule(m, G, order, copy(res.trends.endogenous_steady_state))
end
gxJ, guJ = copy(dr0.ghx), copy(dr0.ghu)
report("(b) MATLAB ys/params/Jacobian, Julia first order", resolve(gxJ, guJ))
report("(c) MATLAB ys/params/Jacobian, MATLAB first order", resolve(ghxM, ghuM))
drE = resolve(ghxE, ghuE)
report("(d) MATLAB ys/params/Jacobian, exact first order", drE)
# which MATLAB first order: the propagated effect of the first-order difference
println("(d) vs (c) per field (effect of MATLAB's first-order error): ",
        join([@sprintf("%s %.1e", f, relgap(vec(getfield(drE, Symbol(f))), vec(getfield(resolve(ghxM, ghuM), Symbol(f))))) for f in fields if f ∉ ("ghx", "ghu")], "  "))
# MATLAB fields of other runs, if dumped (o2 vs o3 ghxx etc.)
for c in ("o2", "o3")
    c == case && continue
    d2 = joinpath(dir, "dump_$c")
    isdir(d2) || continue
    println("MATLAB $c vs MATLAB $case: ", join([@sprintf("%s %.1e", f, relgap(vec(readm(joinpath(d2, "$f.txt"))), vec(MF[f]))) for f in fields if haskey(MF, f) && isfile(joinpath(d2, "$f.txt"))], "  "))
end
