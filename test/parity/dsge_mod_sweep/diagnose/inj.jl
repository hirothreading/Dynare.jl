# Injection test (diagnostic, see README.md) for the order-1 solver: MATLAB's pencil (D, E) and its QZ output (ss, tt, w),
# dumped by replay1.m, fed into the steps of PolynomialMatrixEquations.gs_solver! (what LRE runs).
# Usage: julia --project=<work> inj.jl <model dir with replay_o1>
using LinearAlgebra, Printf, Dynare
const FLI = Dynare.FastLapackInterface
readm(f) = begin
    rows = [parse.(Float64, filter(!isempty, split(l, ','))) for l in eachline(f) if !isempty(strip(l))]
    reduce(vcat, permutedims.(rows))
end
relgap(a, b) = maximum(abs.(a .- b) ./ max.(1.0, abs.(b)); init = 0.0)
d = joinpath(ARGS[1], "replay_o1")
R(f) = readm(joinpath(d, "$f.txt"))
Dm, Em, ss, tt, w, gxM, hxM = R("D"), R("E"), R("ss"), R("tt"), R("w"), R("gx"), R("hx")
nstatic, npred, nboth, nfwrd, ndyn = Int.(vec(R("sizes")))
n1 = npred + nboth; N = size(Dm, 1)
# post-QZ steps of gs_solver! (PolynomialMatrixEquations 0.2.2), on S = E-part, T = D-part, Z = vsr
function postqz(S, T, Z)
    g2 = -(lu(Z[n1+1:N, n1+1:N]') \ Matrix(Z[1:n1, n1+1:N]'))
    tmp1 = lu(T[1:n1, 1:n1])' \ Matrix(Z[1:n1, 1:n1]')
    tmp2 = lu(Z[1:n1, 1:n1])' \ Matrix(S[1:n1, 1:n1]')
    g1 = tmp1' * tmp2'
    return g2, g1
end
# MATLAB: [ss, tt, w] = mjdgges(E, D): ss from E, tt from D, w right Schur vectors
g2, g1 = postqz(ss, tt, w)
@printf("MATLAB ss,tt,w -> Julia post-QZ: gx %.2e  hx %.2e\n", relgap(g2, gxM), relgap(g1, hxM))
# MATLAB's own post-QZ formulas recomputed in Julia (triangular solves) as a control
Z = Matrix(w'); st = 1:n1; ex = n1+1:N
gxc = -(Z[ex, ex] \ Z[ex, st])
hx1 = Matrix((UpperTriangular(tt[st, st])' \ Z[st, st])')
hx2 = Matrix((Z[st, st] \ Matrix(ss[st, st]'))')
@printf("MATLAB ss,tt,w -> MATLAB post-QZ formulas in Julia: gx %.2e  hx %.2e\n", relgap(gxc, gxM), relgap(hx1*hx2, hxM))
# MATLAB's D, E -> Julia's QZ (FastLapackInterface gges!, as gs_solver!) -> Julia post-QZ
E2, D2 = copy(Em), copy(Dm)
ws = FLI.GeneralizedSchurWs(E2)
FLI.gges!(ws, 'N', 'V', E2, D2; select = FLI.id, criterium = 1 + 1e-6)
g2b, g1b = postqz(E2, D2, ws.vsr)
@printf("MATLAB D,E -> Julia QZ + post-QZ: gx %.2e  hx %.2e (sdim %d)\n", relgap(g2b, gxM), relgap(g1b, hxM), ws.sdim[])
@printf("   Schur factors: |S_J - ss| %.2e |T_J - tt| %.2e (up to signs of Schur vectors: |abs(Z_J) - abs(w)| %.2e)\n",
        maximum(abs, abs.(E2) .- abs.(ss)), maximum(abs, abs.(D2) .- abs.(tt)), maximum(abs, abs.(ws.vsr) .- abs.(w)))
# backward errors of each QZ: ||Q' E Z - S|| relative to ||E||, with Q recovered as E Z S^-1 is
# ill-posed; use the residual of the eigen-relations of the stable block: E Z1 - D Z1 (T11^-1 S11)
for (lab, S, T, Zs) in (("MATLAB", ss, tt, w), ("Julia", E2, D2, ws.vsr))
    Z1 = Zs[:, 1:n1]
    M1 = T[1:n1, 1:n1] \ S[1:n1, 1:n1]
    r = Em * Z1 - Dm * Z1 * M1
    @printf("%s QZ: stable-subspace residual max |E Z1 - D Z1 T11^-1 S11| = %.2e (norm(E,1) %.2e, norm(D,1) %.2e)\n",
            lab, maximum(abs, r), opnorm(Em, 1), opnorm(Dm, 1))
end
# row scale of the pencil
@printf("row max |D|,|E|: %s\n", join([@sprintf("%.1e", max(maximum(abs, Dm[i, :]), maximum(abs, Em[i, :]))) for i in 1:N], " "))
