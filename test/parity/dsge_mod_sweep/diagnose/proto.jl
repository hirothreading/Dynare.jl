# Prototype (diagnostic, see README.md): the first-order solver of Dynare++ (k_order_perturbation MEX, FirstOrder::solve,
# mex/sources/libkorder/kord/first_order.cc, Dynare 7.2): QZ on the pencil of size ny + nboth WITH the
# static variables (no QR elimination), g*_y* = Z11 T11^-1 S11 Z11^-1 by general solves, static and
# forward rows from -Z22^-T Z12^T, gu from (f_0 + f_+ g**_y* in the state columns) gu = -f_u.
# Usage: julia --project=<work> proto.jl <model dir> ; compares with dump_o1 (dyn_first_order_solver),
# dump_o3 (the MEX) and the exact (256-bit) solution for MATLAB's Jacobian.
using LinearAlgebra, Printf
using Dynare
const FLI = Dynare.FastLapackInterface
readm(f) = begin
    rows = [parse.(Float64, filter(!isempty, split(l, ','))) for l in eachline(f) if !isempty(strip(l))]
    reduce(vcat, permutedims.(rows))
end
relgap(a, b) = maximum(abs.(a .- b) ./ max.(1.0, abs.(b)); init = 0.0)

function dpp_first_order(g1, ov, nstat, npred, nboth, nforw, nx; crit = 1 + 1e-6)
    ny = length(ov); n = ny
    nys = npred + nboth; nyss = nboth + nforw
    st = ov[1:nstat]; pr = ov[nstat .+ (1:npred)]; bo = ov[nstat + npred .+ (1:nboth)]; fw = ov[nstat + nys .+ (1:nforw)]
    fyplus = g1[:, 2n .+ vcat(bo, fw)]
    fyszero = g1[:, n .+ st]; fypzero = g1[:, n .+ pr]; fybzero = g1[:, n .+ bo]; fyfzero = g1[:, n .+ fw]
    fymins = g1[:, vcat(pr, bo)]; fu = g1[:, 3n .+ (1:nx)]
    N = ny + nboth
    D = zeros(N, N); E = zeros(N, N)
    D[1:ny, 1:npred] = fypzero; D[1:ny, npred .+ (1:nboth)] = fybzero; D[1:ny, nys + nstat .+ (1:nyss)] = fyplus
    E[1:ny, 1:nys] = fymins; E[1:ny, nys .+ (1:nstat)] = fyszero; E[1:ny, nys + nstat + nboth .+ (1:nforw)] = fyfzero
    for i in 1:nboth
        D[ny + i, npred + i] = 1.0
        E[ny + i, nys + nstat + i] = -1.0
    end
    E .*= -1
    ws = FLI.GeneralizedSchurWs(E)
    FLI.gges!(ws, 'N', 'V', E, D; select = FLI.id, criterium = crit^2)   # E, D now S, T
    sdim = ws.sdim[]
    sdim == nys || error("Blanchard-Kahn: sdim $sdim, nys $nys")
    Z = ws.vsr
    z11 = Z[1:nys, 1:nys]; z12 = Z[1:nys, nys+1:N]; z22 = Z[nys+1:N, nys+1:N]
    sfder = -(lu(z22') \ Matrix(z12'))
    dumm = lu(z11') \ Matrix(E[1:nys, 1:nys]')
    preder = lu(D[1:nys, 1:nys]) \ Matrix(dumm')
    preder = z11 * preder
    gy = zeros(ny, nys)
    gy[nstat .+ (1:nys), :] = preder
    gy[1:nstat, :] = sfder[1:nstat, :]
    gy[nstat + nys .+ (1:nforw), :] = sfder[nstat + nboth .+ (1:nforw), :]
    berr = maximum(abs, sfder[nstat .+ (1:nboth), :] .- preder[npred .+ (1:nboth), :]; init = 0.0)
    gss = gy[nstat + npred .+ (1:nyss), :]
    matA = g1[:, n .+ ov]
    matA[:, nstat .+ (1:nys)] .+= fyplus * gss
    gu = lu(matA) \ (-fu)
    return gy, gu, berr
end

function exact_first_order(g1, gx0, S, ov, n, nx)
    setprecision(BigFloat, 256)
    ns = length(S)
    A = big.(g1)
    Am, A0, Ap, Au = A[:, 1:n], A[:, n+1:2n], A[:, 2n+1:3n], A[:, 3n+1:3n+nx]
    X = zeros(BigFloat, n, ns); X[ov, :] = big.(gx0)
    E = zeros(BigFloat, ns, n); for (k, s) in enumerate(S); E[k, s] = 1; end
    for it in 1:40
        R = Ap*X*X[S, :] + A0*X + Am[:, S]
        L = kron(transpose(X[S, :]), Ap) + kron(Matrix{BigFloat}(I, ns, ns), Ap*X*E + A0)
        dX = reshape(-(L \ vec(R)), n, ns)
        X += dX
        maximum(abs, dX) < big(1e-70) && break
    end
    U = -((A0 + Ap*X*E) \ Au)
    Rf = Ap*X*X[S, :] + A0*X + Am[:, S]
    @printf("   exact solution: final 256-bit residual %.2e, spectral radius of X[S,:] %.6f, ghu residual %.2e\n",
            Float64(maximum(abs, Rf)), maximum(abs, eigvals(Float64.(X[S, :]))), Float64(maximum(abs, (A0 + Ap*X*E)*U + Au)))
    return Float64.(X[ov, :]), Float64.(U[ov, :])
end

if abspath(PROGRAM_FILE) == @__FILE__
    dir = ARGS[1]
    for case in ("o1", "o3")
        d = joinpath(dir, "dump_$case")
        g1 = readm(joinpath(d, "g1.txt")); ov = Int.(vec(readm(joinpath(d, "order_var.txt"))))
        n = length(ov); nx = size(g1, 2) - 3n
        # nstat etc. from the lead-lag structure of g1's nonzero columns (as M_)
        lag = [any(!=(0), g1[:, j]) for j in 1:n]; lead = [any(!=(0), g1[:, 2n + j]) for j in 1:n]
        nstat = count(j -> !lag[j] && !lead[j], 1:n); npred = count(j -> lag[j] && !lead[j], 1:n)
        nboth = count(j -> lag[j] && lead[j], 1:n); nforw = count(j -> !lag[j] && lead[j], 1:n)
        S = ov[nstat .+ (1:npred + nboth)]
        ghx = readm(joinpath(d, "ghx.txt")); ghu = readm(joinpath(d, "ghu.txt"))
        gy, gu, berr = dpp_first_order(g1, ov, nstat, npred, nboth, nforw, nx)
        gxE, guE = exact_first_order(g1, ghx, S, ov, n, nx)
        @printf("%s g1: Dynare++ prototype vs MATLAB %s: ghx %.2e ghu %.2e | errors vs exact: prototype ghx %.2e ghu %.2e, MATLAB %s ghx %.2e ghu %.2e (b_error %.1e)\n",
                case, case, relgap(gy, ghx), relgap(gu, ghu), relgap(gy, gxE), relgap(gu, guE), case, relgap(ghx, gxE), relgap(ghu, guE), berr)
        if case == "o1"
            o3 = joinpath(dir, "dump_o3")
            gx3, gu3 = readm(joinpath(o3, "ghx.txt")), readm(joinpath(o3, "ghu.txt"))
            @printf("   prototype on o1's g1 vs MATLAB o3 (MEX): ghx %.2e ghu %.2e\n", relgap(gy, gx3), relgap(gu, gu3))
        end
    end
end
