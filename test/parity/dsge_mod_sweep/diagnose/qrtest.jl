# Diagnostic (see README.md): the static-elimination QR of dyn_first_order_solver.m: MATLAB's aa = Q'*jacobia (Q formed
# explicitly by qr) against Julia's two ways (explicit Q then gemm; geqrf + ormqr as LRE.remove_static!)
using LinearAlgebra, Printf
readm(f) = begin
    rows = [parse.(Float64, filter(!isempty, split(l, ','))) for l in eachline(f) if !isempty(strip(l))]
    reduce(vcat, permutedims.(rows))
end
d = joinpath(ARGS[1], "replay_o1")
J = readm(joinpath(d, "jacobia.txt")); aaM = readm(joinpath(d, "aa.txt"))
nstatic, npred, nboth, nfwrd, ndyn = Int.(vec(readm(joinpath(d, "sizes.txt"))))
is = npred + nboth .+ (1:nstatic)
F = qr(J[:, is])
Q = F.Q * Matrix(I, size(J, 1), size(J, 1))
aa1 = Q' * J
A2 = copy(J[:, is]); A2, tau = LAPACK.geqrf!(A2); aa2 = copy(J); LAPACK.ormqr!('L', 'T', A2, tau, aa2)
dyn = nstatic+1:size(J, 1)
rowsc = [maximum(abs, J[i, :]) for i in 1:size(J, 1)]
@printf("dynamic rows of aa: |explicit Q (Julia) - MATLAB| %.2e, |ormqr (Julia) - MATLAB| %.2e, |explicit - ormqr| %.2e; max |aa_dyn| %.2e\n",
        maximum(abs, aa1[dyn, :] .- aaM[dyn, :]), maximum(abs, aa2[dyn, :] .- aaM[dyn, :]), maximum(abs, aa1[dyn, :] .- aa2[dyn, :]), maximum(abs, aaM[dyn, :]))
@printf("eps * max|jacobia| = %.2e (the largest row: %d, %.2e)\n", eps() * maximum(rowsc), argmax(rowsc), maximum(rowsc))
