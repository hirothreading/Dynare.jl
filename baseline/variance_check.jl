# Cross-check of theoretical variance against an independent Kronecker Lyapunov solve.
# Run from test/ with the test environment active. See BASELINE.md, addendum.
using Dynare, LinearAlgebra
for m in ("models/example1/example1.mod", "models/example2/example2.mod")
    ctx = Dynare.dynare(m, "stoponerror")
    r = ctx.results.model_results[1].linearrationalexpectations
    model = ctx.models[1]
    n = size(r.g1, 1)
    # full transition y_t = A y_{t-1} + B e_t, with columns of A only at the backward variables
    A = zeros(n, n); A[:, model.i_bkwrd_b] .= r.g1_1
    B = r.g1_2
    Q = B * model.Sigma_e * B'
    Σref = reshape((I(n^2) - kron(A, A)) \ vec(Q), n, n)
    Σ = r.endogenous_variance
    println(m, ": n=", n, "  stationary=", all(r.stationary_variables),
            "  max|Σ - Σref| = ", maximum(abs.(Σ - Σref)),
            "  max rel = ", maximum(abs.(Σ - Σref)) / maximum(abs.(Σref)))
end
