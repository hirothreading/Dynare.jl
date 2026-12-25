# The random initial states of the smoother after an MCMC with OccBin and smoothed_state_uncertainty: shared by
# test_occbin_mcmc_initial.jl (here), ../occbin_nkm/test_occbin_smoother_mcmc.jl and
# ../occbin_forecast_mcmc/test_occbin_forecast_mcmc.jl. Safe to include twice.
#
# MATLAB (prior_posterior_statistics_core.m, Dynare 7.2) draws the state in period 0 as x0 = U*chol(S)'*z + a0, where a0 and V0
# are the smoothed state in period 0 and its variance (state variables), U*S*U' = svd((V0 + V0')/2) without the singular values
# at or below kalman_tol, and z = randn(rank, 1). The fixtures have all of them (write_initial_state72.m). The sign of a column
# of U is arbitrary: it depends on the LAPACK that computes it, so the same z gives another state with another library.
# `initial_state_z` therefore gives Dynare.jl MATLAB's numbers with the sign of z[k] changed where its own U[:, k] is minus
# MATLAB's, after checking that the columns are equal otherwise. It compares a0, V0 and x0 as well.
using Dynare
using Dynare.LinearAlgebra: Diagonal, svd, dot

if !@isdefined(ISL_ROWS)

const ISL_ROWS = Dict{Tuple{String, Int, String}, Vector{Pair{String, Vector{Float64}}}}

isl_gap(j, m) = isnan(m) ? (isnan(j) ? 0.0 : Inf) : isnan(j) ? Inf : abs(j - m) / max(1.0, abs(m))
isl_maxgap(j, m) = size(j) == size(m) ? maximum(isl_gap.(j, m); init = 0.0) : Inf

"Rows `variant,draw,object,name,values` of a fixture file: (variant, draw, object) => [name => values, ...]"
function isl_read(file)
    fx = ISL_ROWS()
    for l in eachline(file)
        (startswith(l, "#") || isempty(l)) && continue
        f = split(l, ',')
        push!(get!(fx, (String(f[1]), parse(Int, f[2]), String(f[3])), []), String(f[4]) => parse.(Float64, f[5:end]))
    end
    return fx
end

"The rows of an object as a matrix, a row for each of `names`."
function isl_matrix(rows, names)
    d = Dict(rows)
    return reduce(vcat, [transpose(d[n]) for n in names])
end

"""
    initial_state_z(context, draws, observations, varobs, fx, variant) -> (z, gaps)

For each parameter draw (row of `draws`), MATLAB's standard normal numbers of `fx` with the signs that Dynare.jl's singular
vectors need (above), for `posterior_smoother(...; initial_state_draws = z)`; `gaps`: the largest gaps of the state in period 0
(`a0`), its variance (`V0`), `U*sqrt(S)` after the change of signs (`root`) and the random initial states (`x0`).
"""
function initial_state_z(context, draws, observations, varobs, fx, variant)
    D = Dynare
    endo = String.(D.get_endogenous(context.symboltable))
    options = deepcopy(context.work.occbin.smoother)
    options.linear_smoother = false
    states = context.models[1].i_bkwrd_b
    names = endo[states]
    z = Matrix{Float64}[]
    gaps = Dict("a0" => 0.0, "V0" => 0.0, "root" => 0.0, "x0" => 0.0)
    record(k, j, m) = gaps[k] = max(gaps[k], isl_maxgap(j, m))
    flipped = columns = 0
    start = D.mode_search_steady_state_start(context)
    for b in axes(draws, 1)
        D.reset_steady_state_start!(context, start)
        D.set_estimated_parameters!(context, draws[b, :])
        s, o = D.occbin_dsge_smoother(context, observations, varobs; state_uncertainty = true, options = options)
        a0 = s.initial_state[states] .- context.results.model_results[1].trends.endogenous_steady_state[states]
        V0 = o.initial_state_uncertainty[states, states]
        rows(object) = fx[(variant, b, object)]
        order = first.(rows("V0"))              # MATLAB's order of the state variables (the columns of V0)
        @assert sort(order) == sort(names)
        p = [findfirst(==(n), order) for n in names]
        record("a0", a0, vec(isl_matrix(rows("a0"), names)))
        record("V0", V0, isl_matrix(rows("V0"), names)[:, p])
        root = isl_matrix(rows("U"), names) * Diagonal(sqrt.(only(rows("S")).second))
        F = svd(0.5 * (V0 + V0'))
        is = findall(>(1e-10), F.S)
        jroot = F.U[:, is] * Diagonal(sqrt.(F.S[is]))
        zm = reduce(hcat, last.(rows("z")))
        if size(jroot) != size(root)
            gaps["root"] = Inf
            push!(z, zm)
            continue
        end
        signs = [dot(jroot[:, k], root[:, k]) < 0 ? -1.0 : 1.0 for k in axes(root, 2)]
        flipped += count(<(0), signs)
        columns += length(signs)
        jroot = jroot * Diagonal(signs)
        record("root", jroot, root)
        record("x0", jroot * zm .+ a0, isl_matrix(rows("x0"), names))
        push!(z, signs .* zm)
    end
    println("  singular vectors with the opposite sign to MATLAB's: $flipped of $columns")
    return z, gaps
end

end # if !@isdefined(ISL_ROWS)
