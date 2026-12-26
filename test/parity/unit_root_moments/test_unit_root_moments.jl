# Parity test: theoretical moments of models with a unit root against MATLAB Dynare 7.2 (fixtures, cases and
# MATLAB's behaviour: README.md here). th_autocovariances.m solves the Lyapunov equation of the states with
# lyapunov_symm.m, which drops the eigenvalues of modulus above 2 - qz_criterium, and counts a variable as
# nonstationary when it loads on a Schur vector of these unit roots (abs(ghx*u) >= options_.schur_vec_tol =
# 1e-11): its moments are NaN, the others are finite. For each model: the decision rule, the Lyapunov solver on
# MATLAB's own transition matrix, and every theoretical moment stoch_simul stores (oo_.mean, var,
# contemporaneous_correlation, autocorr, variance_decomposition, conditional_variance_decomposition).
#
# Tolerance: |Julia - MATLAB| <= 1e-9 max(1, |MATLAB|) for every number; NaN matches NaN and an infinity the
# infinity of the same sign.
using Dynare
using LinearAlgebra
using Test

const UR_DIR = @__DIR__
const UR_TOL = 1e-9

# fixtures.csv: run,quantity,name,name2,value (an error message is the text after the fourth comma)
const UR_FX = let rows = Dict{String, Vector{NTuple{4, String}}}()
    for l in eachline(joinpath(UR_DIR, "fixtures.csv"))
        (startswith(l, "#") || startswith(l, "run,")) && continue
        p = split(l, ","; limit = 5)
        push!(get!(rows, String(p[1]), NTuple{4, String}[]), (String(p[2]), String(p[3]), String(p[4]), String(p[5])))
    end
    rows
end
ur_rows(case, q) = [(n1, n2, v) for (q1, n1, n2, v) in UR_FX[case] if q1 == q]
ur_text(case, q) = only(v for (q1, _, _, v) in UR_FX[case] if q1 == q)
ur_num(case, q) = parse(Float64, ur_text(case, q))

ur_gap(j, m) = (j == m || (isnan(j) && isnan(m))) ? 0.0 : (isnan(j - m) || isinf(j) || isinf(m)) ? Inf :
               abs(j - m) / max(1.0, abs(m))
# the same, with any two values that are not finite (NaN, Inf, -Inf) as equal: for results of a singular system, where
# which of them comes out, and the sign of an infinity, depend on the signs of rounding residues
ur_gap_nonfinite(j, m) = !isfinite(j) && !isfinite(m) ? 0.0 : ur_gap(j, m)

function ur_run(case)
    mktempdir() do tmp
        for f in readdir(UR_DIR)
            (endswith(f, ".mod") || endswith(f, ".inc")) && cp(joinpath(UR_DIR, f), joinpath(tmp, f))
        end
        try
            return redirect_stdout(devnull) do
                cd(() -> dynare(joinpath(tmp, case * ".mod"), "stoponerror"), tmp)
            end
        catch e
            return sprint(showerror, e)
        end
    end
end

ur_report(case, what, g) = (println("  ", rpad(case, 17), rpad(what, 34), "gap ", g); g)

# the decision rule (rows by name, state columns by number in decision-rule order)
function ur_dr_gap(case, ctx)
    dr = ctx.results.model_results[1].stoch_simul.dr
    endo = Dynare.get_endogenous(ctx.symboltable)
    exo = Dynare.get_exogenous(ctx.symboltable)
    g = 0.0
    for q in ("ghx", "ghu"), (n1, n2, v) in ur_rows(case, q)
        i = dr.inv_order_var[findfirst(==(n1), endo)]
        j = q == "ghx" ? dr.ghx[i, parse(Int, n2)] : dr.ghu[i, findfirst(==(n2), exo)]
        g = max(g, ur_gap(j, parse(Float64, v)))
    end
    return g
end

# a square fixture matrix indexed by numbers
function ur_fixture_matrix(case, q, n)
    M = fill(NaN, n, n)
    for (n1, n2, v) in ur_rows(case, q)
        M[parse(Int, n1), parse(Int, n2)] = parse(Float64, v)
    end
    return M
end

# the Lyapunov solver on MATLAB's transition matrix and covariance (lyapunov_symm.m's x and u*u')
function ur_check_lyapunov(case)
    n = isqrt(length(ur_rows(case, "lyap_A")))
    A = ur_fixture_matrix(case, "lyap_A", n)
    B = ur_fixture_matrix(case, "lyap_B", n)
    x = ur_fixture_matrix(case, "lyap_x", n)
    X, U1 = Dynare.lyapunov_symmetric_unit_roots(A, B; qz_criterium = ur_num(case, "qz_criterium"))
    k = Int(ur_num(case, "lyap_k"))
    @test size(U1, 2) == k
    @test ur_report(case, "lyapunov_symm x", maximum(ur_gap.(X, x); init = 0.0)) <= UR_TOL
    if k > 0
        uu = ur_fixture_matrix(case, "lyap_uu", n)
        @test ur_report(case, "lyapunov_symm u*u'", maximum(ur_gap.(U1*U1', uu); init = 0.0)) <= UR_TOL
    end
end

# order 2: (I - ghx(states, :)) \ Ex on MATLAB's own matrix and right-hand side (exactly singular for
# ur_mcc_o2: MATLAB's backslash returns Inf and NaN with a warning, Dynare.matlab_mldivide the same)
function ur_check_mldivide(case)
    rows = ur_rows(case, "ex_rhs")
    isempty(rows) && return
    n = length(rows)
    A = ur_fixture_matrix(case, "lyap_A", n)
    rhs = zeros(n)
    sol = zeros(n)
    for (n1, _, v) in rows
        rhs[parse(Int, n1)] = parse(Float64, v)
    end
    for (n1, _, v) in ur_rows(case, "ex_sol")
        sol[parse(Int, n1)] = parse(Float64, v)
    end
    x = redirect_stderr(devnull) do
        Dynare.matlab_mldivide(I - A, rhs)
    end
    println("  ", rpad(case, 17), "(I - ghx) \\ Ex: MATLAB ", sol, ", Dynare.matlab_mldivide ", x)
    @test ur_report(case, "(I - ghx(states, :)) \\ Ex", maximum(ur_gap.(x, sol))) <= UR_TOL
end

# the moments of stoch_simul against oo_
function ur_moment_gaps(case, ctx)
    tm = ctx.results.model_results[1].stoch_simul.theoretical_moments
    exo = Dynare.get_exogenous(ctx.symboltable)
    names = [v for (_, _, v) in sort(ur_rows(case, "var_list"); by = r -> parse(Int, r[1]))]
    @test tm.var_list == names
    pos(n) = findfirst(==(n), names)
    gaps = Dict{String, Float64}()
    g = 0.0
    for (n1, _, v) in ur_rows(case, "mean")
        g = max(g, (case == "ur_mcc_o2" ? ur_gap_nonfinite : ur_gap)(tm.mean[pos(n1)], parse(Float64, v)))
    end
    gaps["mean"] = g
    g = 0.0
    for (n1, n2, v) in ur_rows(case, "var")
        g = max(g, ur_gap(tm.var[pos(n1), pos(n2)], parse(Float64, v)))
    end
    gaps["var"] = g
    rows = ur_rows(case, "corr")
    if !isempty(rows)
        C = tm.contemporaneous_correlation
        gaps["contemporaneous_correlation"] = size(C) == (length(names), length(names)) ?
            maximum(ur_gap(C[pos(n1), pos(n2)], parse(Float64, v)) for (n1, n2, v) in rows) : Inf
    end
    # the variables whose theoretical variance MATLAB sets to 0 (|v| < 1e-12): their autocorrelations and
    # conditional variance decompositions are 0/0, which MATLAB computes from rounding residue (Inf, -Inf,
    # 1) where Dynare.jl's exact zeros give NaN; reported apart ("... of zero-variance variables")
    zv = Set(n1 for (n1, n2, v) in ur_rows(case, "var") if n1 == n2 && parse(Float64, v) == 0)
    rows = ur_rows(case, "autocorr")
    if !isempty(rows)
        g = g0 = 0.0
        for (n1, n2, v) in rows
            j, k = split(n2, ':')
            lag = parse(Int, k)
            d = lag <= length(tm.autocorr) ? ur_gap(tm.autocorr[lag][pos(n1), pos(j)], parse(Float64, v)) : Inf
            (n1 in zv || j in zv) ? (g0 = max(g0, d)) : (g = max(g, d))
        end
        gaps["autocorr"] = g
        isempty(zv) || (gaps["autocorr of zero-variance variables"] = g0)
    end
    rows = ur_rows(case, "vd")
    if !isempty(rows)
        V = tm.variance_decomposition
        gaps["variance_decomposition"] = size(V, 1) == Int(ur_num(case, "vd_rows")) ?
            maximum(ur_gap(V[parse(Int, n1), findfirst(==(n2), exo)], parse(Float64, v)) for (n1, n2, v) in rows) : Inf
    end
    rows = ur_rows(case, "cvd")
    if !isempty(rows)
        C = tm.conditional_variance_decomposition
        h = tm.conditional_variance_decomposition_horizons
        g = g0 = 0.0
        for (n1, n2, v) in rows
            s, k = split(n2, ':')
            d = ur_gap(C[pos(n1), findfirst(==(parse(Int, k)), h), findfirst(==(s), exo)], parse(Float64, v))
            n1 in zv ? (g0 = max(g0, d)) : (g = max(g, d))
        end
        gaps["conditional_variance_decomposition"] = g
        isempty(zv) || (gaps["cond. var. decomp. of zero-variance variables"] = g0)
    end
    return gaps
end

# Known gaps (README.md; PORTING_STATUS.md, Known discrepancies):
# - ur_mcc_o2 mean (not a known gap any more, but compared with ur_gap_nonfinite): at order 2, th_autocovariances.m
#   solves (I - ghx(states, :)) \ Ex. ghx has the unit root exactly 1 on the diagonal of this upper-triangular matrix:
#   "Matrix is singular to working precision", and MATLAB's mean is NaN or -Inf for every variable. Since the
#   first-order solver takes the rows of the pencil with one variable out first (2026-12-26), Dynare.jl's rule has
#   MATLAB's rounding residue in the m column of the stationary variables, and its mean is NaN or an infinity for
#   every variable too; the sign of the infinity of k and y depends on the sign of that residue (Inf on the M4 and
#   under Julia 1.10 on the Mac Pro, MATLAB's -Inf under Julia 1.13 there). With the whole pencil
#   (LRE_DEFLATION=0) that column is exactly zero and the means of the stationary variables are finite: this check
#   then fails, as it did as a @test_broken before.
# - ur_sgu2003 zero-variance variables: the interest rate r is constant (exp(r) = r_bar); MATLAB's decision
#   rule has rounding residue in its row, Dynare.jl's exact zeros, so the autocorrelations involving r are
#   Inf or -Inf in MATLAB and NaN (0/0) in Dynare.jl, and its conditional variance decomposition 1 and NaN.
const UR_BROKEN = Set([("ur_sgu2003", "autocorr of zero-variance variables"),
                       ("ur_sgu2003", "cond. var. decomp. of zero-variance variables")])

const UR_CASES = ("ur_mcc", "ur_mcc_o2", "ur_mcc_prune", "ur_mcc_hp", "ur_mcc_bp", "ur_mcc_sub", "ur_mcc_sub_print",
                  "ur_mcc_mix", "ur_coint", "ur_neg", "ur_edge_in", "ur_edge_out", "ur_qz_in", "ur_qz_out",
                  "ur_two", "ur_i2", "ur_cplx", "ur_scalar", "ur_sgu2003")

@testset verbose = true "theoretical moments of models with a unit root (MATLAB Dynare 7.2)" begin
    for case in UR_CASES
        @testset "$case" begin
            r = ur_run(case)
            if ur_text(case, "solved") == "0"
                msg = ur_text(case, "error")
                if case == "ur_mcc_prune"
                    # MATLAB: "pruned_state_space_system: the pruned state space currently does not support
                    # unit roots at higher order."
                    @test r isa String && occursin("does not support unit roots", r)
                elseif case == "ur_mcc_sub_print"
                    # MATLAB 7.2's disp_th_moments.m reads ME_present, which it sets only when a requested
                    # variable is stationary, to print the conditional variance decomposition: an error of
                    # MATLAB's own code (README.md). Dynare.jl gives the moments of ur_mcc_sub (noprint),
                    # which MATLAB computes the same way before it fails
                    @test occursin("ME_present", msg)
                    @test r isa Dynare.Context
                    if r isa Dynare.Context
                        gaps = ur_moment_gaps("ur_mcc_sub", r)
                        for (q, g) in sort(collect(gaps))
                            @test ur_report(case, q * " (as ur_mcc_sub)", g) <= UR_TOL
                        end
                    end
                end
                println("  ", rpad(case, 17), "MATLAB: ", msg, "  Dynare.jl: ", r isa String ? first(r, 150) : "runs")
                continue
            end
            @test r isa Dynare.Context
            r isa Dynare.Context || (println("  $case: MATLAB runs, Dynare.jl: ", first(string(r), 300)); continue)
            @test ur_report(case, "ghx, ghu", ur_dr_gap(case, r)) <= UR_TOL
            ur_check_lyapunov(case)
            ur_check_mldivide(case)
            if case == "ur_mcc_o2"
                # the unit root on the diagonal of ghx(states, :): MATLAB's is exactly 1 (fixture lyap_A)
                dr = r.results.model_results[1].stoch_simul.dr
                im = findfirst(==("m"), Dynare.get_endogenous(r.symboltable))
                println("  ur_mcc_o2        ghx(m, m(-1)) - 1: Dynare.jl ",
                        dr.ghx[dr.inv_order_var[im], findfirst(==(im), dr.state_var)] - 1, ", MATLAB ",
                        maximum(parse(Float64, v) for (n1, n2, v) in ur_rows(case, "ghx") if n1 == "m") - 1)
            end
            gaps = ur_moment_gaps(case, r)
            for (q, g) in sort(collect(gaps))
                if (case, q) in UR_BROKEN
                    @test_broken ur_report(case, q, g) <= UR_TOL
                else
                    @test ur_report(case, q, g) <= UR_TOL
                end
            end
        end
    end
end
