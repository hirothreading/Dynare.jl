# Parity test: the stability radius of the first-order solver against MATLAB Dynare 7.2 (fixtures and cases:
# README.md here). MATLAB's dyn_first_order_solver.m (mjdgges) counts an eigenvalue as stable when its modulus
# is below options_.qz_criterium (default 1 + 1e-6). For each model: whether stoch_simul solves it, MATLAB's
# error message when it doesn't, and ghx, ghu when it does.
#
# Tolerance: |Julia - MATLAB| <= 1e-9 max(1, |MATLAB|) for every number.
using Dynare
using Test

const QZ_DIR = @__DIR__
const QZ_TOL = 1e-9

# fixtures.csv: run,quantity,name,name2,value (the error message is the text after the fourth comma)
const QZ_FX = let rows = Dict{String, Vector{NTuple{4, String}}}()
    for l in eachline(joinpath(QZ_DIR, "fixtures.csv"))
        (startswith(l, "#") || startswith(l, "run,")) && continue
        p = split(l, ","; limit = 5)
        push!(get!(rows, String(p[1]), NTuple{4, String}[]), (String(p[2]), String(p[3]), String(p[4]), String(p[5])))
    end
    rows
end

function qz_run(case)
    mktempdir() do tmp
        for f in readdir(QZ_DIR)
            (endswith(f, ".mod") || endswith(f, ".inc")) && cp(joinpath(QZ_DIR, f), joinpath(tmp, f))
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

@testset verbose = true "qz_criterium: stability radius of the first-order solver (MATLAB Dynare 7.2)" begin
    for case in ("qz_low", "qz_in", "qz_out", "qz_opt_in", "qz_opt_out")
        @testset "$case" begin
            fx = QZ_FX[case]
            solved = only(v for (q, _, _, v) in fx if q == "solved") == "1"
            r = qz_run(case)
            if !solved
                # MATLAB: "Blanchard & Kahn conditions are not satisfied: no stable equilibrium."
                msg = only(v for (q, _, _, v) in fx if q == "error")
                @test occursin("no stable equilibrium", msg)
                @test r isa String && occursin(r"Blanchard|unstable|Unstable", r)
                r isa String && println("  $case: MATLAB: $msg  Dynare.jl: ", first(r, 120))
                continue
            end
            @test r isa Dynare.Context
            r isa Dynare.Context || (println("  $case: MATLAB solves it, Dynare.jl: ", first(string(r), 200)); continue)
            dr = r.results.model_results[1].stoch_simul.dr
            endo = Dynare.get_endogenous(r.symboltable)
            exo = Dynare.get_exogenous(r.symboltable)
            states = endo[dr.state_var]          # the state columns, in decision-rule order
            gap = 0.0
            for (q, n1, n2, v) in fx
                q in ("ghx", "ghu") || continue
                m = parse(Float64, v)
                i = dr.inv_order_var[findfirst(==(n1), endo)]   # rows are in decision-rule order
                j = q == "ghx" ? dr.ghx[i, findfirst(==(n2), states)] : dr.ghu[i, findfirst(==(n2), exo)]
                gap = max(gap, abs(j - m) / max(1.0, abs(m)))
            end
            println("  $case: solved on both sides, largest gap in ghx, ghu ", gap)
            @test gap <= QZ_TOL
        end
    end
end
