# Parity test: `resid` against MATLAB Dynare 7.2 (fixtures and MATLAB's algorithm: README.md here;
# the basic `resid` cases on small models are in ../small_commands).
#
# Tolerances (README): the residuals are exact evaluations of the static model, so the non-zero
# ones are compared at 1e-10 absolute; a residual MATLAB prints as 0 must be below solve_tolf/100
# in Dynare.jl too. The state after `resid` (MATLAB's oo_.steady_state, unchanged by resid) is
# compared at 1e-12, or 1e-6 after a numerical `steady` at the default tolerance (r03, r04). The
# printed text is compared line by line.
using Dynare
using CSV
using Test

const RESID_DIR = @__DIR__

resid_read(file) = CSV.File(joinpath(RESID_DIR, file); comment = "#", stringtype = String)

function resid_run(case, model)
    tmp = mktempdir()
    dst = joinpath(tmp, model * ".mod")
    cp(joinpath(RESID_DIR, "variants", case * ".mod"), dst)
    isfile(joinpath(RESID_DIR, model * "_steadystate.m")) &&
        cp(joinpath(RESID_DIR, model * "_steadystate.m"), joinpath(tmp, model * "_steadystate.m"))
    ctx = nothing
    err = nothing
    try
        ctx = redirect_stdout(devnull) do
            cd(() -> dynare(dst, "stoponerror"), tmp)
        end
    catch e
        err = sprint(showerror, e)
    end
    return ctx, err
end

function resid_printed(ctx, z)
    f = tempname()
    open(f, "w") do io
        redirect_stdout(io) do
            Dynare.display_static_residuals(ctx, z)
        end
    end
    return filter(!isempty, rstrip.(readlines(f)))
end

const RESID_CASES = resid_read("cases.csv")
const RESID_RES = resid_read("residuals.csv")
const RESID_STATE = resid_read("state_after_resid.csv")

@testset "resid (MATLAB Dynare 7.2 parity)" begin
    maxgap = 0.0
    for row in RESID_CASES
        case = row.case
        @testset "$case" begin
            ctx, err = resid_run(case, row.model)
            if row.steadystate_flag == 1
                # external MATLAB steady-state file: Dynare.jl can't run it and says so
                @test err !== nothing && occursin("steady_state_model", err)
                continue
            end
            @test err === nothing
            err === nothing || (println("$case: ", first(err, 300)); continue)
            z = ctx.workspaces[:resid]
            tol0 = row.solve_tolf / 100
            labels = Dynare.equation_labels(ctx)
            for r in RESID_RES
                r.case == case || continue
                if r.shown == 0
                    @test abs(z[r.equation]) < tol0
                else
                    gap = abs(z[r.equation] - r.raw)
                    maxgap = max(maxgap, gap)
                    @test gap <= 1e-10
                end
                # (an auxiliary equation has no name; the fixture has ';' where the tag has ',')
                ismissing(r.name) || @test replace(labels[r.equation], "," => ";") == string(r.name)
            end
            # resid stores nothing: the state is the one before resid
            ys, _ = Dynare.current_steady_state(ctx)
            stol = occursin("steady", row.tail_statements) ? 1e-6 : 1e-12
            k = 0
            for r in RESID_STATE
                r.case == case || continue
                k += 1
                i = haskey(ctx.symboltable, r.variable) ? ctx.symboltable[r.variable].orderintype : k
                @test abs(ys[i] - r.oo_steady_state) <= stol * max(1, abs(r.oo_steady_state))
            end
            # printed text
            expected = filter(!isempty, rstrip.(readlines(joinpath(RESID_DIR, "printed", case * ".txt"))))
            @test resid_printed(ctx, z) == expected
        end
    end
    println("resid: largest gap of the non-zero residuals ", maxgap)
end
