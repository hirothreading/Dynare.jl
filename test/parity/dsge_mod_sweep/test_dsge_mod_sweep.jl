# Decision-rule parity sweep over the DSGE_mod collection (README.md): for every comparable model of
# models.csv and every order K of its fixture, the reduced copy models/<id>/o<K>.mod is run in
# Dynare.jl and compared with MATLAB Dynare 7.2 (fixtures/<id>.csv, written by make_fixtures.m):
# order, order_var, state_var, steady state, and every decision-rule field MATLAB stores (all entries,
# or MATLAB's deterministic subsample for large fields, plus the sum, the sum of absolute values and
# the largest absolute value of each field over all entries).
# Tolerance: |Julia - MATLAB| <= 1e-9 max(1, |MATLAB|) per entry; sums within 1e-9 (number of
# entries + sum of |MATLAB|), the bound that the entrywise tolerance implies.
# Cases that can't pass yet are listed in SW_KNOWN with the reason (README.md: status of every model).
# Run from test/: include("parity/dsge_mod_sweep/test_dsge_mod_sweep.jl"); SWEEP_ONLY=id1,id2 restricts it.

using Dynare
using Test
using Dynare.Printf: @printf, @sprintf

const SW_DIR = @__DIR__
const SW_TOL = 1e-9
const SW_FIELDS = ("ghx", "ghu", "ghxx", "ghxu", "ghuu", "ghs2", "ghxxx", "ghxxu", "ghxuu", "ghuuu", "ghxss", "ghuss")

# (id, order) => why the case can't pass yet (measured gap in the reason); filled from the sweep's results
const SW_KNOWN = Dict{Tuple{String, Int}, String}()
# measured 2026-12-21 (Apple M4, Dynare.jl at 5ae3d2d with src/stoch_simul.jl of this branch, KOrderPerturbations
# fork ecac8d1, QuasiTriangular fork 51a57ad) against the x86_64 fixtures; details in README.md
let tol = "ill-conditioned: MATLAB 7.2 on arm64 and on x86_64 differ by as much (README)"
    for K in 1:3
        SW_KNOWN[("Caldara_et_al_2012__Caldara_et_al_2012", K)] =
            "gaps 9.1e-9 (order 1) to 3.0e-8 (order 3); $tol: 7.1e-9 in ghx, 1.1e-8 in ghxx"
        SW_KNOWN[("Kiyotaki_Moore_1997__Kiyotaki_Moore_1997", K)] =
            "gaps 1.3e-8 (order 1), 1.2 (ghxx), 1.7e6 (ghxxx): near-singular model (cond(f_0 + f_+ g_y) = 7e13, " *
            "|ghx| 6e7, |ghxx| 3e14); MATLAB arm64 vs x86_64 differ by up to 16 (relative) at order 3"
    end
    # orders 1 and 2 pass since LinearRationalExpectations 0.5.10-DEV builds the QZ pencil in MATLAB's
    # layout (4.6e-11 and 7.1e-10; they were 1.3e-9 and 1.7e-8); order 3 got worse, 1.6e-8 -> 5.5e-8
    SW_KNOWN[("GarciaCicco_et_al_2010__GarciaCicco_et_al_2010", 3)] =
        "gap 5.5e-8 in ghxxu (1.6e-8 with LinearRationalExpectations' old pencil layout); MATLAB arm64 vs " *
        "x86_64 differ by 9.9e-9 in ghx and 1.1e-8 in ghxx (README; not reported for ghxxu)"
    # only run with SWEEP_ARGS=usetmpterms SWEEP_RUN_SKIPPED=1 (orders 1 and 2 then pass: 3.7e-11, 1.7e-10)
    SW_KNOWN[("Andreasen_2012__Andreasen_2012_rare_disasters", 3)] =
        "gap 5.3e-9 (ghxuu, ghxxx); MATLAB arm64 vs x86_64 differ by 2.1e-8 there"
end

# (id, order) => why the case is not even run (it would take too long): reported as broken
const SW_SKIP = Dict{Tuple{String, Int}, String}(
    # Dynare.jl runs the preprocessor with notmpterms: the generated second derivatives of this model
    # are 3 MB of Julia code, which takes more than 10 minutes to compile (measured 2026-12-21, M4);
    # with temporary terms (SWEEP_ARGS=usetmpterms SWEEP_RUN_SKIPPED=1) the derivatives take 1.5 s
    ("Andreasen_2012__Andreasen_2012_rare_disasters", 2) => "order-2 derivatives: > 10 min of compilation (notmpterms)",
    ("Andreasen_2012__Andreasen_2012_rare_disasters", 3) => "order-3 derivatives: > 10 min of compilation (notmpterms)")

# Julia 1.10 on x86_64 (2013 Mac Pro, Julia 1.10.12, 2026-12-21): one third-order rule is just
# above the tolerance (2.5e-9), where the same machine with Julia 1.13.2 gives 9.7e-11 and the
# Apple M4 with Julia 1.12.5 gives 5.9e-10. Rounding that differs between Julia versions is the
# suspected cause, not verified. Not measured on arm64 with 1.10. (Jermann (1998) at order 3 was
# in this list too, 1.1e-9, until LinearRationalExpectations 0.5.10-DEV: 2.7e-10 since.)
if VERSION < v"1.11" && Sys.ARCH == :x86_64
    SW_KNOWN[("Guerrieri_Iacoviello_2015__Guerrieri_Iacoviello_2015_nk", 3)] =
        "Julia 1.10 on x86_64: ghxxx gap 2.5e-9 (9.7e-11 with Julia 1.13 on the same machine)"
end

# extra arguments of dynare(), for diagnosis: SWEEP_ARGS=usetmpterms (temporary terms in the generated
# derivatives: much smaller code to compile for large models)
const SW_ARGS = filter(!isempty, split(get(ENV, "SWEEP_ARGS", ""), ','))

sw_gap(j, m) = (isnan(j) && isnan(m)) ? 0.0 : abs(j - m) / max(1.0, abs(m))
sw_num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)

# fixture of one model: case => Dict(key => value)
function sw_fixture(id)
    file = joinpath(SW_DIR, "fixtures", "$id.csv")
    isfile(file) || return nothing
    fx = Dict{String, Dict{String, Any}}()
    for l in eachline(file)
        (startswith(l, "#") || startswith(l, "case,field")) && continue
        f = split(l, ',')
        c = get!(fx, String(f[1]), Dict{String, Any}())
        field, kind = String(f[2]), String(f[3])
        if field == "status"
            c["status"] = join(f[3:end], ',')
        elseif field == "endo_names"
            c["endo_names"] = String.(f[4:end])
        elseif kind == ""
            c[field] = sw_num.(f[4:end])
        else
            c["$field.$kind"] = sw_num.(f[4:end])
        end
    end
    return fx
end

function sw_models()
    ids = String[]
    for (k, l) in enumerate(eachline(joinpath(SW_DIR, "models.csv")))
        k == 1 && continue
        f = split(l, ',')
        f[3] == "yes" && push!(ids, String(f[1]))
    end
    only = get(ENV, "SWEEP_ONLY", "")
    return isempty(only) ? ids : filter(in(split(only, ',')), ids)
end

# runs models/<id>/o<K>.mod in a temporary copy; (dr, nothing) or (nothing, error message)
function sw_run(id, K)
    tmp = mktempdir()
    for f in readdir(joinpath(SW_DIR, "models", id))
        cp(joinpath(SW_DIR, "models", id, f), joinpath(tmp, f))
    end
    try
        ctx = redirect_stdout(devnull) do
            cd(() -> dynare(joinpath(tmp, "o$K.mod"), "stoponerror", SW_ARGS...), tmp)
        end
        return ctx.results.model_results[1].stoch_simul.dr, ctx, nothing
    catch e
        return nothing, nothing, first(replace(sprint(showerror, e), '\n' => ' '), 300)
    end
end

# compares one case; returns (ok, largest gap, description of what differs)
function sw_compare(dr, ctx, c)
    what = String[]
    gmax = 0.0
    # the order MATLAB solved at: the highest order of the fields it stores (options_.order can stay at K
    # when MATLAB solves at order 1 because the Hessian is zero: FV_et_al_2007, Gali_2008 chapter 5)
    morder = haskey(c, "ghxxx.dims") ? 3 : haskey(c, "ghxx.dims") ? 2 : 1
    if dr.order != morder
        push!(what, "order $(dr.order) vs $(morder) (MATLAB's options_.order $(Int(only(c["order"]))))")
    end
    endo = String.(Dynare.get_endogenous(ctx.symboltable))
    endo == c["endo_names"] || push!(what, "endogenous variables differ")
    dr.order_var == Int.(c["order_var"]) || push!(what, "order_var differs")
    dr.state_var == Int.(c["state_var"]) || push!(what, "state_var differs")
    isempty(what) || return false, Inf, join(what, "; ")
    g = length(dr.ys) == length(c["ys"]) ? maximum(sw_gap.(dr.ys, c["ys"]); init = 0.0) : Inf
    g > SW_TOL && push!(what, @sprintf("ys %.1e", g))
    gmax = max(gmax, g)
    for f in SW_FIELDS
        haskey(c, "$f.dims") || continue
        A = getfield(dr, Symbol(f))
        dims = Int.(c["$f.dims"])
        sz = A isa AbstractVector ? (length(A), 1) : size(A)
        if isempty(A) || prod(sz) != prod(dims) || sz[1] != dims[1]
            push!(what, "$f size $(sz) vs $(Tuple(dims))")
            gmax = Inf
            continue
        end
        v = vec(A)
        s = Int(only(c["$f.stride"]))
        m = c["$f.values"]
        sample = v[1:s:end]
        g = length(sample) == length(m) ? maximum(sw_gap.(sample, m); init = 0.0) : Inf
        sm = c["$f.summary"]   # sum, sum of |.|, max |.|
        gs = abs(sum(v) - sm[1]) / (length(v) + sm[2])
        gm = sw_gap(maximum(abs, v), sm[3])
        gsa = abs(sum(abs, v) - sm[2]) / (length(v) + sm[2])
        gf = max(g, gs, gm, gsa)
        gf > SW_TOL && push!(what, @sprintf("%s %.1e", f, gf))
        gmax = max(gmax, gf)
    end
    return isempty(what), gmax, join(what, "; ")
end

const SW_RESULTS = Vector{NTuple{4, String}}()   # id, case, outcome, detail

@testset "DSGE_mod decision-rule sweep (MATLAB Dynare 7.2)" begin
    for id in sw_models()
        fx = sw_fixture(id)
        if fx === nothing
            push!(SW_RESULTS, (id, "-", "no fixture", ""))
            continue
        end
        @testset "$id" begin
            for case in sort(collect(keys(fx)))
                c = fx[case]
                K = parse(Int, case[2:end])
                if c["status"] != "ok"
                    push!(SW_RESULTS, (id, case, "MATLAB failed", c["status"]))
                    continue
                end
                if !haskey(c, "ghx.dims")
                    # MATLAB returned without a decision rule and without an error (Born_Pfeifer_2018 welfare
                    # at order 3: "M_.params contains NaN or Inf", k_order_perturbation gives up)
                    println("  $id $case: MATLAB stored no decision rule; not compared")
                    push!(SW_RESULTS, (id, case, "MATLAB failed", "no decision rule stored"))
                    continue
                end
                if haskey(SW_SKIP, (id, K)) && !haskey(ENV, "SWEEP_RUN_SKIPPED")
                    println("  $id $case: not run: ", SW_SKIP[(id, K)])
                    push!(SW_RESULTS, (id, case, "skipped", SW_SKIP[(id, K)]))
                    @test_broken false    # SW_SKIP[(id, K)]
                    continue
                end
                dr, ctx, err = sw_run(id, K)
                ok, g, what = err === nothing ? sw_compare(dr, ctx, c) : (false, Inf, "Dynare.jl error: " * err)
                outcome = ok ? "pass" : haskey(SW_KNOWN, (id, K)) ? "known" : "FAIL"
                @printf("  %-60s %-3s %-5s gap %.1e %s\n", id, case, outcome, g, what)
                push!(SW_RESULTS, (id, case, outcome, ok ? @sprintf("%.1e", g) : what))
                if haskey(SW_KNOWN, (id, K))
                    @test_broken ok    # SW_KNOWN[(id, K)]
                else
                    @test ok
                end
            end
        end
    end
end
