# Decision-rule parity sweep over the DSGE_mod collection (README.md): for every comparable model of
# models.csv and every order K of its fixture, the reduced copy models/<id>/o<K>.mod is run in
# Dynare.jl and compared with MATLAB Dynare 7.2 (fixtures/<id>.csv, written by make_fixtures.m):
# order, order_var, state_var, steady state, and every decision-rule field MATLAB stores (all entries,
# or MATLAB's deterministic subsample for large fields, plus the sum, the sum of absolute values and
# the largest absolute value of each field over all entries).
# Tolerance: |Julia - MATLAB| <= 1e-9 max(1, |MATLAB|) per entry; sums within 1e-9 (number of
# entries + sum of |MATLAB|), the bound that the entrywise tolerance implies.
# Cases that can't pass yet are listed in SW_KNOWN with the reason (README.md: status of every model).
# Cases listed in SW_ILL_CONDITIONED are compared with the measured-noise criterion (../measured_noise.jl):
# |Julia - MATLAB| <= 10 move + the plain bound above, entry by entry, where move is how far MATLAB's own
# value moves when the parameters are nudged by 1e-13 relative (make_noise.m, run_matlab_noise.sh,
# fixtures/noise/<id>.csv, made on the machine of fixtures/<id>.csv).
# Run from test/: include("parity/dsge_mod_sweep/test_dsge_mod_sweep.jl"); SWEEP_ONLY=id1,id2 restricts it.

using Dynare
using Test
using Dynare.Printf: @printf, @sprintf

const SW_DIR = @__DIR__
include(joinpath(SW_DIR, "..", "measured_noise.jl"))
const SW_TOL = 1e-9
const SW_FIELDS = ("ghx", "ghu", "ghxx", "ghxu", "ghuu", "ghs2", "ghxxx", "ghxxu", "ghxuu", "ghuuu", "ghxss", "ghuss")

# (id, order) => why the case can't pass yet (measured gap in the reason); filled from the sweep's results
const SW_KNOWN = Dict{Tuple{String, Int}, String}()
# measured 2026-12-21 (Apple M4, Dynare.jl at 5ae3d2d with src/stoch_simul.jl of this branch, KOrderPerturbations
# fork ecac8d1, QuasiTriangular fork 51a57ad) against the x86_64 fixtures; details in README.md
let tol = "ill-conditioned: MATLAB 7.2 on arm64 and on x86_64 differ by as much (README)"
    # orders 1 and 2: rounding of the static-elimination QR of dyn_first_order_solver.m (diagnose/README.md,
    # measured 2026-12-23 on the M4): the s equation's row of the Jacobian is 1.3e8, the QR mixes it into the
    # dynamic rows of the pencil, which differ between MATLAB and Julia by 1.2e-8 (= eps 1.3e8); the QZ and
    # the steps after it reproduce MATLAB to 1.3e-14 from MATLAB's pencil. Against the exact solution
    # (256-bit) MATLAB's ghx is off by 5.2e-9 (M4) and 1.9e-9 (x86_64), Julia's by 1.1e-8; the problem itself
    # is well conditioned (componentwise bound 5.6e-14). Order 2 is inherited: fed MATLAB's first order,
    # KOrderPerturbations gives MATLAB's ghxx to 3.4e-14. Order 3 passes (7.6e-13) since the k-order solver's
    # own first order (korder_first_order.jl) is used, as MATLAB does
    for K in 1:2
        SW_KNOWN[("Caldara_et_al_2012__Caldara_et_al_2012", K)] =
            "gaps 9.1e-9 (order 1) and 1.4e-8 (order 2): rounding of the static QR on a Jacobian row of 1.3e8 " *
            "(MATLAB itself is 5.2e-9 (arm64) and 1.9e-9 (x86_64) from the exact solution); $tol: 7.1e-9 in ghx"
    end
    for K in 1:3
        SW_KNOWN[("Kiyotaki_Moore_1997__Kiyotaki_Moore_1997", K)] =
            "gaps 1.3e-8 (order 1), 1.2 (ghxx), 68 (ghxss): near-singular model (cond(f_0 + f_+ g_y) = 7e13, " *
            "|ghx| 6e7, |ghxx| 3e14); MATLAB arm64 vs x86_64 differ by up to 16 (relative) at order 3"
    end
    # Garcia-Cicco et al. (2010): orders 1 and 2 pass since LinearRationalExpectations 0.5.10-DEV builds the QZ
    # pencil in MATLAB's layout (4.6e-11 and 7.1e-10); order 3 passes (1.3e-10; 5.5e-8 in ghxxu before) since
    # the first order of order 3 is the k-order solver's (korder_first_order.jl), as in MATLAB. Against M4
    # MATLAB over all entries 9.5e-10 is left in ghxxx, born in the order-3 step (diagnose/ho3.jl): the
    # smallest margin of the cases that pass since then. On arm64 under Julia 1.13 (1.13.6, with or without bounds checking; measured 2026-12-29) order 3
    # is 1.6e-8 from the fixture (ghuuu; ghx 1.4e-9), where Julia 1.12.5 on the same machine gives 1.3e-10 and x86_64 under Julia 1.13.2 and 1.10
    # 5.1e-11; orders 1 and 2 pass there (1.3e-11, 2.0e-10). Outside MATLAB's measured noise too (fixtures/noise: ghx moves by 1.3e-11), so not listed
    # as ill conditioned. Localised (README.md): Julia 1.13 rounds x^(-3) differently on arm64, two entries of the Jacobian move by 1 and 2 ulp, and
    # the QZ iteration (dhgeqz) then gives the other of its two outcomes: a ghx 7.5e-12 from the exact solution, where Julia 1.12.5's and the
    # fixture's are both 1.4e-9 from it. The case passed by sharing MATLAB's rounding error, and misses by not having it
    if Sys.ARCH == :aarch64 && VERSION >= v"1.13"
        SW_KNOWN[("GarciaCicco_et_al_2010__GarciaCicco_et_al_2010", 3)] =
            "gap 1.6e-8 (ghuuu; ghx 1.4e-9) on arm64 under Julia 1.13; $tol: 9.9e-9 in ghx"
    end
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

# Cases listed as ill conditioned: compared with the measured-noise criterion when their noise fixture
# fixtures/noise/<id>.csv exists and measured the case (a case of SW_KNOWN must then pass it; one that fails
# it stays a genuine open item: take it out of this list, keep it in SW_KNOWN with the gap and the move);
# otherwise as before (SW_KNOWN: @test_broken; else the plain tolerance). At order 3 MATLAB's solution does
# not repeat itself bit for bit (README.md): there the move is measured from the committed fixture value
# (noise_status ok_fixture_base, decided 2026-12-22), with the same criterion.
# Moves measured 2026-12-22 on the Mac Pro (run_matlab_noise.sh, fixtures/noise/), and the outcome with
# Julia 1.13.2 on that machine and Julia 1.12.5 on the Apple M4:
# - inside MATLAB's measured noise on both, listed: Kiyotaki-Moore (1997) at orders 1 and 2,
#   Guerrieri-Iacoviello (2015) at order 3 (plain gaps 9.7e-11 and 5.9e-10);
# - outside it, taken out of the list and kept in SW_KNOWN as genuine open items: Caldara et al. (2012)
#   at orders 1 and 2 (just inside on the Mac Pro, ghx gap 9.6e-10 against a bound of 1.0e-9, and outside
#   on the M4, ghx 9.1e-9), Kiyotaki-Moore at order 3. Caldara et al. and Garcia-Cicco et al. (2010) at
#   order 3 were outside it too (ghx 3.2e-9 and 1.07e-9 where the moves are 2.5e-12 and 1.3e-12, ghxxu
#   5.7e-8) until 2026-12-23: MATLAB's order 3 is built on the first order of its k-order solver, not on
#   dyn_first_order_solver.m's; with that algorithm (korder_first_order.jl) both pass the plain tolerance;
# - Andreasen (2012) at order 3 is measured but not run (SW_SKIP).
# Guerrieri and Iacoviello (2015) at order 3: on Julia 1.10 on x86_64 (2013 Mac Pro, Julia 1.10.12) its
# ghxxx is just above the plain tolerance (2.5e-9), where the same machine with Julia 1.13.2 gives 9.7e-11
# and the Apple M4 with Julia 1.12.5 gives 5.9e-10: inside MATLAB's measured noise on all three (it was
# @test_broken on Julia 1.10 on x86_64 until the move was measured). (Jermann (1998) at order 3 was
# @test_broken there too, 1.1e-9, until LinearRationalExpectations 0.5.10-DEV: 2.7e-10 since.)
const SW_ILL_CONDITIONED = Set{Tuple{String, Int}}(vcat(
    [("Kiyotaki_Moore_1997__Kiyotaki_Moore_1997", K) for K in 1:2],
    [("Andreasen_2012__Andreasen_2012_rare_disasters", 3),
     ("Guerrieri_Iacoviello_2015__Guerrieri_Iacoviello_2015_nk", 3)]))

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

# noise fixture of one model (make_noise.m): case => Dict("noise_status" => text, "<field>.<kind>" => values)
function sw_noise(id)
    file = joinpath(SW_DIR, "fixtures", "noise", "$id.csv")
    isfile(file) || return nothing
    nz = Dict{String, Dict{String, Any}}()
    for l in eachline(file)
        (startswith(l, "#") || startswith(l, "case,field")) && continue
        f = split(l, ',')
        c = get!(nz, String(f[1]), Dict{String, Any}())
        if f[2] == "noise_status"
            c["noise_status"] = join(f[3:end], ',')
        else
            c["$(f[2]).$(f[3])"] = sw_num.(f[4:end])
        end
    end
    return nz
end

# compares one listed case with the measured-noise criterion; entry by entry, the plain bound of
# sw_compare plus 10 move. Prints one audit line per compared quantity. Returns (ok, listable, what)
function sw_compare_noise(dr, ctx, c, nz, label)
    what = String[]
    morder = haskey(c, "ghxxx.dims") ? 3 : haskey(c, "ghxx.dims") ? 2 : 1
    dr.order != morder && push!(what, "order $(dr.order) vs $(morder)")
    String.(Dynare.get_endogenous(ctx.symboltable)) == c["endo_names"] || push!(what, "endogenous variables differ")
    dr.order_var == Int.(c["order_var"]) || push!(what, "order_var differs")
    dr.state_var == Int.(c["state_var"]) || push!(what, "state_var differs")
    isempty(what) || return false, false, join(what, "; ")
    ok = true
    listable = false
    r = measured_noise_check("$label ys", dr.ys, c["ys"], get(nz, "ys.move", Float64[]))
    ok &= r.ok; listable |= r.listable
    r.ok || push!(what, "ys")
    for f in SW_FIELDS
        haskey(c, "$f.dims") || continue
        A = getfield(dr, Symbol(f))
        dims = Int.(c["$f.dims"])
        sz = A isa AbstractVector ? (length(A), 1) : size(A)
        if isempty(A) || prod(sz) != prod(dims) || sz[1] != dims[1]
            push!(what, "$f size $(sz) vs $(Tuple(dims))")
            ok = false
            continue
        end
        v = vec(A)
        s = Int(only(c["$f.stride"]))
        r = measured_noise_check("$label $f", v[1:s:end], c["$f.values"], get(nz, "$f.values_move", Float64[]))
        sm = c["$f.summary"]   # sum, sum of |.|, max |.|: the plain bounds of sw_compare
        plain_sum = SW_TOL * (length(v) + sm[2])
        rs = measured_noise_check("$label $f summary", [sum(v), sum(abs, v), maximum(abs, v)], sm,
                                  get(nz, "$f.summary_move", Float64[]);
                                  plain = [plain_sum, plain_sum, SW_TOL * max(1.0, abs(sm[3]))])
        ok &= r.ok && rs.ok
        listable |= r.listable || rs.listable
        (r.ok && rs.ok) || push!(what, f)
    end
    return ok, listable, join(what, "; ")
end

const SW_RESULTS = Vector{NTuple{4, String}}()   # id, case, outcome, detail

@testset "DSGE_mod decision-rule sweep (MATLAB Dynare 7.2)" begin
    for id in sw_models()
        fx = sw_fixture(id)
        if fx === nothing
            push!(SW_RESULTS, (id, "-", "no fixture", ""))
            continue
        end
        nz = sw_noise(id)
        if nz !== nothing
            # MATLAB's results differ in the last bits between platforms: the noise must come from the
            # machine of the fixture (make_noise.m checks its base solve against the fixture bit for bit)
            @test measured_noise_machine(joinpath(SW_DIR, "fixtures", "noise", "$id.csv")) ==
                  measured_noise_machine(joinpath(SW_DIR, "fixtures", "$id.csv"))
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
                if (id, K) in SW_ILL_CONDITIONED
                    cn = nz === nothing ? nothing : get(nz, case, nothing)
                    if cn === nothing
                        println("  $id $case: listed as ill conditioned, but its move is not measured ",
                                "(fixtures/noise/$id.csv, run_matlab_noise.sh): plain comparison")
                    elseif !(get(cn, "noise_status", "") in ("ok", "ok_fixture_base"))
                        println("  $id $case: listed as ill conditioned, but MATLAB's noise run failed: ",
                                get(cn, "noise_status", "no status"), "; plain comparison")
                    else
                        # the measured-noise criterion replaces the plain comparison (and SW_KNOWN).
                        # ok_fixture_base (order 3): MATLAB's solution does not repeat itself bit for bit, so
                        # the move was measured from the committed fixture value (same criterion); the
                        # largest |re-solve - fixture| of 4 unperturbed re-solves is printed, not used
                        fixture_base = cn["noise_status"] == "ok_fixture_base"
                        okn, listable, whatn = err === nothing ? sw_compare_noise(dr, ctx, c, cn, "$id $case" * (fixture_base ? " (base = fixture)" : "")) :
                                                                 (false, false, "Dynare.jl error: " * err)
                        outcome = okn ? "noise" : "FAIL"
                        largest_repeat = maximum((maximum(v; init = 0.0) for (k, v) in cn if endswith(k, "repeat")); init = 0.0)
                        @printf("  %-60s %-3s %-5s gap %.1e (plain) %s%s%s\n", id, case, outcome, g, what,
                                fixture_base ? @sprintf("; base = fixture, MATLAB does not repeat itself (largest repeat %.1e)", largest_repeat) : "",
                                okn ? "" : "; out of the measured noise: " * whatn)
                        push!(SW_RESULTS, (id, case, outcome, okn ? @sprintf("%.1e within the measured noise", g) : whatn))
                        @test listable    # 10 move exceeds the plain bound somewhere: the case may be listed
                        @test okn
                        continue
                    end
                end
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
