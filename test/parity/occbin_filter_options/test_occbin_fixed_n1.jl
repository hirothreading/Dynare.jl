# Parity test: the variances of the OccBin smoother with diffuse periods (estimation with diffuse_filter,
# smoothed_state_uncertainty and a unit root) against MATLAB Dynare 7.2 with the N_1 line of
# missing_DiffuseKalmanSmootherH3_Z.m corrected (../_common/use_fixed_diffuse_smoother72.m): stock MATLAB's are wrong in the
# diffuse periods with an observation with Finf = 0, and in period 0. Dynare.jl: occbin_diffuse_backward!
# (src/occbin/diffuse.jl). Fixtures and how to regenerate them: README.md here, "The variances with the corrected N_1 line".
# Tolerance: |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|) for every number.
using Dynare
using CSV
using Dynare.Printf: @printf
using Test

const OFN_DIR = @__DIR__
const OFN_TOL = 1e-9
const OFN_INPUTS = [joinpath(OFN_DIR, "..", "occbin_nkm", "full_7.2", "NKM_mh_mode_saved.mat"), joinpath(OFN_DIR, "nkm_rw.inc"),
                    (joinpath(OFN_DIR, "occopt_rw_$d.csv") for d in ("full", "late", "start", "gap"))...]

ofn_gap(j, m) = abs(j - m) / max(1, abs(m))

# name => lines of the .mod file (`skip`: lines before it) of each '=== name | description' section
function ofn_cases(file, skip)
    cases = Pair{String, Vector{String}}[]
    for l in eachline(joinpath(OFN_DIR, file))
        if startswith(l, "===")
            push!(cases, strip(split(l[4:end], "|")[1]) => String[])
        elseif !startswith(l, "#") && !isempty(strip(l))
            push!(cases[end].second, l)
        end
    end
    return [name => lines[(1 + skip):end] for (name, lines) in cases]
end

function ofn_run(name, lines)
    mktempdir() do tmp
        foreach(f -> cp(f, joinpath(tmp, basename(f))), OFN_INPUTS)
        write(joinpath(tmp, name * ".mod"), join(lines, "\n") * "\n")
        redirect_stdout(() -> cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp), devnull)
    end
end

@testset "OccBin smoother with diffuse periods: variances (MATLAB Dynare 7.2, N_1 line corrected)" begin
    # (case, variant) => [(object, variable, values)]
    fx = Dict{NTuple{2, String}, Vector{Tuple{String, String, Vector{Float64}}}}()
    for l in eachline(joinpath(OFN_DIR, "fixtures_fixed_n1.csv"))
        startswith(l, "#") && continue
        f = String.(split(l, ','))
        push!(get!(fx, (f[1], f[2]), []), (f[3], f[4], parse.(Float64, f[5:end])))
    end
    status = Dict((String(r.case), String(r.quantity)) => Float64(r.value)
                  for r in CSV.File(joinpath(OFN_DIR, "fixtures_fixed_n1_status.csv"); comment = "#"))
    committed = CSV.File(joinpath(OFN_DIR, "fixtures_smoother.csv"); comment = "#", stringtype = String, missingstring = "")
    cases = Dict([ofn_cases("cases_smoother.txt", 1); ofn_cases("cases_fixed_n1.txt", 0)])
    names = sort(unique(first.(keys(fx))))
    # the runs of cases_smoother.txt that the correction can reach, and those of cases_fixed_n1.txt
    reached(lines) = any(contains("nkm_rw.inc"), lines) && any(l -> contains(l, "diffuse_filter") && contains(l, "smoothed_state_uncertainty"), lines)
    @test names == sort([n for (n, l) in cases if reached(l)])
    @test sum(status[(n, "changed")] for n in names) > 0
    largest = Dict("variances" => 0.0, "series" => 0.0)
    @testset "$name" for name in names
        # MATLAB: the correction moves no series and no regime; the stock variances and the series of the corrected run are
        # the numbers of fixtures_smoother.csv, bit for bit
        @test status[(name, "series_moved")] == 0
        @test status[(name, "regimes_equal")] == 1
        for (object, var, m) in [filter(x -> x[1] == "variance", fx[(name, "stock")]); filter(x -> !(x[1] in ("variance", "covariance")), fx[(name, "fixed")])]
            quantity, step = startswith(object, "filtered") ? ("filtered", parse(Int, object[9:end])) : (object, 0)
            rows = [r for r in committed if r.case == name && r.quantity == quantity && r.step == step]
            isempty(rows) || !hasproperty(first(rows), Symbol(var)) ||
                @test isequal(m, [coalesce(getproperty(r, Symbol(var)), NaN) for r in rows])
        end

        context = ofn_run("n_" * name, cases[name])
        s = context.results.model_results[1].estimation.smoother
        V0 = context.results.model_results[1].occbin.smoother.initial_state_uncertainty
        endo(v) = findfirst(==(String(v)), s.endogenous_names)
        gaps = Dict{String, Float64}()
        for (object, var, m) in fx[(name, "fixed")]
            j = if object == "covariance"
                a, b = endo.(split(var, ':'))
                [V0[a, b]; s.state_uncertainty[a, b, 1:(length(m) - 1)]]
            elseif object == "variance"
                s.state_uncertainty[endo(var), endo(var), :]
            elseif object == "smoothed"
                endo(var) === nothing ? s.smoothed_shocks[:, findfirst(==(var), s.exogenous_names)] : s.smoothed_variables[:, endo(var)]
            elseif object == "updated"
                s.updated_variables[:, endo(var)]
            else
                s.filtered_variables_k_step_ahead[findfirst(==(parse(Int, object[9:end])), s.filter_step_ahead), endo(var), :]
            end
            @test length(j) == length(m)
            length(j) == length(m) || continue
            g = maximum(isequal(x, y) ? 0.0 : ofn_gap(x, y) for (x, y) in zip(j, m))
            gaps[object] = max(get(gaps, object, 0.0), isnan(g) ? Inf : g)
        end
        println("  $name: ", join(["$o $(round(g, sigdigits = 2))" for (o, g) in sort!(collect(gaps))], ", "),
                "; stock MATLAB: $(Int(status[(name, "changed")])) elements wrong, by up to $(round(status[(name, "largest_change")], sigdigits = 2))")
        for (o, g) in gaps
            @test g <= OFN_TOL
            k = o in ("covariance", "variance") ? "variances" : "series"
            largest[k] = max(largest[k], g)
        end
    end
    @printf("  largest gap with the corrected MATLAB: %.1e (variances), %.1e (series)\n", largest["variances"], largest["series"])
end
