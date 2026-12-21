# Parity test: `conditional_forecast_paths` and `conditional_forecast` against MATLAB Dynare 7.2
# (fixtures, models and MATLAB's behaviour: README.md here).
#
# The forecasts are means and order statistics over random replications. MATLAB recorded its
# standard normal draws (fixtures_cf_draws.csv); each .mod is run unchanged (with Julia's own draws:
# checked for the constrained paths and the structure), then the command is run again on the same
# context with MATLAB's draws, and every object is compared with tolerance
# |Julia - MATLAB| <= 1e-9 max(1, |MATLAB|); names, positions and titles exactly.
# `plot_conditional_forecast` is run once (it only plots).
using Dynare
using Test
using Dynare.Printf: @printf
import Dynare.JSON

const CF_DIR = @__DIR__
const CF_TOL = 1e-9

cf_gap(j, m) = j == m ? 0.0 : abs(j - m) / max(1.0, abs(m))
cf_gap(j::AbstractVector, m::AbstractVector) = length(j) == length(m) ? maximum(cf_gap.(j, m); init = 0.0) : Inf
cf_num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)

const CF_FX = let d = Dict{Tuple{String,String,String}, Vector{Float64}}()
    for l in eachline(joinpath(CF_DIR, "fixtures_cf.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        d[(f[1], f[2], f[3])] = [cf_num(strip(x)) for x in f[4:end] if !isempty(strip(x))]
    end
    d
end
const CF_INFO = let d = Dict{Tuple{String,String,String}, String}()
    for l in eachline(joinpath(CF_DIR, "fixtures_cf_info.csv"))
        (startswith(l, "#") || startswith(l, "run,kind")) && continue
        f = split(l, ','; limit = 4)
        d[(f[1], f[2], f[3])] = length(f) == 4 ? String(f[4]) : ""
    end
    d
end
# key => (cond = [draws of replication b], uncond = [...]), each a vector (column-major)
const CF_DRAWS = let d = Dict{String, Tuple{Vector{Vector{Float64}}, Vector{Vector{Float64}}}}()
    for l in eachline(joinpath(CF_DIR, "fixtures_cf_draws.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        v = get!(d, String(f[1]), (Vector{Vector{Float64}}(), Vector{Vector{Float64}}()))
        loop = parse(Int, f[2])
        @assert parse(Int, f[3]) == length(v[loop]) + 1
        push!(v[loop], [cf_num(x) for x in f[4:end]])
    end
    d
end
cf_info(run, kind, name) = CF_INFO[(run, kind, name)]

const CF_TMP = mktempdir()
let
    for f in readdir(CF_DIR)
        (endswith(f, ".mod") || endswith(f, ".inc")) && cp(joinpath(CF_DIR, f), joinpath(CF_TMP, f))
    end
    P = joinpath(CF_DIR, "..")
    for f in (joinpath(P, "sw2007", "sw2007_common.inc"), joinpath(P, "sw2007", "usmodel_data.csv"),
              joinpath(P, "sw2007", "usmodel_mode.mat"), joinpath(P, "fs2000_likelihood", "fs2000_data.csv"),
              joinpath(P, "mode_file", "fs2000_rho005_mode.mat"))
        cp(f, joinpath(CF_TMP, basename(f)); force = true)
    end
end

function cf_run(case)
    try
        ctx = redirect_stdout(devnull) do
            cd(() -> dynare(joinpath(CF_TMP, case * ".mod"), "stoponerror"), CF_TMP)
        end
        return ctx, nothing
    catch e
        return nothing, sprint(showerror, e)
    end
end

cf_statement(case, name) =
    only(s for s in JSON.parsefile(joinpath(CF_TMP, case, "model", "json", "modfile.json"); dicttype = Dict{String, Any})["statements"]
         if s["statementName"] == name)

function cf_report(case, what, g)
    @printf("  %-20s %-32s gap %.1e\n", case, what, g)
    return g
end

const CF_CASES = ("fs_cf_cal", "fs_cf_cal_conf", "fs_cf_cal_default", "fs_cf_cal_two", "fs_cf_cal_histval",
                  "fs_cf_est", "fs_cf_est_calib", "sw_cf_cal", "sw_cf_est", "sw_cf_est_two")

@testset "conditional_forecast (MATLAB Dynare 7.2 parity)" begin
    D = Dynare
    for case in CF_CASES
        @testset "$case" begin
            ctx, err = cf_run(case)
            @test err === nothing
            if err !== nothing
                println(case, ": ", first(err, 400))
            else
                endo = D.get_endogenous(ctx.symboltable)
                # the block
                cfp = ctx.workspaces[:conditional_forecast_paths]
                @test cfp.indices == parse.(Int, split(cf_info(case, "constrained_vars", "index_in_M_.endo_names")))
                for (i, v) in enumerate(cfp.variables)
                    m = cf_num.(split(cf_info(case, "constrained_path", v), ','))
                    @test isequal(cfp.paths[i, 1:length(m)], m) && all(isnan, cfp.paths[i, length(m)+1:end])
                end
                fr = D.conditional_forecast_results(ctx)
                @test fr.instruments == split(cf_info(case, "instruments", "names"))
                @test fr.controlled_variables == parse.(Int, split(cf_info(case, "controlled_variables", "order_var_positions")))
                @test fr.graph_title == cf_info(case, "graph", "title")
                # the constrained variables follow their paths (Julia's draws)
                g = 0.0
                for (i, v) in enumerate(cfp.variables), t in axes(cfp.paths, 2)
                    isfinite(cfp.paths[i, t]) && (g = max(g, abs(fr.cond_mean[v][1 + t] - cfp.paths[i, t])))
                end
                @test cf_report(case, "constrained paths (Julia draws)", g) <= 1e-12
                # replay with MATLAB's draws
                st = cf_statement(case, "conditional_forecast")
                nx = ctx.models[1].exogenous_nbr
                periods = parse(Int, cf_info(case, "option", "periods"))
                replic = parse(Int, cf_info(case, "option", "replic"))
                cond, uncond = CF_DRAWS["$(nx)x$(periods)x$(replic)"]
                draws = (cond = [reshape(z, nx, periods) for z in cond], uncond = [reshape(z, nx, periods) for z in uncond])
                fr = redirect_stdout(devnull) do
                    D.conditional_forecast!(ctx, st; draws = draws)
                end
                for (obj, field, row) in (("cond.Mean", :cond_mean, 0), ("cond.ci_lo", :cond_ci, 1), ("cond.ci_hi", :cond_ci, 2),
                                          ("uncond.Mean", :uncond_mean, 0), ("uncond.ci_lo", :uncond_ci, 1),
                                          ("uncond.ci_hi", :uncond_ci, 2))
                    g = 0.0
                    n = 0
                    for v in endo
                        x = getfield(fr, field)[v]
                        g = max(g, cf_gap(row == 0 ? x : x[row, :], CF_FX[(case, obj, v)]))
                        n += 1
                    end
                    @test n == count(k -> k[1] == case && k[2] == obj, keys(CF_FX))
                    @test cf_report(case, obj, g) <= CF_TOL
                end
                for (obj, field, row) in (("controlled_exo.Mean", :controlled_exo_mean, 0),
                                          ("controlled_exo.ci_lo", :controlled_exo_ci, 1),
                                          ("controlled_exo.ci_hi", :controlled_exo_ci, 2))
                    g = 0.0
                    for e in fr.instruments
                        x = getfield(fr, field)[e]
                        g = max(g, cf_gap(row == 0 ? x : x[row, :], CF_FX[(case, obj, e)]))
                    end
                    @test cf_report(case, obj, g) <= CF_TOL
                end
            end
        end
    end
    @testset "plot_conditional_forecast and errors" begin
        ctx, err = cf_run("fs_cf_cal")
        @test err === nothing
        if err === nothing
            redirect_stdout(devnull) do
                D.plot_conditional_forecast!(ctx, Dict{String,Any}("periods" => 5, "symbol_list" => ["gy_obs", "c"]); nodisplay = true)
            end
            @test isfile(joinpath(CF_TMP, "fs_cf_cal", "graphs", "Conditional_forecast_Calibration_gy_obs.png"))
            st = cf_statement("fs_cf_cal", "conditional_forecast")
            bad = deepcopy(st)
            bad["options"]["controlled_varexo"]["symbol_list"] = ["e_a", "e_m"]
            msg = try D.conditional_forecast!(ctx, bad); "" catch e; sprint(showerror, e) end
            @test occursin("number of constrained variables doesn't match the number of controlled shocks", msg)
            bad["options"]["foo"] = 1
            msg = try D.conditional_forecast!(ctx, bad); "" catch e; sprint(showerror, e) end
            @test occursin("option foo is not supported", msg)
        end
    end
end
