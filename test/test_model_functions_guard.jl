# The generated functions of a model (DFunctions.SparseDynamicG1!, ..., steady_state!) are globals
# of Dynare.jl, those of the last .mod file run. A context kept from an earlier .mod file must still
# evaluate its own model's functions: ensure_model_functions! loads them again when needed (see its
# docstring). The references are Dynare.jl's own values, computed before another model is loaded;
# every later evaluation must give the same bits. Models: Smets and Wouters (2007)
# (test/parity/sw2007/sw2007_default.mod) and NKM with the piecewise Kalman filter
# (test/parity/occbin_nkm/nkm_pkf.mod), both without their estimation command, and a small AR(1)
# model for the stale and deleted-files cases.
using Dynare
using CSV
using Test

const GUARD_SW2007_DIR = joinpath(@__DIR__, "parity", "sw2007")
const GUARD_NKM_DIR = joinpath(@__DIR__, "parity", "occbin_nkm")

# copies `files` of `src` to `dir`, strips the estimation command of `modfile` and runs it
function guard_run_without_estimation(src, dir, modfile, files)
    mkpath(dir)
    for f in files
        cp(joinpath(src, f), joinpath(dir, f))
    end
    path = joinpath(dir, modfile)
    mod = read(path, String)
    stripped = replace(mod, r"estimation\([^;]*\);" => "")
    @assert stripped != mod
    write(path, stripped)
    return cd(() -> dynare(path, "stoponerror"), dir)
end

const GUARD_AR1 = """
var y;
varexo e;
parameters rho;
rho = 0.5;
model;
y = rho*y(-1) + COEF*e;
end;
steady_state_model;
y = 0;
end;
shocks;
var e; stderr 1;
end;
"""

guard_run_ar1(dir, coef) = (mkpath(dir); write(joinpath(dir, "ar1.mod"), replace(GUARD_AR1, "COEF" => coef));
                            cd(() -> dynare(joinpath(dir, "ar1.mod"), "stoponerror"), dir))

guard_error_message(f) = try
    f()
    nothing
catch e
    e
end

@testset "Generated functions of several contexts" begin
    D = Dynare
    fingerprint(c) = c.workspaces[:model_functions].fingerprint
    loaded() = D.DFunctions.loaded_fingerprint[]
    stoch_options = D.StochSimulOptions(Dict{String, Any}("irf" => 0, "noprint" => true, "nograph" => true))
    mktempdir() do tmp
        # ------------------------------------------------------------------------------------------
        # Smets and Wouters (2007): log likelihood at the mode-file point, first-order decision rule
        sw = guard_run_without_estimation(GUARD_SW2007_DIR, joinpath(tmp, "sw"), "sw2007_default.mod",
                                          ["sw2007_common.inc", "sw2007_default.mod", "usmodel_data.csv"])
        @test sw.workspaces[:model_functions] isa D.DFunctions.ModelFunctionsKey
        @test loaded() == fingerprint(sw)
        sw_varobs = sw.work.observed_variables
        sw_obs = D.get_transposed_data!(sw, joinpath(tmp, "sw", "usmodel_data.csv"), D.EstimationOptions().data,
                                        sw_varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 230)
        fp = CSV.File(joinpath(GUARD_SW2007_DIR, "fixtures_points.csv"); comment = "#", stringtype = String,
                      types = Dict(:value => Float64))
        sw_names = D.matlab_parameter_name.(D.get_parameter_names(sw.work.estimated_parameters))
        θsw = [only(r.value for r in fp if r.point == "mode_file" && r.name == n) for n in sw_names]
        sw_start = D.mode_search_steady_state_start(sw)
        sw_loglik(c, ssws) = (D.reset_steady_state_start!(c, sw_start); D.loglikelihood(θsw, c, sw_obs, ssws))
        function sw_rule(c)
            D.reset_steady_state_start!(c, sw_start)
            D.stoch_simul_core!(c, D.DynamicWs(c), stoch_options)
            return copy(c.results.model_results[1].linearrationalexpectations.g1)
        end
        sw_ssws = D.SSWs(sw, sw_obs, sw_varobs)
        sw_lik_ref = sw_loglik(sw, sw_ssws)
        sw_rule_ref = sw_rule(sw)
        @test isfinite(sw_lik_ref)
        # the references are reproducible while SW2007's functions are loaded
        @test sw_loglik(sw, sw_ssws) === sw_lik_ref
        @test sw_rule(sw) == sw_rule_ref

        # ------------------------------------------------------------------------------------------
        # NKM: the PKF log likelihood at the prior mean
        nkm = guard_run_without_estimation(GUARD_NKM_DIR, joinpath(tmp, "nkm"), "nkm_pkf.mod",
                                           ["NKM_common.inc", "nkm_data.csv", "nkm_pkf.mod"])
        @test loaded() == fingerprint(nkm)
        @test fingerprint(nkm) != fingerprint(sw)
        nkm_obs = D.get_transposed_data!(nkm, joinpath(tmp, "nkm", "nkm_data.csv"), D.EstimationOptions().data,
                                         nkm.work.observed_variables, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
        fx = CSV.File(joinpath(GUARD_NKM_DIR, "fixtures.csv"); comment = "#", stringtype = String)
        θnkm = [only(r.value for r in fx if coalesce(r.point, "") == "prior_mean" && r.quantity == "param" &&
                     coalesce(r.name, "") == n) for n in D.get_parameter_names(nkm.work.estimated_parameters)]
        nkm_start = D.mode_search_steady_state_start(nkm)
        nkm_loglik(c) = (D.reset_steady_state_start!(c, nkm_start); D.occbin_pkf_loglikelihood(θnkm, c, nkm_obs))
        nkm_lik_ref = nkm_loglik(nkm)
        @test isfinite(nkm_lik_ref)
        @test nkm_loglik(nkm) === nkm_lik_ref

        @testset "alternating contexts" begin
            # NKM's functions are loaded: SW2007's context loads its own again
            @test loaded() == fingerprint(nkm)
            @test sw_loglik(sw, sw_ssws) === sw_lik_ref
            @test loaded() == fingerprint(sw)
            @test nkm_loglik(nkm) === nkm_lik_ref
            @test loaded() == fingerprint(nkm)
            # stoch_simul_core! reloads them inside the call: the reloaded functions are those called
            @test sw_rule(sw) == sw_rule_ref
            @test nkm_loglik(nkm) === nkm_lik_ref
            # the log posterior density object (whose errors are otherwise turned into -Inf)
            p = D.DSGELogPosteriorDensity(sw, sw_obs, sw_varobs)
            D.reset_steady_state_start!(sw, sw_start)
            @test p(θsw) === D.logpriordensity(θsw, sw.work.estimated_parameters) + sw_lik_ref
        end

        @testset "copies on two tasks" begin
            sw_copies = [deepcopy(sw) for _ in 1:2]
            nkm_copies = [deepcopy(nkm) for _ in 1:2]
            @test all(fingerprint(c) == fingerprint(sw) for c in sw_copies)
            # the parallel entry points ensure the functions once before their tasks start
            for (copies, ref, f) in ((sw_copies, sw_lik_ref, c -> sw_loglik(c, D.SSWs(c, sw_obs, sw_varobs))),
                                     (nkm_copies, nkm_lik_ref, nkm_loglik))
                D.ensure_model_functions!(copies[1])
                values = D.with_model_functions_frozen() do
                    tasks = [Threads.@spawn(f(c)) for c in copies]
                    fetch.(tasks)
                end
                @test all(v === ref for v in values)
            end
            # NKM's functions are loaded: a copy of SW2007 can't load its own inside a parallel region
            @test loaded() == fingerprint(nkm)
            e = guard_error_message(() -> D.with_model_functions_frozen(() -> sw_loglik(sw_copies[1], sw_ssws)))
            @test e isa D.ModelFunctionsError
            @test occursin("parallel", sprint(showerror, e))
            # ... nor through the log posterior density, which turns other errors into -Inf
            p = D.DSGELogPosteriorDensity(sw_copies[2], sw_obs, sw_varobs)
            e = guard_error_message(() -> D.with_model_functions_frozen(() -> p(θsw)))
            @test e isa D.ModelFunctionsError
            @test loaded() == fingerprint(nkm)
            @test D.DFunctions.parallel_regions[] == 0
            # outside the region the copy works
            @test sw_loglik(sw_copies[1], sw_ssws) === sw_lik_ref
        end

        @testset "saved context" begin
            file = joinpath(tmp, "sw_context.jls")
            D.serialize(file, sw)
            saved = D.deserialize(file)
            @test nkm_loglik(nkm) === nkm_lik_ref
            @test sw_loglik(saved, D.SSWs(saved, sw_obs, sw_varobs)) === sw_lik_ref
            @test sw_rule(saved) == sw_rule_ref
        end

        @testset "context without the key" begin
            c = deepcopy(sw)
            delete!(c.workspaces, :model_functions)
            @test nkm_loglik(nkm) === nkm_lik_ref
            # left alone: nothing is loaded for it
            D.ensure_model_functions!(c)
            @test loaded() == fingerprint(nkm)
        end

        @testset "stale context of a .mod file run again" begin
            dir = joinpath(tmp, "ar1")
            old = guard_run_ar1(dir, "1")
            # the same file run again unchanged: the same functions (no reload, no error)
            same = guard_run_ar1(dir, "1")
            @test fingerprint(same) == fingerprint(old)
            # after a change of an equation, the files on disk are the new model's
            new = guard_run_ar1(dir, "0.5")
            @test fingerprint(new) != fingerprint(old)
            @test nkm_loglik(nkm) === nkm_lik_ref
            for f in (() -> D.ensure_model_functions!(old),
                      () -> D.stoch_simul_core!(old, D.DynamicWs(old), stoch_options),
                      () -> D.compute_steady_state!(old))
                e = guard_error_message(f)
                @test e isa D.ModelFunctionsError
                @test occursin("stale", sprint(showerror, e))
            end
            # NKM's functions are still loaded (nothing was replaced)
            @test loaded() == fingerprint(nkm)
            D.stoch_simul_core!(new, D.DynamicWs(new), stoch_options)
            @test new.results.model_results[1].linearrationalexpectations.g1_2[1, 1] == 0.5
            @test loaded() == fingerprint(new)
        end

        @testset "generated files deleted" begin
            dir = joinpath(tmp, "ar1_deleted")
            c = guard_run_ar1(dir, "2")
            @test nkm_loglik(nkm) === nkm_lik_ref
            # one file deleted
            rm(joinpath(dir, "ar1", "model", "julia", "SparseDynamicG1!.jl"))
            e = guard_error_message(() -> D.stoch_simul_core!(c, D.DynamicWs(c), stoch_options))
            @test e isa D.ModelFunctionsError
            @test occursin("deleted", sprint(showerror, e))
            # all of them
            rm(joinpath(dir, "ar1", "model"); recursive = true)
            for f in (() -> D.stoch_simul_core!(c, D.DynamicWs(c), stoch_options),
                      () -> D.compute_steady_state!(c))
                e = guard_error_message(f)
                @test e isa D.ModelFunctionsError
                @test occursin("gone", sprint(showerror, e))
            end
            @test loaded() == fingerprint(nkm)
            # the other contexts are unaffected
            @test sw_loglik(sw, sw_ssws) === sw_lik_ref
            @test nkm_loglik(nkm) === nkm_lik_ref
        end
    end
end
