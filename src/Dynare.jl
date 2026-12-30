module Dynare

using Reexport
@reexport using ExtendedDates

using LoggingExtras
using NLsolve
using NonlinearSolve
using Parameters
using Printf
using SparseArrays
using Tasmanian

Base.@kwdef struct CommandLineOptions
    compilemodule::Bool = true
    stoponerror::Bool = false
    usetmpterms::Bool = false
end

using LinearRationalExpectations
const LRE = LinearRationalExpectations

using KalmanFilterTools
using KOrderPerturbations

include("logging.jl")
include("blas_library.jl")
include("utils.jl")
include("dynare_functions.jl")
include("global/types.jl")
include("occbin/types.jl")
include("dynare_containers.jl")
include("accessors.jl")
export forecast, irf, simulation, smoother 
include("model.jl")
export get_abc, get_de
include("symboltable.jl")
include("data.jl")
include("distributions/distribution_parameters.jl")
include("initialization.jl")
include("deterministic_trends.jl")
include("DynareParser.jl")
export parser
include("preprocessor_json.jl")
include("DynarePreprocessor.jl")
export dynare_preprocess
include("dynare_nonlinear_solvers.jl")
include("steady_state/SteadyState.jl")
export steadystate!
include("dynare_table.jl")
export round
include("reporting/report.jl")
export Report, add_graph!, add_model!, add_page!, add_paragraph!, add_table! 
include("graphics.jl")
export plot_forecast, plot_recursive_forecast
include("filters/kalman/kalman.jl")
include("calib_smoother.jl")
include("shock_decomposition.jl")
export smoother
include("perturbations.jl")
include("varexo_det_order2.jl")
include("korder_first_order.jl")
include("optimal_policy.jl")
include("discretionary_policy.jl")
export localapproximation!
# traits used for PathSolver extension
abstract type NonLinearSolver end
struct PathNLS <: NonLinearSolver end
struct DefaultNLS <: NonLinearSolver end

include("perfectforesight/perfectforesight.jl")
include("check.jl")
include("check_model.jl")
include("resid.jl")
include("model_info.jl")
include("extended_path.jl")
export perfect_foresight!, scenario!
include("estimation/priorprediction.jl")
export priorprediction
include("simulations.jl")
include("occbin/constraints.jl")
include("occbin/solver.jl")
include("occbin/occbin.jl")
include("estimation/initial_variance.jl")
include("occbin/pkf.jl")
include("occbin/diffuse.jl")
include("occbin/ivf.jl")
include("occbin/smoother.jl")
include("occbin/graph.jl")
include("estimation/estimation.jl")
include("estimation/cmaes.jl")
include("estimation/mcmc_diagnostics.jl")
include("estimation/posterior_graphs.jl")
export covariance, mode_compute!, output_MCMCChains, plot_MCMCChains, plot_priors 
export plot_prior_posterior, prior!, rwmh_compute!, sms_compute!
export calibsmoother!
include("forecast.jl") 
include("estimation/posterior_graphs2.jl")
include("occbin/smoother_plots.jl")
include("conditional_forecast.jl")
include("small_commands.jl")
include("latex_write.jl")
include("osr.jl")
include("bvar.jl")
include("params_derivs.jl")
include("mom/mom.jl")
include("identification/identification.jl")
include("gsa/sensitivity.jl")
export forecasting!, recursive_forecasting!
export @dynare, dynare
include("macros.jl")
export limits!, @limits
include("global/sparsegrids.jl")
export sparsegridapproximation
include("mcp.jl")

macro dynare(modfile_arg::String, args...)
    dynare(modfile_arg, args...)
end

function dynare(modfile_arg::String, args...)
    modname = get_modname(modfile_arg)
    set_logging(modname)
    @info "Dynare version: $(module_version(Dynare))"
    @info "$(now()): Starting @dynare $modfile_arg"
    arglist = []
    compilemodule = true
    preprocessing = true
    stoponerror = false
    usetmpterms = false
    for (i, a) in enumerate(args)
        if a == "nocompile"
            compilemodule = false
        elseif a == "nopreprocessing"
            preprocessing = false
        elseif a == "stoponerror"
            stoponerror = true
        elseif a == "usetmpterms"
            usetmpterms = true
        else
            push!(arglist, a)
        end
    end
    if !usetmpterms
        push!(arglist, "notmpterms")
    end
    # the files of the derivatives of the model with respect to the parameters (written for analytic_derivation, identification, ...) are
    # not used: params_derivs.jl differentiates the model's functions; and the preprocessor stops on STEADY_STATE() when it writes them
    any(a -> startswith(string(a), "params_derivs_order="), arglist) || push!(arglist, "params_derivs_order=0")
    if preprocessing
        modfilename = modname * ".mod"
        # a DYNARE_PREPROCESSOR that is not an executable file: an error, before anything runs
        preprocessor_path()
        LAST_PREPROCESSOR_ERROR[] = nothing
        try
            dynare_preprocess(modfilename, arglist)
        catch e
            # as before, no exception: the preprocessor's own message (with the line and the
            # columns) and the binary that ran are printed and logged, and kept for
            # last_preprocessor_error()
            e isa DynarePreprocessorError && (LAST_PREPROCESSOR_ERROR[] = e)
            @error sprint(showerror, e)
            return []
        end
    end
    @info "$(now()): End of preprocessing"

    # onlymodel option performs only preprocessing
    "onlymodel" in arglist && return nothing
    
    options = CommandLineOptions(compilemodule, stoponerror, usetmpterms)
    context = parser(modname, options)
    return context
end

function get_modname(modfilename::String)
    if occursin(r"\.mod$", modfilename)
        modname::String = modfilename[1:length(modfilename)-4]
    else
        modname = modfilename
    end
    return modname
end

if !isdefined(Base, :get_extension)
    include("../ext/PardisoSolver.jl")
    include("../ext/PathSolver.jl")
end

using PrecompileTools
@compile_workload begin
    # redirect output to avoid startling a user during precompilation 
    redirect_stdout(devnull) do
    redirect_stderr(devnull) do
        modelpath = dirname(@__DIR__) * "/test/models/example1/example1"
        # always the binary of DynarePreprocessor_jll: the binary is chosen at every call from
        # DYNARE_PREPROCESSOR (nothing about it is stored in the precompiled image), and a
        # variable set when the package is precompiled must neither change nor break the workload
        withenv(PREPROCESSOR_ENV => nothing) do
            dynare(modelpath)
        end
    end
    end
end

#include("precompile_Dynare.jl")
#_precompile_()
end # module
