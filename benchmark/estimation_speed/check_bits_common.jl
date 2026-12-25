# Models and helpers of check_bits_search.jl (the NKM model with both OccBin filters, Smets and Wouters (2007)).
using Dynare, CSV, LinearAlgebra, Statistics, Printf, Random
BLAS.set_num_threads(1)
const D = Dynare
const PAR = joinpath(@__DIR__, "..", "..", "test", "parity")
# the model from a copy of its files, without its estimation command, and its observations (as time_newrat.jl)
function load(srcdir, files, modname, nobs)
    tmp = mktempdir()
    foreach(f -> cp(joinpath(srcdir, f), joinpath(tmp, f)), files)
    modfile = joinpath(tmp, modname * ".mod")
    write(modfile, replace(read(modfile, String), r"estimation\([^;]*\);" => ""))
    context = redirect_stdout(() -> cd(() -> dynare(modfile, "stoponerror"), tmp), devnull)
    varobs = context.work.observed_variables
    datafile = only(filter(f -> endswith(f, ".csv"), files))
    obs = D.get_transposed_data!(context, joinpath(tmp, datafile), D.EstimationOptions().data, varobs,
                                 D.Undated(typemin(Int)), D.Undated(typemin(Int)), nobs)
    return context, obs, varobs
end
struct Model; name::String; context; obs; varobs; x0::Vector{Float64}; mode::Vector{Float64}; maxiter::Int; end
function model(name)
    if startswith(name, "nkm")
        f = name[5:end]
        c, o, v = load(joinpath(PAR, "occbin_nkm"), ["NKM_common.inc", "nkm_data.csv", "nkm_$f.mod"], "nkm_$f", 120)
        fx = CSV.File(joinpath(PAR, "occbin_nkm", "fixtures_mode.csv"); comment = "#", stringtype = String)
        names = D.get_parameter_names(c.work.estimated_parameters)
        mode = [only(r.value for r in fx if r.point == "newrat_end" && r.quantity == "param" && r.name == n) for n in names]
        return Model(name, c, o, v, D.mean.(c.work.estimated_parameters.prior), mode, f == "pkf" ? 5 : 3)
    else
        c, o, v = load(joinpath(PAR, "sw2007"), ["sw2007_common.inc", "sw2007_default.mod", "usmodel_data.csv"], "sw2007_default", 230)
        fx = CSV.File(joinpath(PAR, "sw2007", "fixtures_mode.csv"); comment = "#", stringtype = String)
        names = D.matlab_parameter_name.(D.get_parameter_names(c.work.estimated_parameters))
        mode = [only(r.value for r in fx if r.mode_compute == 4 && r.quantity == "param" && r.name == n) for n in names]
        return Model(name, c, o, v, collect(Float64, D.get_initial_value_or_mean(context = c)), mode, 3)
    end
end
const MODELS = split(get(ENV, "MODELS", "nkm_pkf nkm_ivf sw2007"))

# the proposal covariance of the SW2007 chains: the inverse of MATLAB's Hessian's diagonal (infinite for one parameter at its bound)
function sw_covariance(ep)
    fx = CSV.File(joinpath(PAR, "sw2007", "fixtures_mode.csv"); comment = "#", stringtype = String)
    h = [only(r.value for r in fx if r.mode_compute == 4 && r.quantity == "hessian_diag" && r.name == n) for n in D.matlab_parameter_name.(D.get_parameter_names(ep))]
    return Matrix(Diagonal([isfinite(x) ? 1 / x : 1e-3 for x in h]))
end
