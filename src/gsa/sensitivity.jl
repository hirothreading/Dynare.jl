# The command sensitivity (dynare_sensitivity in older .mod files): global sensitivity analysis (Ratto, 2008, Computational Economics 31, 115-139). Ported from MATLAB Dynare 7.2
# (Dynare Team and European Commission, GPL-3): matlab/+gsa/run.m. This part: the samples of parameters (sample.jl, sobol.jl) and the stability mapping (stability.jl).
# Parity tests: test/parity/gsa_sobol and test/parity/gsa_stability.

include("sobol.jl")
include("options.jl")
include("sample.jl")
include("stability.jl")

"""
    sensitivity!(context, field; draws = SensitivityDraws(), ntasks = mode_search_default_ntasks()) -> SensitivityResults, or nothing with stab = 0

The command `sensitivity`: draws a sample of the estimated parameters, solves the model for each draw, and says which parameters drive instability, indeterminacy and the absence of a
solution. It prints MATLAB's report, draws the figures and stores the results ([`sensitivity_results`](@ref)); the model, its parameters and its solution are not changed. `draws`: the
random numbers ([`SensitivityDraws`](@ref)); `ntasks`: how many tasks solve the model, by default the number of threads, 4 at most (more are slower: `benchmark/RESULTS.md`).
Ported from matlab/+gsa/run.m and stability_mapping.m (Dynare 7.2).

As in MATLAB the roots are compared with `1 - 1e-6` before any `estimation` command and with `1 + 1e-6` after one, so that a model with a unit root has no stable solution in the first
case (unless the diffuse filter is chosen).

Not available, with an error: the mapping of the reduced form (`redform`), the analysis of the fit (`rmse`, `datafile`), the samples from the posterior (`ppost`) and from a saved file
(`load_stab`), the screening analysis (`morris`), `identification`, and the blocks `irf_calibration` and `moment_calibration`.
"""
function sensitivity!(context0::Context, field::AbstractDict; draws::SensitivityDraws = SensitivityDraws(), ntasks::Int = mode_search_default_ntasks())
    given = get(field, "options", Dict{String, Any}())
    o = sensitivity_options(given)
    record_graph_options!(context0, given)
    g = persistent_graph_options(context0)
    o.nograph, o.nodisplay, o.graph_format = g.nograph, g.nodisplay, copy(g.graph_format)
    (is_discretionary_policy(context0) || context0.modfileinfo.has_ramsey_model) && error("sensitivity: discretionary_policy and ramsey_policy are not supported by Dynare.jl yet")
    isempty(context0.work.occbin.constraints) || error("sensitivity: not compatible with occbin_constraints")
    context0.models[1].exogenous_nbr == 0 &&
        error("sensitivity does not support having no varexo in the model. As a workaround you could define a dummy exogenous variable.")
    ep = context0.work.estimated_parameters
    isempty(ep.index) && error("sensitivity: an estimated_params block is needed")
    bayesian = !any(d -> d isa NoPrior, ep.prior)
    bayesian || all(d -> d isa NoPrior, ep.prior) ||
        error("Estimation must be either fully ML or fully Bayesian. Maybe you forgot to specify a prior distribution.")
    after_estimation = get(context0.workspaces, :estimation_command, false)
    after_estimation || !isempty(context0.work.observed_variables) || error("VAROBS statement is missing!")
    prior_trunc = current_prior_trunc(context0)
    o.stab || return nothing
    if prior_trunc == 0
        bayesian && !after_estimation && println("\nstability_mapping: GSA with priors requires bounded support. Setting options_.prior_trunc=1e-10.")
        prior_trunc = 1e-10
    end
    if !bayesian && !o.prior_range && o.pprior
        @warn "GSA:: When using ML, sampling from the prior is not possible. Setting prior_range=1"
        o.prior_range = true
    end
    # dynare_estimation_init.m (select_qz_criterium_value.m) before an estimation, run.m after one
    qz_criterium = after_estimation || context0.work.likelihood.lik_init != 1 ? 1 + 1e-6 : 1 - 1e-6
    ensure_model_functions!(context0)
    results = stability_mapping(stdout, deepcopy(context0), o, draws; prior_trunc = prior_trunc, qz_criterium = qz_criterium, bayesian = bayesian, ntasks = ntasks)
    isempty(results.x0) && println("\nSensitivity computations stopped: no parameter set provided a unique solution")
    push!(get!(() -> SensitivityResults[], context0.workspaces, :sensitivity), results)
    return results
end
