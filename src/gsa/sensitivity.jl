# The command sensitivity (dynare_sensitivity in older .mod files): global sensitivity analysis (Ratto, 2008, Computational Economics 31, 115-139). Ported from MATLAB Dynare 7.2
# (Dynare Team and European Commission, GPL-3): matlab/+gsa/run.m. The samples of parameters: sample.jl, sobol.jl; the stability mapping:
# stability.jl; the restrictions on IRFs and moments: restrictions.jl, calibration.jl; the reduced form: reduced_form.jl; the fit: fit.jl.
# Parity tests: test/parity/gsa_sobol, test/parity/gsa_stability and test/parity/gsa_mappings.

include("sobol.jl")
include("restrictions.jl")
include("options.jl")
include("sample.jl")
include("stability.jl")
include("figures.jl")
include("calibration.jl")
include("reduced_form.jl")
include("fit.jl")

"""
    sensitivity!(context, field; draws = SensitivityDraws(), ntasks = mode_search_default_ntasks()) -> SensitivityResults, or nothing when nothing is asked for

The command `sensitivity`: draws a sample of the estimated parameters, solves the model for each draw, and says which parameters drive instability, indeterminacy and the absence of a
solution. Then, with the draws that have a solution:

- with the blocks `irf_calibration` and `moment_calibration`, which parameters drive the violations of their restrictions ([`calibration_mapping`](@ref));
- with `redform = 1` and `threshold_redform`, which parameters drive the coefficients of the decision rule into a range ([`reduced_form_mapping`](@ref));
- with `rmse = 1` and a `datafile`, which parameters drive the fit of each observed variable ([`fit_mapping`](@ref)).

`load_stab = 1`, or `stab = 0` with one of these mappings, takes the sample of the last `sensitivity` command of the same session with the same `pprior` (MATLAB: from its file). It prints MATLAB's report, draws the figures and stores the results ([`sensitivity_results`](@ref)); the model, its parameters and its solution are not changed. `draws`: the
random numbers ([`SensitivityDraws`](@ref)); `ntasks`: how many tasks solve the model, by default the number of threads, 4 at most (more are slower: `benchmark/RESULTS.md`).
Ported from matlab/+gsa/run.m and stability_mapping.m (Dynare 7.2).

As in MATLAB the roots are compared with `1 - 1e-6` before any `estimation` command and with a `datafile`, and with `1 + 1e-6` after an `estimation`, so that a model with a unit root has no stable solution in the first
case (unless the diffuse filter is chosen).

Not available, with an error: the analysis of variance of the reduced form (`redform = 1` with `namendo` and without `threshold_redform`), which needs a toolbox that isn't part of MATLAB
Dynare either; the samples from the posterior (`ppost`), saved mappings (`load_redform`, `load_rmse`), `loglinear`, the screening analysis (`morris`) and `identification`.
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
    estimation_options = get(context0.workspaces, :estimation_command, nothing)
    after_estimation = estimation_options !== nothing
    table = context0.symboltable
    for (names, known, what) in ((o.namendo, is_endogenous, "endogenous variable"), (o.namlagendo, is_endogenous, "endogenous variable"), (o.var_rmse, is_endogenous, "endogenous variable"),
                                 (o.namexo, is_exogenous, "shock")), name in names
        name == ":" || (haskey(table, name) && known(name, table)) || error("sensitivity: $name: there is no such $what in the model")
    end
    after_estimation || !isempty(context0.work.observed_variables) || error("VAROBS statement is missing!")
    prior_trunc = current_prior_trunc(context0)
    restrictions = endogenous_prior_restrictions(context0)
    mappings = !isempty(restrictions) || (o.redform && !isempty(o.namendo)) || o.rmse
    o.stab || mappings || return nothing
    loaded = nothing
    if o.load_stab || !o.stab
        earlier = filter(r -> r.options.pprior == o.pprior, get(context0.workspaces, :sensitivity, SensitivityResults[]))
        isempty(earlier) && error("sensitivity: load_stab = 1 (or stab = 0) needs an earlier sensitivity command with pprior = $(Int(o.pprior)) in the same run: Dynare.jl does not read MATLAB's files")
        loaded = earlier[end]
    end
    if prior_trunc == 0
        bayesian && o.stab && (!after_estimation || !isempty(o.datafile)) && println("\nstability_mapping: GSA with priors requires bounded support. Setting options_.prior_trunc=1e-10.")
        prior_trunc = 1e-10
    end
    if !bayesian && !o.prior_range && o.pprior
        @warn "GSA:: When using ML, sampling from the prior is not possible. Setting prior_range=1"
        o.prior_range = true
    end
    # dynare_estimation_init.m (select_qz_criterium_value.m) before an estimation, run.m after one
    ensure_model_functions!(context0)
    context = deepcopy(context0)
    context.work.likelihood.loglinear && !isempty(o.datafile) && error("sensitivity: the analysis of the fit after an estimation with loglinear is not supported by Dynare.jl yet")
    observations = data_mean = nothing
    if !isempty(o.datafile)
        # the options of an estimation command before stay in force (MATLAB's options_)
        earlier_options = after_estimation ? filter(p -> p.first in SENSITIVITY_DATA_OPTIONS, estimation_options) : Dict{String, Any}()
        merge!(o.estimation, merge(earlier_options, o.estimation))
        observations, data_mean = sensitivity_data!(context, o)
    end
    qz_criterium = (after_estimation && isempty(o.datafile)) || context.work.likelihood.lik_init != 1 ? 1 + 1e-6 : 1 - 1e-6
    results = stability_mapping(stdout, context, o, draws; prior_trunc = prior_trunc, qz_criterium = qz_criterium, bayesian = bayesian, ntasks = ntasks, loaded = loaded)
    if isempty(results.x0)
        println("\nSensitivity computations stopped: no parameter set provided a unique solution")
    else
        isempty(restrictions) || (results.calibration = calibration_mapping(stdout, context, o, results, restrictions))
        o.redform && !isempty(o.namendo) && (results.reduced_form = reduced_form_mapping(stdout, context, o, results))
        o.rmse && (results.fit = fit_mapping(stdout, context, o, results, observations, data_mean; ntasks = ntasks))
    end
    push!(get!(() -> SensitivityResults[], context0.workspaces, :sensitivity), results)
    return results
end
