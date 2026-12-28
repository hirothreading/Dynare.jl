# The MCMC of the estimation command from the results of a previous one: mh_initialize_from_previous_mcmc (with _directory, _record and
# _prior), load_results_after_load_mh; and the posterior mode from the draws, mh_posterior_mode_estimation.
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3+): matlab/estimation/posterior_sampler_initialization.m (lines 101-260),
# load_last_mh_history_file.m, dynare_estimation_1.m (lines 364-374 and 461-524), dynare_estimation_init.m,
# compute_posterior_covariance_matrix.m and fill_mh_mode.m.

#############################################################################################
# mh_initialize_from_previous_mcmc
#############################################################################################

# a path of an option: as given, or in the folder of the .mod file, or in the current one; the one of `test` that holds, or nothing
function previous_mcmc_path(name::AbstractString, moddir::AbstractString, test)
    name = rstrip(replace(name, '\\' => '/'), '/')
    for path in (isabspath(name) ? (name,) : (joinpath(moddir, name), abspath(name)))
        test(path) && return normpath(path)
    end
    return nothing
end

# the history file of the metropolis folder `dir`: that of the model `fname` (MATLAB looks for no other), else the only model's there is
function previous_history_file(dir::AbstractString, fname::AbstractString)
    find(name) = (s = MHStorage(dir, name); isfile(mh_history_file(s)) ? mh_history_file(s) : matlab_mh_history_file(s))
    path = find(fname)
    path === nothing || return path
    isdir(dir) || return nothing
    others = unique(String[m[1] for m in match.(r"^(.*)_mh_history(?:_\d+\.mat|\.jls)$", readdir(dir)) if m !== nothing])
    return length(others) == 1 ? find(only(others)) : nothing
end

mat_strings(v::AbstractString) = [String(strip(v))]
mat_strings(v) = [String(strip(string(x))) for x in vec(v)]

"""
    read_previous_mcmc(options, moddir) -> PreviousMCMC

The previous MCMC of `mh_initialize_from_previous_mcmc`: its history file, `mh_initialize_from_previous_mcmc_record` if given, else the last of the folder
`metropolis` in `mh_initialize_from_previous_mcmc_directory`, and the names of its parameters, in
`mh_initialize_from_previous_mcmc_prior` if given, else in `prior/definition.mat` (MATLAB's runs) or beside the history file (Dynare.jl's). MATLAB's files
and Dynare.jl's are read. MATLAB takes the name of the folder for that of the previous model; here a folder that
holds the files of one model of another name (made with `dirname`) works too.
"""
function read_previous_mcmc(options::EstimationOptions, moddir::AbstractString)
    record, prior = options.mh_initialize_from_previous_mcmc_record, options.mh_initialize_from_previous_mcmc_prior
    directory = options.mh_initialize_from_previous_mcmc_directory
    if !isempty(record)
        path = previous_mcmc_path(record, moddir, isfile)
        path === nothing && error("estimation: Wrong value for mh_initialize_from_previous_mcmc_record option. Path to record file is not found! ($record)")
    else
        isempty(directory) &&
            error("estimation: mh_initialize_from_previous_mcmc needs mh_initialize_from_previous_mcmc_directory or mh_initialize_from_previous_mcmc_record")
        folder = previous_mcmc_path(directory, moddir, isdir)
        folder === nothing && error("estimation: mh_initialize_from_previous_mcmc_directory: the folder $directory doesn't exist")
        path = previous_history_file(joinpath(folder, "metropolis"), basename(folder))
        path === nothing && error("estimation: mh_initialize_from_previous_mcmc: no MCMC history file in $(joinpath(folder, "metropolis"))")
    end
    dir = dirname(path)
    unfinished() = error("estimation: You are trying to load an MCMC that did not finish successfully. Please use 'mh_recover'!")
    native = endswith(path, ".jls")
    if native
        storage = MHStorage(dir, replace(basename(path), r"_mh_history\.jls$" => ""))
        rec = mh_record(deserialize(path))
        rec.completed || unfinished()
        files = [mh_chain(deserialize(mh_chain_file(storage, b))) for b in 1:rec.nblck]
        last = reduce(vcat, [transpose(f.draws[end, :]) for f in files])
        last_logpost = [f.logpost[end] for f in files]
        rngs = Any[f.rng for f in files]
        names_file = mh_names_file(storage)
    else
        rec = MAT.matread(path)["record"]
        concluded = matlab_number(get(rec, "MCMCConcludedSuccessfully", NaN))
        !isnan(concluded) && concluded == 0 && unfinished()
        nblck = Int(matlab_number(rec["Nblck"]))
        last = matlab_matrix(rec["LastParameters"])
        last_logpost = vec(matlab_matrix(rec["LastLogPost"]))
        size(last, 1) == nblck || error("estimation: mh_initialize_from_previous_mcmc: $path has $nblck chains and $(size(last, 1)) last points")
        rngs = Any[nothing for _ in 1:nblck]
        names_file = joinpath(dirname(dir), "prior", "definition.mat")
    end
    if !isempty(prior)
        names_file = previous_mcmc_path(prior, moddir, isfile)
        names_file === nothing && error("estimation: Wrong value for mh_initialize_from_previous_mcmc_prior option. Path to prior file is not found! ($prior)")
    end
    isfile(names_file) || error("estimation: mh_initialize_from_previous_mcmc: the file $names_file, with the names of the parameters of the previous MCMC, is missing")
    names = endswith(names_file, ".jls") ? deserialize(names_file)::Vector{String} :
            mat_strings(matopen_variable(names_file, "bayestopt_")["name"])
    length(names) == size(last, 2) ||
        error("estimation: mh_initialize_from_previous_mcmc: $names_file has $(length(names)) parameters, the MCMC of $path $(size(last, 2))")
    return PreviousMCMC(names, last, last_logpost, rngs, path)
end

# one variable of a .mat file, without reading the others
function matopen_variable(path::AbstractString, name::AbstractString)
    file = MAT.matopen(path)
    try
        return read(file, name)
    finally
        close(file)
    end
end

"""
    mh_previous_initial_values(logpost, previous, names, mode, d, jscale, lb, ub, options, rng) -> (x, logpost)

The initial point of each chain with `mh_initialize_from_previous_mcmc` (matlab/estimation/posterior_sampler_initialization.m, Dynare
7.2): the last point of the chain of the previous MCMC, except the parameters it didn't estimate, or that are outside the bounds
`lb`, `ub` in one of its chains, which are drawn for every chain as in a new MCMC ([`mh_initial_values`](@ref)). As in MATLAB the draw is
of all the parameters and is refused when one is outside the bounds, also with nothing to draw. `names`: MATLAB's names of the estimated parameters.
"""
function mh_previous_initial_values(logpost, previous::PreviousMCMC, names::Vector{String}, mode, d, jscale, lb, ub, options::MHOptions,
                                    rng::MHRandomSource)
    npar, nblck = length(mode), size(previous.last, 1)
    x, lp = zeros(nblck, npar), copy(previous.last_logpost)
    position = [findfirst(==(n), previous.names) for n in names]
    new = position .=== nothing
    for k in findall(!, new)
        x[:, k] = previous.last[:, position[k]]
    end
    for j in 1:nblck
        # with the parameters found so far: those that the previous MCMC doesn't have are 0 here, as in MATLAB
        outside = (x[j, :] .< lb) .| (x[j, :] .> ub)
        new .|= outside
    end
    init_scale_factor = options.init_scale_factor
    z = zeros(npar)
    for j in 1:nblck
        validate, init_iter, trial = false, 0, 1
        while !validate && trial <= 10
            mh_randn!(rng, z)
            candidate = mode .+ transpose(d * init_scale_factor * jscale) * z
            if all(candidate .>= lb) && all(candidate .<= ub)
                x[j, new] = candidate[new]
                lp[j] = logpost(x[j, :])
                validate = isfinite(lp[j])
            end
            init_iter += 1
            if !validate && init_iter > 100
                init_scale_factor *= 0.9
                @warn "MCMC: no valid initial value in 100 trials; mh_init_scale_factor reduced to $init_scale_factor"
                trial += 1
            end
        end
        validate || error("MCMC: unable to find a starting value for chain $j")
    end
    return x, lp
end

#############################################################################################
# load_results_after_load_mh
#############################################################################################

"""
    MCMCResults

The results of an MCMC that `load_results_after_load_mh` brings back (in Dynare.jl's order of the parameters; `names` in MATLAB's spelling): the
statistics of the draws, the mode with its standard deviations, the posterior densities and the convergence diagnostics (`nothing` where the
file has none).
"""
struct MCMCResults
    names::Vector{String}
    statistics::MHPosteriorStatistics
    mode::Vector{Float64}
    mode_std::Vector{Float64}
    densities::Any
    convergence::Any
end

mh_results_file(s::MHStorage) = joinpath(s.dir, "$(s.fname)_mh_results.jls")
mh_names_file(s::MHStorage) = joinpath(s.dir, "$(s.fname)_mh_names.jls")

# the names of the estimated parameters in MATLAB's spelling, Dynare.jl's order
estimated_matlab_names(ep) = matlab_parameter_name.(get_parameter_names(ep))

# after an MCMC and its statistics: the file that load_results_after_load_mh reads (MATLAB: <model>/Output/<model>_results.mat, all of oo_)
function save_mcmc_results(context::Context)
    results = context.results.model_results[1].estimation
    results.mh_statistics === nothing && return nothing
    mh_save(mh_results_file(MHStorage(context)),
            MCMCResults(estimated_matlab_names(context.work.estimated_parameters), results.mh_statistics,
                        collect(Float64, results.posterior_mode), collect(Float64, results.posterior_mode_std),
                        get(context.workspaces, :posterior_densities, nothing), results.convergence))
    return nothing
end

# where MATLAB's oo_.posterior_mean, ... hold an estimated parameter (get_posterior_parameters.m): the group and the name
function matlab_results_field(ep, k::Int)
    t, name = ep.parametertype[k], ep.name[k]
    t in (EstSDShock, EstVarShock) && return "shocks_std", String(name)
    t in (EstSDMeasurement, EstVarMeasurement) && return "measurement_errors_std", String(name)
    t == EstCorrShock && return "shocks_corr", "$(name[1])_$(name[2])"
    t == EstCorrMeasurement && return "measurement_errors_corr", "$(name[1])_$(name[2])"
    return "parameters", String(name)
end

"""
    read_mcmc_results(context) -> MCMCResults or nothing

The results of the previous MCMC for `load_results_after_load_mh`: those that Dynare.jl saved with its draws, or, for the draws of
MATLAB, `<model>/Output/<model>_results.mat` (its `oo_`; without the convergence diagnostics). `nothing`, with MATLAB's message, if there is no such file.
"""
function read_mcmc_results(context::Context)
    storage = MHStorage(context)
    ep = context.work.estimated_parameters
    names = estimated_matlab_names(ep)
    native = isfile(mh_history_file(storage))
    path = native ? mh_results_file(storage) : joinpath(Base.dirname(storage.dir), "Output", "$(storage.fname)_results.mat")
    if !isfile(path)
        println("\nestimation: You specified the load_results_after_load_mh, but no file $path\nwas found. Results will be recomputed.")
        return nothing
    end
    if native
        r = deserialize(path)::MCMCResults
        r.names == names || error("estimation: load_results_after_load_mh: $path has the results of other estimated parameters")
        return r
    end
    oo = matopen_variable(path, "oo_")
    npar = length(names)
    fields = [matlab_results_field(ep, k) for k in 1:npar]
    function values(what, default = nothing)
        haskey(oo, what) || (default === nothing ? error("estimation: load_results_after_load_mh: $path has no oo_.$what") : return default)
        return [(g = get(oo[what], group, Dict()); haskey(g, name) ||
                 error("estimation: load_results_after_load_mh: $path has no oo_.$what.$group.$name"); g[name]) for (group, name) in fields]
    end
    scalars(what, default = nothing) = Float64[matlab_number(v) for v in values(what, default)]
    deciles = reduce(vcat, [transpose(vec(matlab_matrix(v))) for v in values("posterior_deciles")])
    statistics = MHPosteriorStatistics(scalars("posterior_mean"), scalars("posterior_median"), scalars("posterior_variance"),
                                       scalars("posterior_hpdinf"), scalars("posterior_hpdsup"), deciles,
                                       Float64(matlab_number(oo["MarginalDensity"]["ModifiedHarmonicMean"])), Float64[])
    nan = fill(NaN, npar)
    mode = scalars("posterior_mode", nan)
    density(what) = haskey(oo, what) ? [matlab_matrix(v) for v in values(what)] : nothing
    posterior = density("posterior_density")
    densities = posterior === nothing ? nothing :
                PosteriorDensityResults([matlab_plot_name(ep, k) for k in 1:npar], posterior, nan, density("prior_density"), mode, String[])
    return MCMCResults(names, statistics, mode, scalars("posterior_std_at_mode", nan), densities, nothing)
end

"""
    apply_mcmc_results!(context, r::MCMCResults)

Puts the results `r` of the previous MCMC in the place of those of the loaded draws (dynare_estimation_1.m, lines 505-523). The acceptance ratios stay
those of the draws.
"""
function apply_mcmc_results!(context::Context, r::MCMCResults)
    results = context.results.model_results[1].estimation
    s = r.statistics
    ratio = results.mh_statistics.acceptance_ratio
    results.mh_statistics = MHPosteriorStatistics(s.mean, s.median, s.var, s.hpd_lb, s.hpd_ub, s.deciles, s.log_marginal_density_mhm, ratio)
    store_mh_parameter_statistics!(context.work.estimated_parameters, results.mh_statistics)
    results.marginal_density["ModifiedHarmonicMean"] = s.log_marginal_density_mhm
    if !isempty(r.mode) && !all(isnan, r.mode)
        results.posterior_mode = copy(r.mode)
        results.posterior_mode_std = copy(r.mode_std)
    end
    r.densities === nothing || (context.workspaces[:posterior_densities] = r.densities)
    return nothing
end

#############################################################################################
# mh_posterior_mode_estimation
#############################################################################################

"""
    store_mcmc_mode!(context, options::MHOptions)

The posterior mode with `mh_posterior_mode_estimation`: the draw with the largest posterior kernel, the standard deviations and the covariance
of the kept draws (compute_posterior_covariance_matrix.m and fill_mh_mode.m, called by dynare_estimation_1.m, lines 464-469, Dynare 7.2). As in MATLAB
the draw is searched over whole files of draws, the dropped ones included ([`mh_covariance_matrix`](@ref)). The saved
context can then be a `mode_file` (MATLAB: `<model>/Output/<model>_mh_mode.mat`).
"""
function store_mcmc_mode!(context::Context, options::MHOptions; display::Bool = true)
    ep = context.work.estimated_parameters
    results = context.results.model_results[1].estimation
    c = results.mh_chains
    perm = matlab_parameter_order(ep)
    iperm = invperm(perm)
    _, sigma, mode, kernel = mh_covariance_matrix(MHChains(c.draws[:, perm, :], c.logpost, c.initial[:, perm], c.initial_logpost, c.accepted,
                                                           c.jscale, c.session_replic), options)
    results.posterior_mode = mode[iperm]
    results.posterior_mode_covariance = sigma[iperm, iperm]
    results.posterior_mode_std = sqrt.(diag(results.posterior_mode_covariance))
    if display
        estimation_result_table(get_parameter_names(ep), results.posterior_mode, results.posterior_mode_std, "Posterior mode (MCMC)")
        @printf("Log posterior kernel at the mode: %f.\n", kernel)
    end
    return nothing
end
