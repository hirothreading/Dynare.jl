"""
    NonlinearFilterOptions

The options of the nonlinear filters (MATLAB's `options_.particle`), with the defaults of matlab/default_option_values.m (Dynare 7.2):

- `order`: the order of approximation, 2 or 3; `algorithm`: `:sis`, `:apf`, `:gf`, `:gmf`, `:cpf` or `:nlkf` (`filter_algorithm`);
- `number_of_particles`; `resampling`: `:systematic`, `:generic` or `:none`; `resampling_threshold`; `resampling_method`: `:kitagawa`,
  `:stratified` or `:smooth`;
- `proposal`, `distribution`: `:unscented`, `:cubature` or `:montecarlo` (`proposal_approximation`, `distribution_approximation`);
- `cpf_weights`: `:amisanotristani` or `:murrayjonesparslow`;
- `initialization` (`nonlinear_filter_initialization`): 1, 2 or 3;
- from `particle_filter_options`: `pruning`, `initial_state_prior_std`, `unscented_alpha`, `unscented_beta`, `unscented_kappa`,
  `mixture_state_variables`, `mixture_structural_shocks`, `mixture_measurement_shocks` (which no filter reads, as in MATLAB);
- `simulation_pruning`: the option `pruning` of the command (MATLAB's `options_.pruning`), which only the conditional particle filter
  reads.
"""
Base.@kwdef struct NonlinearFilterOptions
    order::Int = 2
    algorithm::Symbol = :sis
    number_of_particles::Int = 5000
    resampling::Symbol = :systematic
    resampling_threshold::Float64 = 0.5
    resampling_method::Symbol = :kitagawa
    proposal::Symbol = :unscented
    distribution::Symbol = :unscented
    cpf_weights::Symbol = :amisanotristani
    initialization::Int = 1
    pruning::Bool = false
    initial_state_prior_std::Float64 = 0.1
    unscented_alpha::Float64 = 1.0
    unscented_beta::Float64 = 2.0
    unscented_kappa::Float64 = 1.0
    mixture_state_variables::Int = 5
    mixture_structural_shocks::Int = 1
    mixture_measurement_shocks::Int = 1
    simulation_pruning::Bool = false
end

const NONLINEAR_FILTERS = (:sis, :apf, :gf, :gmf, :cpf, :nlkf)

# the option set to true among those of the preprocessor's group `prefix` (`particle.resampling.method.<name>`), or `default`
function particle_choice(particle::AbstractDict, prefix::AbstractString, default::Symbol)
    for (k, v) in particle
        startswith(k, prefix) && v != false && v != 0 && return Symbol(k[length(prefix)+1:end])
    end
    return default
end

"""
    nonlinear_filter_options(particle, order; pruning = false) -> NonlinearFilterOptions

The options of the nonlinear filters from the options `particle.*` of the preprocessor (`particle`: name => value). Ported from
matlab/estimation/check_particle_filter_options.m (Dynare 7.2). `pruning`: the option of that name of the command.
"""
function nonlinear_filter_options(particle::AbstractDict, order::Integer; pruning::Bool = false)
    kw = Dict{Symbol, Any}(:order => Int(order), :simulation_pruning => pruning)
    algorithm = Symbol(lowercase(String(get(particle, "particle.filter_algorithm", "sis"))))
    algorithm in NONLINEAR_FILTERS || error("Estimation: Unknown filter $algorithm")
    kw[:algorithm] = algorithm
    n = get(particle, "particle.number_of_particles", 5000)
    (n isa Integer && n > 0) || error("estimation: number_of_particles must be a positive integer")
    kw[:number_of_particles] = Int(n)
    kw[:resampling] = particle_choice(particle, "particle.resampling.status.", :systematic)
    kw[:resampling_method] = particle_choice(particle, "particle.resampling.method.", :kitagawa)
    kw[:resampling_threshold] = Float64(get(particle, "particle.resampling.threshold", 0.5))
    kw[:proposal] = particle_choice(particle, "particle.proposal_approximation.", :unscented)
    kw[:distribution] = particle_choice(particle, "particle.distribution_approximation.", :unscented)
    kw[:cpf_weights] = particle_choice(particle, "particle.cpf_weights_method.", :amisanotristani)
    kw[:initialization] = Int(get(particle, "particle.initialization", 1))
    kw[:initialization] in 1:3 || error("estimation: nonlinear_filter_initialization = $(kw[:initialization]): Unknown initialization option!")
    list = String(get(particle, "particle.particle_filter_options", ""))
    check(ok, message) = ok || error("check_particle_filter_options:: the $message")
    for (key, v) in (isempty(list) ? Pair{String, Any}[] : read_key_value_string(list))
        number() = v isa Real ? Float64(v) : error("estimation: particle_filter_options: the value of $key must be a number (got '$v')")
        if key == "initial_state_prior_std"
            check(number() > 0, "initial_state_prior_std option takes a positive argument")
            kw[:initial_state_prior_std] = number()
        elseif key == "pruning"
            occursin(Regex("''pruning'',\\s*(true|false)"), list) || check(false, "pruning options takes only true or false")
            kw[:pruning] = number() != 0
        elseif key == "unscented_alpha"
            check(number() > 0, "unscented_alpha option takes a positive argument")
            kw[:unscented_alpha] = number()
        elseif key in ("unscented_beta", "unscented_kappa")
            check(number() >= 0, "$key option takes a positive argument")
            kw[Symbol(key)] = number()
        elseif key in ("mixture_state_variables", "mixture_structural_shocks", "mixture_measurement_shocks")
            check(number() > 0 && isinteger(number()), "$key option takes a positive integer")
            kw[Symbol(key)] = Int(number())
        elseif key == "liu_west_delta"
            check(number() > 0, "liu_west_delta option takes a positive argument")
            @warn "estimation: particle_filter_options: liu_west_delta has no effect (as in MATLAB Dynare 7.2): the online filter (posterior_sampling_method = 'online') reads " *
                  "that of posterior_sampler_options"
        elseif key == "posterior_sampler"
            v isa AbstractString && lowercase(v) in ("herbst_schorfheide", "dsmh") ||
                error("check_particle_filter_options:: the posterior_sampler option takes either Herbst_Schorfheide or DSMH")
            @warn "estimation: particle_filter_options: posterior_sampler has no effect (as in MATLAB Dynare 7.2): the sampler is that of posterior_sampling_method"
        else
            @warn "check_particle_filter_options: Unknown option ($key)!"
        end
    end
    o = NonlinearFilterOptions(; kw...)
    check_nonlinear_filter_options(o)
    return o
end

"""
    check_nonlinear_filter_options(o::NonlinearFilterOptions)

The combinations of options that MATLAB Dynare 7.2 refuses, most of them at the first evaluation of the likelihood (the messages are those of the
filters of matlab/nonlinear-filters/), and warnings where MATLAB's code, which Dynare.jl reproduces, doesn't do what its manual says.
"""
function check_nonlinear_filter_options(o::NonlinearFilterOptions)
    a = o.algorithm
    o.order in (2, 3) ||
        error("estimation: order = $(o.order) is not supported: the nonlinear filters work at order 2 and 3 (MATLAB Dynare 7.2 stops above order 3 too, " *
              "at an undefined variable of non_linear_dsge_likelihood.m)")
    o.resampling_method in (:kitagawa, :stratified, :smooth) ||
        error("estimation: resampling_method = $(o.resampling_method): Unknown sampling method!")
    o.resampling_threshold >= 0 || error("estimation: resampling_threshold must be nonnegative")
    names = Dict(:nlkf => "nonlinear_kalman_filter", :gf => "gaussian_filter", :gmf => "gaussian_mixture_filter",
                 :cpf => "conditional_particle_filter")
    o.pruning && haskey(names, a) && error("$(names[a]): pruning is not yet implemented.")
    if a == :apf
        o.resampling_method == :smooth && error("auxiliary_particle_filter: resampling_method=smooth is not supported.")
        o.pruning && o.order == 3 &&
            error("auxiliary_particle_filter: pruning is not supported at order 3 (MATLAB Dynare 7.2 stops at an undefined variable, ghx)")
    elseif a == :gmf
        o.distribution == :montecarlo && error("The montecarlo approximation for the distribution is not implemented.")
        o.proposal == :montecarlo && error("The montecarlo approximation for the proposal is not implemented.")
        o.resampling_method == :smooth && error("Particle = 0 is incompatible with the resampling_method=smooth method!")
    elseif a == :cpf
        o.simulation_pruning &&
            error("iterate_law_of_motion: with pruning, the components of the augmented pruned state space are an required input " *
                  "(filter_algorithm = cpf is not available with the option pruning of estimation)")
        o.proposal == :montecarlo && o.number_of_particles % 10 != 0 &&
            error("conditional_particle_filter: with proposal_approximation = montecarlo, number_of_particles must be a multiple of 10")
    end
    samples = a in (:sis, :apf, :cpf) || a == :gf && o.distribution == :montecarlo
    samples && o.resampling == :generic && @warn "resampling = generic: as in MATLAB Dynare, the particles are resampled when their effective number is " *
        "below resampling_threshold times the number of observations (not of particles, as the manual says)" *
        (a == :sis ? ", and the sis filter doesn't move the particles to the next period until they are resampled" : "")
    (samples && o.resampling != :none || a == :gmf) && o.resampling_method == :stratified &&
        @warn "resampling_method = stratified: as in MATLAB Dynare 7.2, the draws are cumulated products of uniform numbers, not ordered uniform numbers: " *
              "almost every new particle is a copy of the first ones. Use kitagawa"
    return nothing
end
