import Base: findfirst
using Distributions
import Distributions: pdf, logpdf, cdf

include("../distributions/inversegamma1.jl")

include("generalized_priors.jl")

# prior!() function

# alias for InverseGamma distribution
InverseGamma2 = InverseGamma

struct corr
    s1::Symbol
    s2::Symbol
    function corr(s1_arg, s2_arg)
        s1 = s1_arg
        s2 = s2_arg
        new(s1, s2)
    end 
end 

struct stdev
    s::Symbol
    function stdev(s_arg::Symbol)
        s = s_arg
        new(s)
    end
end

struct variance
    s::Symbol
    function stdev(s_arg::Symbol)
        s = s_arg
        new(s)
    end
end

"""
     prior!(s::Symbol; shape::{<:Distributions}, initialvalue::Union{Real,Missing}=missing, mean::Union{Real,Missing}=missing, stdev::Union{Real,Missing}=missing, domain=[], variance ::Union{Real,Missing}=missing, context::Context=context)
     prior!(s::stdev; shape::{<:Distributions}, initialvalue::Union{Real,Missing}=missing, mean::Union{Real,Missing}=missing, stdev::Union{Real,Missing}=missing, domain=[], variance ::Union{Real,Missing}=missing, context::Context=context)
     prior!(s::variance; shape::{<:Distributions}, initialvalue::Union{Real,Missing}=missing, mean::Union{Real,Missing}=missing, stdev::Union{Real,Missing}=missing, domain=[], variance ::Union{Real,Missing}=missing, context::Context=context)
     prior!(s::corr; shape::{<:Distributions}, initialvalue::Union{Real,Missing}=missing, mean::Union{Real,Missing}=missing, stdev::Union{Real,Missing}=missing, domain=[], variance ::Union{Real,Missing}=missing, context::Context=context)

generates a prior for a symbol of a parameter, the standard deviation (`stdev`) or the variance (`variance`) of an exogenous variable or an endogenous variable (measurement error) or the correlation (`corr`) between 2 endogenous or exogenous variables

# Keyword arguments
- `shape <: Distributions`: the shape of the prior distribution (`Beta`, `InvertedGamma`, `InvertedGamma1`, `Gamma`, `Normal`, `Uniform`, `Weibull`) [required]
- `context::Context=context`: context in which the prior is declared
- `domain::Vector{<:Real}=Float64[]`: domain for a uniform distribution
- `initialvalue::Union{Real,Missing}=missing`: initialvalue for mode finding or MCMC iterations
- `mean::Union{Real,Missing}=missing`: mean of the prior distribution
- `stdev::Union{Real,Missing}=missing`: stdev of the prior distribution
- `variance::Union{Real,Missing}=missing`: variance of the prior distribution
"""
    prior!(s; 
           shape, 
           initialvalue::Union{Real,Missing}=missing, 
           mean::Union{Real,Missing}=missing, 
           stdev::Union{Real,Missing}=missing, 
           domain=[], variance ::Union{Real,Missing}=missing, 
           context::Context=context
           )

function prior!(s::Symbol; 
    shape, initialvalue::Union{Real,Missing}=missing, 
    mean::Union{Real,Missing}=missing, 
    stdev::Union{Real,Missing}=missing, 
    domain=[], variance ::Union{Real,Missing}=missing, 
    context::Context=context
    )
    ep = context.work.estimated_parameters
    symboltable = context.symboltable
    name = string(s)
    push!(ep.index, symboltable[name].orderintype)
    push!(ep.name, name)
    push!(ep.initialvalue, initialvalue)
    push!(ep.parametertype, EstParameter)
    prior_(s, shape, mean, stdev, domain, variance, ep)
end
    
function prior!(s::stdev; shape, initialvalue::Union{Real,Missing}=missing, mean::Union{Real,Missing}=missing, stdev::Union{Real,Missing}=missing, domain=[], variance ::Union{Real,Missing}=missing, context::Context=context)
    ep = context.work.estimated_parameters
    symboltable = context.symboltable
    varobs = context.work.observed_variables
    name = string(s.s)
    push!(ep.name, name)
    push!(ep.initialvalue, initialvalue)
    if symboltable[name].symboltype == Exogenous
        index = symboltable[name].orderintype
        push!(ep.index, (index => index))
        push!(ep.parametertype, EstSDShock)
    elseif symboltable[name].symboltype == Endogenous
        index = observed_variable_index(name, varobs)
        push!(ep.index, (index => index))
        push!(ep.parametertype, EstSDMeasurement)
    else
        error("Wrong symboltype")
    end 
    prior_(s, shape, mean, stdev, domain, variance, ep)
end

function prior!(s::variance; shape, initialvalue::Union{Real,Missing}=missing, mean::Union{Real,Missing}=missing, stdev::Union{Real,Missing}=missing, domain=[], variance ::Union{Real,Missing}=missing, context::Context=context)
    ep = context.work.estimated_parameters
    symboltable = context.symboltable
    varobs = context.work.observed_variables
    name = string(s.s)
    push!(ep.name, name)
    push!(ep.initialvalue, initialvalue)
    if symboltable[name].symboltype == Exogenous
        index = symboltable[name].orderintype
        push!(ep.index, (index => index))
        push!(ep.parametertype, EstVarShock)
    elseif symboltable[name].symboltype == Endogenous
        index = observed_variable_index(name, varobs)
        push!(ep.index, (index => index))
        push!(ep.parametertype, EstVarMeasurement)
    else
        error("Wrong symboltype")
    end 
    prior_(s, shape, mean, stdev, domain, variance, ep)
end

function prior!(s::corr; shape, initialvalue::Union{Real,Missing}=missing, mean::Union{Real,Missing}=missing, stdev::Union{Real,Missing}=missing, domain=[], variance ::Union{Real,Missing}=missing, context::Context=context)
    ep = context.work.estimated_parameters
    symboltable = context.symboltable
    varobs = context.work.observed_variables
    name1 = string(s.s1)
    name2 = string(s.s2)
    push!(ep.name, (name1 => name2))
    push!(ep.initialvalue, initialvalue)
    if symboltable[name1].symboltype == Exogenous
        index1 = symboltable[name1].orderintype
        index2 = symboltable[name2].orderintype
        push!(ep.index, (index1 =>index2))
        push!(ep.parametertype, EstCorrShock)
    elseif symboltable[name1].symboltype == Endogenous
        index1 = observed_variable_index(name1, varobs)
        index2 = observed_variable_index(name2, varobs)
        push!(ep.index, (index1 =>index2))
        push!(ep.parametertype, EstCorrMeasurement)
    else
        error("Wrong symboltype")
    end 
    prior_(s, shape, mean, stdev, domain, variance, ep)
end

function prior_(s, shape, mean, stdev, domain, variance, ep)
    if ismissing(variance) && !ismissing(stdev)
        variance = stdev*stdev
    end 
    if shape == Beta
        α, β = beta_specification(mean, variance)
        push!(ep.prior, Beta(α, β))
    elseif shape == Gamma
        α, β = gamma_specification(mean, variance) 
        push!(ep.prior, Gamma(α, β))
    elseif shape == InverseGamma1
        α, β = inverse_gamma_1_specification(mean, variance) 
        push!(ep.prior, InverseGamma1(α, β))
    elseif shape == InverseGamma2
        α, β = inverse_gamma_2_specification(mean, variance)
        push!(ep.prior, InverseGamma(α, β))
    elseif shape == Normal
        push!(ep.prior, Normal(mean, stdev))
    elseif shape == Uniform
        if isempty(domain)
            a, b = uniform_specification(mean, variance)
        else
            a, b = domain
        end 
        push!(ep.prior, Uniform(a, b))
    elseif shape == Weibull
        α, β = weibull_specification(mean, variance)
        isnan(α) && error("Weibull prior for $(s): the shape and scale parameters can't be computed from the expectation and the variance")
        push!(ep.prior, Weibull(α, β))
    else
        error("Unknown prior shape")
    end 
    push_declared_moments!(ep, ismissing(mean) ? Distributions.mean(ep.prior[end]) : mean,
                           !ismissing(stdev) ? stdev : !ismissing(variance) ? sqrt(variance) : Distributions.std(ep.prior[end]),
                           (shape == Uniform && !isempty(domain) ? domain : (NaN, NaN))...)
end         

#=
function get_index_name(s::Symbol, symboltable::SymbolTable)
    name = String(s)
    index = symboltable[name].orderintype
    return (index, name)
end 
=#

# plot_priors: src/estimation/posterior_graphs.jl

"""
    plot_prior_posterior(chains; context::Context=context)

plots priors posterios and mode if computed on the same plots

# Keyword arguments
- `context::Context=context`: context used to get the estimation results

# Output
- the plots are saved in `./<modfilename>/Graphs/PriorPosterior_<x>.png`
"""
function plot_prior_posterior(chains; context::Context=context)
    ep = context.work.estimated_parameters
    mode = context.results.model_results[1].estimation.posterior_mode
    names = get_parameter_names(ep)
    @assert length(ep.prior) > 0 "There is no defined prior"
    @assert length(chains) > 0 "There is no MCMC chain"

    path = "$(context.modfileinfo.modfilepath)/graphs/"
    mkpath(path)
    filename = "$(path)/PriorPosterior"
    nprior = length(ep.prior)
    (nbplt, nr, nc, lr, lc, nstar) = pltorg(nprior)
    ivars = collect(1:nr*nc)
    for p = 1:nbplt-1
        filename1 = "$(filename)_$(p).png"
        plot_panel_prior_posterior(
            ep.prior,
            chains,
            mode,
            names,
            ivars,
            nr,
            nc,
            filename1
        )
        ivars .+= nr * nc
    end
    ivars = ivars[1:nstar]
    filename = "$(filename)_$(nbplt).png"
    plot_panel_prior_posterior(
        ep.prior,
        chains,
        mode,
        names,
        ivars,
        lr,
        lc,
        filename
    )
end

function plot_panel_prior_posterior(
    prior,
    chains,
    mode,
    ylabels,
    ivars,
    nr,
    nc,
    filename;
    kwargs...
)
sp = [Plots.plot(showaxis = false, ticks = false, grid = false) for i = 1:nr*nc]
for (i, j) in enumerate(ivars)
    posterior_density = kde(vec(get(chains, Symbol(ylabels[j]))[1].data))
    
    sp[i] = Plots.plot(prior[j], title = ylabels[j], labels = "Prior", kwargs...)
    plot!(posterior_density, labels = "Posterior")
end

pl = Plots.plot(sp..., layout = (nr, nc), size = (900, 900), plot_title = "Prior and posterior distributions")
graph_display(pl)
savefig(filename)
end



# Dynare estimated_parameters statement
struct Parameters
    symbols::Vector{Symbol}
    calibrations::Vector{Float64}
    distributions::Vector{Distribution}
    index::Vector{Int}
    initialvalues::Vector{Float64}
    mh_scale::Vector{Float64}
    optim_lb::Vector{Float64}
    optim_ub::Vector{Float64}
    posteriormodes::Vector{Float64}
    posteriormeans::Vector{Float64}
    posteriormedian::Vector{Float64}
    posteriorHPI::Matrix{Float64}
    transformfrombasic::Vector{Function}
    transformtobasic::Vector{Function}
    function Parameters()
        symbols = Vector{Symbol}(undef, 0)
        calibrations = Vector{Float64}(undef, 0)
        distributions = Vector{Distribution}(undef, 0)
        index = Vector{Int}(undef, 0)
        initialvalues = Vector{Float64}(undef, 0)
        mh_scale = Vector{Float64}(undef, 0)
        optim_lb = Vector{Float64}(undef, 0)
        optim_ub = Vector{Float64}(undef, 0)
        posteriormodes = Vector{Float64}(undef, 0)
        posteriormeans = Vector{Float64}(undef, 0)
        posteriormedian = Vector{Float64}(undef, 0)
        posteriorHPI = Matrix{Float64}(undef, 0, 2)
        transformfrombasic = Vector{Function}(undef, 0)
        transformtobasic = Vector{Function}(undef, 0)
        new(
            symbols,
            calibrations,
            distributions,
            index,
            initialvalues,
            mh_scale,
            optim_lb,
            optim_ub,
            posteriormodes,
            posteriormeans,
            posteriormedian,
            posteriorHPI,
            transformfrombasic,
            transformtobasic,
        )
    end
end

"""
    observed_variable_index(name, varobs)

The position of `name` in `varobs`, for a measurement error. An endogenous variable that is not
observed raises MATLAB's error (estimation/set_prior.m, Dynare 7.2), also for the correlation of
two measurement errors, where MATLAB 7.2 instead silently scales the variance of the measurement
error of the observed variable, or stops on a size mismatch (pydynare #418).
"""
function observed_variable_index(name, varobs)
    k = findfirst(==(name), varobs)
    k === nothing &&
        error("The variable $name has to be declared as observable since you assume a measurement error on it.")
    return k
end

function parse_estimated_parameters!(context::Context, fields::Dict{String,Any})
    parameters = context.work.estimated_parameters
    symboltable = context.symboltable
    foreach(p -> check_estimated_skew(p, "estimated_params"), fields["params"])
    check_estimated_params_priors(context, fields["params"])
    for p in fields["params"]
        if "param" in keys(p)
            push!(parameters.name, p["param"])
            push!(parameters.index, symboltable[p["param"]].orderintype)
            push!(parameters.parametertype, EstParameter)
        elseif "var" in keys(p)
            push!(parameters.name, p["var"])
            if is_endogenous(p["var"], symboltable)
                k = observed_variable_index(p["var"], context.work.observed_variables)
                push!(parameters.index, Pair(k, k))
                push!(parameters.parametertype, EstSDMeasurement)
            elseif is_exogenous(p["var"], symboltable)
                k = symboltable[p["var"]].orderintype
                push!(parameters.index, Pair(k, k))
                push!(parameters.parametertype, EstSDShock)
            else
                error("unknown variable type: $(p["var"])")
            end
        elseif "var1" in keys(p)
            push!(parameters.name, (p["var1"] => p["var2"]))
            if is_endogenous(p["var1"], symboltable)
                k1 = observed_variable_index(p["var1"], context.work.observed_variables)
                k2 = observed_variable_index(p["var2"], context.work.observed_variables)
                push!(parameters.index, Pair(k1, k2))
                push!(parameters.parametertype, EstCorrMeasurement)
            elseif is_exogenous(p["var1"], symboltable)
                k1 = symboltable[p["var1"]].orderintype
                k2 = symboltable[p["var2"]].orderintype
                push!(parameters.index, Pair(k1, k2))
                push!(parameters.parametertype, EstCorrShock)
            else
                error("unknown variable type: $(p["var1"])")
            end
        else
            error("Unrecognized parameter name")
        end
        initval = dynare_parse_eval(p["init_val"], context)
        if isnan(initval)
            push!(parameters.initialvalue, missing)
        else
            push!(parameters.initialvalue, initval)
        end
            #=
        push!(parameters.optim_lb, dynare_parse_eval(p["lower_bound"], context))
        push!(parameters.optim_ub, dynare_parse_eval(p["upper_bound"], context))
        push!(
            parameters.transformfrombasic,
            get_transformfrombasic(Val(p["prior_distribution"]), p["3"], p["4"]),
        )
        push!(
            parameters.transformtobasic,
            get_transformtobasic(Val(p["prior_distribution"]), p["3"], p["4"]),
        )
        push!(parameters.mh_scale, dynare_parse_eval(p["scale"], context))
        =#
        push!(
            parameters.prior,
            parse_prior_distribution(Val(p["prior_distribution"]), p),
        )
        push_parameter_bounds!(parameters, p, context)
        push_declared_moments!(parameters, (Float64(dynare_parse_eval(p[k], context)) for k in ("mean", "std", "p3", "p4"))...)
    end
end

"""
    push_parameter_bounds!(parameters, p, context)

Bounds of the estimated parameter `p`: those of its prior (MATLAB: prior_bounds.m with prior_trunc = 0, the default, after
set_prior.m fills the defaults), intersected with the bounds given in estimated_params
([`estimation_bounds`](@ref)). `p3` and `p4` are the support of a beta or uniform prior, `p3` the lower bound
of a gamma, inverse gamma or Weibull prior (MATLAB ignores `p4` there), both only bounds for a normal prior.
"""
function push_parameter_bounds!(parameters, p, context)
    d = parameters.prior[end]
    lb = Float64(minimum(d))
    ub = Float64(maximum(d))
    if p["prior_distribution"] == 3
        p3 = dynare_parse_eval(p["p3"], context)
        p4 = dynare_parse_eval(p["p4"], context)
        isnan(p3) || (lb = Float64(p3))
        isnan(p4) || (ub = Float64(p4))
    end
    push!(parameters.prior_lower_bound, lb)
    push!(parameters.prior_upper_bound, ub)
    lower, upper = estimation_bounds(parameters.parametertype[end], lb, ub, dynare_parse_eval(p["lower_bound"], context),
                                     dynare_parse_eval(p["upper_bound"], context))
    push!(parameters.lower_bound, lower)
    push!(parameters.upper_bound, upper)
end

function Base.findfirst(pattern::String, collection::Vector{Union{String, Pair{String, String}}})
    for (i, element) in enumerate(collection)
        if pattern == element
            return i
        end 
    end 
    return nothing
end 

function parse_estimated_parameter_init!(context::Context, fields::Dict{String,Any})
    parameters = context.work.estimated_parameters
    np = length(parameters)
    for p in fields["params"]
        check_estimated_skew(p, "estimated_params_init")
        k, what, _ = estimated_param_position(parameters, p)
        if isnothing(k)
            error("estimated_params_init: $what hasn't been declared as an estimated parameter")
        else
            parameters.initialvalue[k] = dynare_parse_eval(p["init_val"], context)
        end
    end
end 

function get_basic_parameters(p::Dict{String,Any})
    if "param" in keys(p)
        name = p["param"]
    elseif "var" in keys(p)
        name = "stderr $(p["var"])"      # MATLAB's name, for the messages
    elseif "var1" in keys(p)
        name = (p["var1"] => p["var2"])
    else
        error("Estimation needs a datafile or an AxisArrayTable")
    end
    return (
        μ = dynare_parse_eval(p["mean"], context),
        σ = dynare_parse_eval(p["std"], context),
        p3 = dynare_parse_eval(p["p3"], context),
        p4 = dynare_parse_eval(p["p4"], context),
        lb = dynare_parse_eval(p["lower_bound"], context),
        ub = dynare_parse_eval(p["upper_bound"], context),
        name = name,
    )
end

# The priors of estimated_params (matlab/estimation/set_prior.m, Dynare 7.2): p3 and p4 as in
# push_parameter_bounds!. With the default bounds the priors are those of Distributions.jl.

prior_message_name(name) = name isa Pair ? "corr $(name[1]), $(name[2])" : name

function parse_prior_distribution(::Val{1}, p)
    μ, σ, p3, p4, lb, ub, name = get_basic_parameters(p)
    a = isnan(p3) ? 0.0 : Float64(p3)
    b = isnan(p4) ? 1.0 : Float64(p4)
    pname = prior_message_name(name)
    α, β = beta_specification(μ, σ * σ; lb = a, ub = b, name = pname)
    # MATLAB stops later, in initial_estimation_checks.m, with the first part of this message
    α > 0 && β > 0 || error("The initial value of the prior is -Inf: the beta prior of $pname has no density (mean $μ, standard deviation $σ, bounds $a and $b)")
    d = Beta(α, β)
    return a == 0 && b == 1 ? d : GeneralizedPrior(d, a, b, Float64(μ), Float64(σ))
end

function parse_prior_distribution(::Val{2}, p)
    μ, σ, p3, p4, lb, ub, name = get_basic_parameters(p)
    a = isnan(p3) ? 0.0 : Float64(p3)
    pname = prior_message_name(name)
    α, θ = gamma_specification(μ, σ*σ; lb = a, name = pname)
    # as for the beta prior
    α > 0 || error("The initial value of the prior is -Inf: the expectation of the gamma prior of $pname is its lower bound $a")
    d = Gamma(α, θ)
    return a == 0 ? d : GeneralizedPrior(d, a, Inf, Float64(μ), Float64(σ))
end

function parse_prior_distribution(::Val{3}, p)
    μ, σ, p3, p4, lb, ub, name = get_basic_parameters(p)
    d = Normal(μ, σ)
end

# Inverse gamma 1
function parse_prior_distribution(::Val{4}, p)
    μ, σ, p3, p4, lb, ub, name = get_basic_parameters(p)
    a = isnan(p3) ? 0.0 : Float64(p3)
    α, θ = inverse_gamma_1_specification(μ, σ*σ; lb = a, name = prior_message_name(name))
    d = InverseGamma1(α, θ)
    # mean(d) is Γ(α - 1/2)/Γ(α) in Float64: not finite above α = 171 (a small standard deviation); the declared
    # moments are used then
    return a == 0 && isfinite(mean(d)) ? d : GeneralizedPrior(d, a, Inf, Float64(μ), Float64(σ))
end

# Uniform: p3 and p4, or the mean and the standard deviation if one of them is missing
# (uniform_specification.m; the errors of check_estimated_params_priors come first)
function parse_prior_distribution(::Val{5}, p)
    μ, σ, p3, p4, lb, ub, name = get_basic_parameters(p)
    if isnan(p3) || isnan(p4)
        a, b = uniform_specification(μ, σ*σ)
    else
        a, b = p3, p4
        a < b || error("The lower bound p3 = $a of the uniform prior of $(prior_message_name(name)) must be below its upper bound p4 = $b")
    end
    d = Uniform(a, b)
end

# Inverse gamma 2
function parse_prior_distribution(::Val{6}, p)
    μ, σ, p3, p4, lb, ub, name = get_basic_parameters(p)
    a = isnan(p3) ? 0.0 : Float64(p3)
    pname = prior_message_name(name)
    α, θ = inverse_gamma_2_specification(μ, σ*σ; lb = a, name = pname)
    # MATLAB takes the logarithm of the negative scale (inverse_gamma_2_specification) and stops in
    # initial_estimation_checks.m with the first part of this message
    θ > 0 || error("Prior density is a complex number: the expectation $μ of the inverse gamma (type 2) prior of $pname must be positive")
    d = InverseGamma(α, θ)
    return a == 0 ? d : GeneralizedPrior(d, a, Inf, Float64(μ), Float64(σ))
end

# Weibull: p3 (default 0) is the lower bound, a shift of the distribution; p4 is ignored
# (set_prior.m, priordens.m, prior_bounds.m in MATLAB Dynare 7.2)
function parse_prior_distribution(::Val{8}, p)
    μ, σ, p3, p4, lb, ub, name = get_basic_parameters(p)
    shift = isnan(p3) ? 0.0 : p3
    pname = prior_message_name(name)
    α, θ = weibull_specification(μ, σ*σ; lb = shift, name = pname)
    isnan(α) && error("Weibull prior for $pname: the shape and scale parameters can't be computed from the expectation $μ and the standard deviation $σ")
    d = shift == 0 ? Weibull(α, θ) : Weibull(α, θ) + shift
end

function get_transformfrom(::Val{1}, p3, p4)
    if p3 == 0.0 && p4 == 1.0
        return (identity, (x) -> 1)
    else
        return ((x) -> (x - p3) / (p4 - p3), (x) -> p4 - p3)
    end
end

function get_transformto(::Val{1}, p3, p4)
    if p3 == 0.0 && p4 == 1.0
        return identity
    else
        return (x) -> x * (p4 - p3) + p3
    end
end

function get_transformfrom(::Val{2}, p3, p4)
    if p3 == 0.0 && p4 == 1.0
        return identity
    else
        return (x) -> x - p3
    end
end

function get_transformto(::Val{2}, p3, p4)
    if p3 == 0.0 && p4 == 1.0
        return identity
    else
        return (x) -> x + p3
    end
end
