# The model_comparison command: posterior odds ratios and posterior probabilities of several estimated models.
# Ported from matlab/estimation/model_comparison.m and matlab/dyntable.m (Dynare 7.2; Dynare Team, GPL-3+).
#
# Not ported: the LaTeX table (options_.TeX: Dynare.jl has no tex option).

"""
    ModelComparisonResults

The results of the last `model_comparison` command (`context.workspaces[:model_comparison]`), MATLAB's
`oo_.Model_Comparison`: one entry per model, in the order of the command. `results["m1"]` gives those of the model
`m1` under MATLAB's field names (`Prior`, `Log_Marginal_Density`, `Bayes_Ratio`, `Posterior_Odds_Ratio`,
`Posterior_Model_Probability`).

- `models`: the names, without folder and extension; `sources`: the file each density was read from (empty: the
  current model);
- `estimator`: `"LaplaceApproximation"` or `"ModifiedHarmonicMean"`;
- `prior`: the prior probabilities, rescaled to sum to one;
- `bayes_ratio`: as MATLAB computes it. With prior probabilities (a `.mod` file always gives some: 1 for a model
  without a value) it is the posterior odds ratio relative to the first model, the ratio of the marginal densities
  *times that of the priors*, although the manual describes it as the ratio of the marginal densities. The two are equal
  with equal priors;
- `posterior_odds_ratio`: `nothing` with prior probabilities, as in MATLAB.
"""
struct ModelComparisonResults
    models::Vector{String}
    sources::Vector{String}
    estimator::String
    prior::Vector{Float64}
    log_marginal_density::Vector{Float64}
    bayes_ratio::Vector{Float64}
    posterior_odds_ratio::Union{Nothing, Vector{Float64}}
    posterior_model_probability::Vector{Float64}
end

function Base.getindex(r::ModelComparisonResults, model::AbstractString)
    i = findlast(==(model), r.models)      # a model named twice: the last one, as MATLAB's structure
    i === nothing && throw(KeyError(model))
    v = (Prior = r.prior[i], Log_Marginal_Density = r.log_marginal_density[i], Bayes_Ratio = r.bayes_ratio[i])
    r.posterior_odds_ratio === nothing || (v = merge(v, (Posterior_Odds_Ratio = r.posterior_odds_ratio[i],)))
    return merge(v, (Posterior_Model_Probability = r.posterior_model_probability[i],))
end

const MODEL_COMPARISON_ESTIMATORS = Dict(
    "laplace" => ("LaplaceApproximation", "Laplace approximation", "Laplace approximation"),
    "modifiedharmonicmean" => ("ModifiedHarmonicMean", "Modified Harmonic Mean Estimator", "modified harmonic mean estimate"),
)

# the statement of the .mod file
function model_comparison!(context::Context, field::Dict{String, Any})
    for (k, v) in get(field, "options", Dict{String, Any}())
        k == "mc_marginal_density" || error("model_comparison: option $k is not supported")
        # MATLAB's options_.mc_marginal_density stays for the model_comparison commands that follow
        context.workspaces[:mc_marginal_density] = String(v)
    end
    models = field["filename_list"]
    # (MATLAB's exponents D and d are accepted in a .mod file)
    priors = [parse(Float64, replace(string(m["prior"]), r"[dD]" => "e")) for m in models]
    return model_comparison!(context, String[m["name"] for m in models]; priors = priors,
                             marginal_density = get(context.workspaces, :mc_marginal_density, "laplace"))
end

"""
    model_comparison!(context, models; priors = nothing, marginal_density = "laplace", display = !current_noprint(context))

Bayesian comparison of the estimated `models`, the command `model_comparison` (matlab/estimation/model_comparison.m,
Dynare 7.2). `priors`: prior probabilities of the models, rescaled if they don't sum to one; `nothing`: equal
probabilities, with the Bayes ratio and the posterior odds ratio in separate rows. `marginal_density`: `"laplace"` or
`"modifiedharmonicmean"`. Returns the [`ModelComparisonResults`](@ref), also kept in
`context.workspaces[:model_comparison]`; if a model has no such density, prints MATLAB's message and returns
`nothing`, and the results of an earlier command stay.

A model is named as in MATLAB, `m1` or `'m1.mod'`, or with a folder, `'folder/m1'`. The densities of the current model
are those of `context`. Those of the others are read from the files of an earlier run, looked for in the folder of the
current `.mod` file, then in the current folder: Dynare.jl's `m1/output/m1.jls` or, if there is none, MATLAB Dynare's
`m1/Output/m1_results.mat`.
"""
function model_comparison!(context::Context, models::AbstractVector{<:AbstractString};
                           priors::Union{Nothing, AbstractVector{<:Real}} = nothing,
                           marginal_density::AbstractString = "laplace", display::Bool = !current_noprint(context))
    n = length(models)
    n > 0 || error("model_comparison: no model given")
    haskey(MODEL_COMPARISON_ESTIMATORS, lowercase(marginal_density)) ||
        error("model_comparison: unknown marginal_density $marginal_density (laplace or modifiedharmonicmean)")
    estimator, in_title, in_message = MODEL_COMPARISON_ESTIMATORS[lowercase(marginal_density)]
    print("\n\n")
    if priors === nothing
        prior = fill(1 / n, n)
    else
        length(priors) == n || error("model_comparison: $n models and $(length(priors)) prior probabilities")
        any(<(0), priors) && error("model_comparison: a prior probability is negative")
        prior = Vector{Float64}(priors)
        if abs(sum(prior) - 1) > 1e-6
            if !all(==(1), prior)
                println("model_comparison:: The user supplied prior distribution over models is improper...")
                println("model_comparison:: The distribution is automatically rescaled!")
            end
            prior ./= sum(prior)
        end
    end
    density = zeros(n)
    sources = Vector{String}(undef, n)
    for i in 1:n
        value, sources[i], ml = model_marginal_density(context, models[i], estimator)
        if value === nothing
            println(ml ? "MODEL_COMPARISON: Model comparison is a Bayesian approach and does not support models estimated with ML" :
                    "MODEL_COMPARISON: I can't find the $in_message associated to model $(models[i])")
            isempty(sources[i]) || @info "model_comparison: $(models[i]) was read from $(sources[i])"
            return nothing
        end
        density[i] = value
    end
    # the numerator and the denominator of the probabilities are divided by the largest term (overflow); MATLAB's max
    # ignores NaN
    lmpd = log.(prior) .+ density
    elmpd = exp.(lmpd .- nanmax_matlab(lmpd))
    probability = elmpd ./ sum(elmpd)
    odds = exp.(lmpd .- lmpd[1])
    names = String[split_model_name(m)[2] for m in models]
    results = priors === nothing ?
        ModelComparisonResults(names, sources, estimator, prior, density, exp.(density .- density[1]), odds, probability) :
        ModelComparisonResults(names, sources, estimator, prior, density, odds, nothing, probability)
    context.workspaces[:model_comparison] = results
    display && print(model_comparison_table(results, "Model Comparison (based on $in_title)"))
    return results
end

# 'folder/m1.mod' -> ("folder/m1", "m1") (get_model_name_without_path, get_model_name_without_extension; the
# extension .mod or .dyn in any case, as model_comparison.m reads the files)
function split_model_name(name::AbstractString)
    path = replace(replace(name, '\\' => '/'), r"\.(mod|dyn)$"i => "")
    return path, String(last(split(path, '/')))
end

"""
    model_marginal_density(context, model, estimator) -> (value, source, ml)

The log marginal density `estimator` of `model`, `nothing` if it has none, the file read (empty: the current model),
and whether the model was estimated by maximum likelihood (MATLAB's files only).
"""
function model_marginal_density(context::Context, model::AbstractString, estimator::AbstractString)
    path, name = split_model_name(model)
    current = abspath(context.modfileinfo.modfilepath)
    folders = unique(abspath.([joinpath(dirname(current), path), path]))
    # MATLAB compares the names without the folders: there 'folder/m1' is the current model if that one is called m1
    if first(folders) == current
        return get(context.results.model_results[1].estimation.marginal_density, estimator, nothing), "", false
    end
    for folder in folders
        file = joinpath(folder, "output", name * ".jls")
        isfile(file) && return (saved_context_density(file, estimator), file, false)
        for output in ("Output", "output")
            file = joinpath(folder, output, name * "_results.mat")
            isfile(file) && return matlab_results_density(file, estimator)
        end
    end
    error("model_comparison: no results of model $model: neither output/$name.jls (Dynare.jl) nor " *
          "Output/$(name)_results.mat (MATLAB Dynare) in $(join(folders, " or ")). Run $name.mod first.")
end

function saved_context_density(file, estimator)
    c = try
        deserialize(file)
    catch e
        error("model_comparison: can't read $file, saved by another version of Dynare.jl or of Julia? Run the model " *
              "again. (" * first(sprint(showerror, e), 300) * ")")
    end
    c isa Context || error("model_comparison: $file is not a Dynare.jl saved context")
    return get(c.results.model_results[1].estimation.marginal_density, estimator, nothing)
end

function matlab_results_density(file, estimator)
    oo = MAT.matopen(f -> haskey(f, "oo_") ? read(f, "oo_") : nothing, file)
    oo isa AbstractDict || error("model_comparison: $file contains no oo_")
    densities = get(oo, "MarginalDensity", nothing)
    value = densities isa AbstractDict ? get(densities, estimator, nothing) : nothing
    value === nothing && return nothing, file, haskey(oo, "mle_mode")
    value isa Real || error("model_comparison: oo_.MarginalDensity.$estimator of $file is not a real number")
    return Float64(value), file, false
end

function model_comparison_table(r::ModelComparisonResults, title)
    rows = ["Priors" => r.prior, "Log Marginal Density" => r.log_marginal_density, "Bayes Ratio" => r.bayes_ratio]
    r.posterior_odds_ratio === nothing || push!(rows, "Posterior Odds Ratio" => r.posterior_odds_ratio)
    push!(rows, "Posterior Model Probability" => r.posterior_model_probability)
    return dyntable_text(title, ["Model"; r.models], first.(rows), permutedims(reduce(hcat, last.(rows))), 0, 15, 6)
end

"""
    dyntable_text(title, headers, labels, values, label_width, val_width, val_precis)

The text of a table as matlab/dyntable.m (Dynare 7.2) prints it. `headers`: that of the labels, then one per column.
"""
function dyntable_text(title, headers, labels, values, label_width, val_width, val_precis)
    label_width = max(maximum(length, [headers[1]; labels]) + 2, label_width)
    finite = abs.(filter(isfinite, values))
    values_length = isempty(finite) ? 4 : Int(max(ceil(maximum(log10, finite)), 1)) + val_precis + 1
    any(<(0), values) && (values_length += 1)
    val_width = max(max(maximum(length, headers[2:end]), values_length) + 2, val_width)
    number = Printf.Format("%$(val_width).$(val_precis)f")
    io = IOBuffer()
    print(io, "\n\n", title, "\n", rpad(headers[1], label_width), lpad.(headers[2:end], val_width)..., "\n")
    for (i, label) in enumerate(labels)
        print(io, rpad(label, label_width), (Printf.format(number, v) for v in values[i, :])..., "\n")
    end
    return String(take!(io))
end
