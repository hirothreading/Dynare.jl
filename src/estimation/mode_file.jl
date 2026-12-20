# The mode_file option of estimation: read a posterior mode saved by MATLAB Dynare (a _mode.mat
# file) or by Dynare.jl (a saved context, <model>/output/<model>.jls).
# Ported from matlab/utilities/estimation/check_mode_file.m and
# matlab/estimation/dynare_estimation_1.m (Dynare 7.2).

import MAT

"""
    ModeFile

The contents of a mode file: `xparam1`, the mode, with the names of its parameters in MATLAB
Dynare's spelling (`stderr e`, `corr e1, e2`, parameter names); `hh`, the Hessian of minus the
log posterior kernel at the mode (MATLAB files), or `nothing`; `invhess`, its inverse (Dynare.jl
files), or `nothing`; `path`, the file read.
"""
struct ModeFile
    xparam1::Vector{Float64}
    parameter_names::Union{Nothing, Vector{String}}
    hh::Union{Nothing, Matrix{Float64}}
    invhess::Union{Nothing, Matrix{Float64}}
    path::String
end

"""
    resolve_mode_file(mode_file, moddir)

The file named by the `mode_file` option. A relative name is looked for in the folder of the
`.mod` file `moddir`, then in the current folder. A name ending in `.mat` is a MATLAB Dynare mode
file and a name ending in `.jls` a Dynare.jl saved context. Without an extension, as MATLAB's
`load`, `<name>.mat` is tried, then `<name>.jls`, then, for the folder of a model that Dynare.jl
has run, `<name>/output/<name>.jls`.
"""
function resolve_mode_file(mode_file::AbstractString, moddir::AbstractString)
    candidates = isabspath(mode_file) ? [mode_file] : unique([joinpath(moddir, mode_file), mode_file])
    for c in candidates
        ext = lowercase(splitext(c)[2])
        if ext in (".mat", ".jls")
            isfile(c) && return c
        else
            for e in (".mat", ".jls")
                isfile(c * e) && return c * e
            end
            if isdir(c)
                f = joinpath(c, "output", basename(normpath(c)) * ".jls")
                isfile(f) && return f
            end
        end
    end
    error("estimation: mode_file $mode_file not found (looked in $(join(unique(dirname.(abspath.(candidates))), " and ")))")
end

"""
    read_mode_file(path)

Reads a MATLAB Dynare mode file (`.mat`: the variables `xparam1`, `hh` if saved, and
`parameter_names`, as matlab/estimation/dynare_estimation_1.m saves them) or a Dynare.jl saved
context (`.jls`: the posterior mode and its covariance). Returns a [`ModeFile`](@ref).
"""
function read_mode_file(path::AbstractString)
    if lowercase(splitext(path)[2]) == ".mat"
        vars = MAT.matread(path)
        haskey(vars, "xparam1") || error("estimation: the mode_file $path contains no xparam1")
        # MAT.jl returns a 1x1 matrix as a number
        as_vector(v) = v isa Number ? [Float64(v)] : Float64.(vec(v))
        as_matrix(v) = v isa Number ? fill(Float64(v), 1, 1) : Matrix{Float64}(v)
        as_names(v) = v isa AbstractString ? [String(strip(v))] : [String(strip(string(s))) for s in vec(v)]
        xparam1 = as_vector(vars["xparam1"])
        names = haskey(vars, "parameter_names") ? as_names(vars["parameter_names"]) : nothing
        hh = haskey(vars, "hh") && !isempty(vars["hh"]) ? as_matrix(vars["hh"]) : nothing
        return ModeFile(xparam1, names, hh, nothing, path)
    else
        c = deserialize(path)
        c isa Context || error("estimation: the mode_file $path is not a Dynare.jl saved context")
        est = c.results.model_results[1].estimation
        isempty(est.posterior_mode) && error("estimation: the saved context $path contains no posterior mode")
        # in MATLAB's order, as a MATLAB mode file
        ep = c.work.estimated_parameters
        perm = matlab_parameter_order(ep)
        names = matlab_parameter_name.(get_parameter_names(ep))[perm]
        invhess = est.posterior_mode_covariance
        invhess = isempty(invhess) ? nothing : Matrix{Float64}(invhess)[perm, perm]
        return ModeFile(Float64.(collect(est.posterior_mode))[perm], names, nothing, invhess, path)
    end
end

# Dynare.jl's names of estimated parameters (get_parameter_names) in MATLAB Dynare's spelling
# (matlab/estimation/set_prior.m)
function matlab_parameter_name(name::AbstractString)
    m = match(r"^Std\((.*)\)$", name)
    m !== nothing && return "stderr " * m.captures[1]
    m = match(r"^Corr\((.*)\)$", name)
    m !== nothing && return "corr " * m.captures[1]
    return String(name)
end

# match_parameter_name_with_stderr in check_mode_file.m: an exact match, or, for "stderr x",
# "x" (mode files of older Dynare versions)
function match_parameter_name_with_stderr(search_name, search_list)
    id = findfirst(==(search_name), search_list)
    id !== nothing && return id
    if length(search_name) > 7 && startswith(search_name, "stderr ")
        id = findfirst(==(strip(search_name[8:end])), search_list)
    end
    return id
end

"""
    check_mode_file(xparam1, names, mf::ModeFile, mode_compute; display = true)

Checks that the mode file `mf` fits the estimated parameters `names` (MATLAB spelling, see
[`ModeFile`](@ref)) and returns `(xparam1, invhess)`: the parameter values, from the mode file
where it has them, and, with `mode_compute = 0`, the inverse Hessian at the mode (otherwise
`nothing`). As MATLAB: with `mode_compute = 0`, every estimated parameter must be in the file (the
file may have more, in any order); with a mode search, the parameters found in the file are its
starting point and the others keep `xparam1` (the initial values or the prior means).
Ported from matlab/utilities/estimation/check_mode_file.m (Dynare 7.2).
"""
function check_mode_file(xparam1, names, mf::ModeFile, mode_compute; display = true)
    xparam1 = Float64.(collect(xparam1))
    n = length(names)
    nf = length(mf.xparam1)
    say(s) = display && println(s)
    file_names = mf.parameter_names
    if file_names === nothing
        n == nf || error("estimation: the mode_file $(mf.path) has no parameter names and estimates $nf " *
                         "parameters, not $n")
        say("The 'mode_file' $(mf.path) has been generated using an older version of Dynare. It cannot " *
            "be verified if it matches the present model. Proceed at your own risk.")
        file_names = collect(String, names)
    end
    length(file_names) == nf || error("estimation: the mode_file $(mf.path) has $nf values and $(length(file_names)) names")
    if n == nf && file_names == names
        md = collect(1:n)
        xd = collect(1:n)
    else
        say("The 'mode_file' $(mf.path) has been generated using another specification of the model or another model!")
        n != nf && say("Your file contains estimates for $nf parameters, while you are attempting to estimate " *
                       "$(n < nf ? "only " : "")$n parameters:")
        xd = Int[]
        md = Int[]
        for i in 1:n
            id = match_parameter_name_with_stderr(names[i], file_names)
            if id === nothing
                say("--> Estimated parameter $(names[i]) is not present in the loaded 'mode_file'" *
                    (n == nf ? "." : " (prior mean or initialized values will be used, if possible)."))
            else
                push!(xd, i)
                push!(md, id)
            end
        end
        if n != nf
            for (i, fname) in enumerate(file_names)
                match_parameter_name_with_stderr(fname, names) === nothing &&
                    say("--> Parameter $fname is not estimated according to the current mod file.")
            end
        end
        if mode_compute == 0
            if n > nf || length(xd) != n
                error("Please change the 'mode_file' option, the list of estimated parameters or set 'mode_compute'>0.")
            end
            n < nf && say("==> Fix mode_file (remove unused parameters).")
        else
            isempty(xd) && error("Please remove the 'mode_file' option.")
        end
    end
    xparam1[xd] = mf.xparam1[md]
    mode_compute == 0 || return xparam1, nothing
    # the inverse Hessian at the mode, as dynare_estimation_1.m computes it from hh (where hh has a
    # nonpositive diagonal entry, MATLAB goes on with complex numbers; Dynare.jl inverts hh
    # directly, as after newrat, and the Laplace approximation is NaN)
    inverse(h) = all(diag(h) .> 0) ? dynare_inverse_hessian(h) : inv(h)
    if mf.hh !== nothing
        invhess = inverse(mf.hh[md, md])
    elseif mf.invhess !== nothing
        # a Dynare.jl file: its covariance, reordered, or the inverse of the Hessian restricted to
        # the estimated parameters
        invhess = length(md) == nf ? mf.invhess[md, md] : inverse(inv(mf.invhess)[md, md])
    else
        error("estimation: the mode_file $(mf.path) contains no Hessian (hh): it can't be used with mode_compute = 0")
    end
    return xparam1, invhess
end
