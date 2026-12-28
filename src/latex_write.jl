# The LaTeX output commands of Dynare: write_latex_definitions, write_latex_parameter_table,
# write_latex_prior_table and collect_latex_files. The preprocessor passes them through as native
# statements (MATLAB lines); DynareParser.jl hands those lines to `latex_native_statement!`.
# The files of write_latex_{original,dynamic,static,steady_state}_model are written by the
# preprocessor itself (src/DynarePreprocessor.jl, `write_latex_model_files`).
# Ported from matlab/latex/{write_latex_definitions, write_latex_parameter_table,
# write_latex_prior_table, collect_latex_files, isbayes}.m (Dynare 7.2). Parity test:
# test/parity/latex.
# Not to be confused with src/latex.jl, which compiles LaTeX documents (figures).

using Dates

const LATEX_NATIVE_COMMANDS = ("write_latex_definitions", "write_latex_parameter_table",
                               "write_latex_prior_table", "collect_latex_files")

# a native line is one of these commands if its first word is one of them
is_latex_native_statement(statement::AbstractString) =
    (m = match(r"^\s*([A-Za-z_]\w*)", statement); m !== nothing && m[1] in LATEX_NATIVE_COMMANDS)

"""
    latex_native_statement!(context, statement)

Runs a native line of the `.mod` file made of the commands `write_latex_definitions`,
`write_latex_parameter_table`, `write_latex_prior_table` and `collect_latex_files`, several of
which may be on one line, with or without empty parentheses (none of them has an option in
MATLAB). Anything else on the line is an error, and nothing on it is then run.
"""
function latex_native_statement!(context::Context, statement::AbstractString)
    commands = String[]
    for piece in split(statement, [';', ','])
        s = strip(piece)
        isempty(s) && continue
        m = match(r"^([A-Za-z_]\w*)\s*(\(\s*\))?$", s)
        (m !== nothing && m[1] in LATEX_NATIVE_COMMANDS) ||
            error("Unsupported statement \"$s\": the commands $(join(LATEX_NATIVE_COMMANDS, ", ")) " *
                  "take no argument and no option")
        push!(commands, m[1])
    end
    for c in commands
        if c == "write_latex_definitions"
            write_latex_definitions(context)
        elseif c == "write_latex_parameter_table"
            write_latex_parameter_table(context)
        elseif c == "write_latex_prior_table"
            write_latex_prior_table(context)
        else
            collect_latex_files(context)
        end
    end
    return nothing
end

# MATLAB's M_.fname (the model's name) and the model's folder (<dir>/<fname>)
latex_fname(context::Context) = basename(context.modfileinfo.modfilepath)

function latex_file(context::Context, suffix::AbstractString)
    folder = joinpath(context.modfileinfo.modfilepath, "latex")
    mkpath(folder)
    return joinpath(folder, latex_fname(context) * suffix)
end

# the names, TeX names and long names of the symbols of a type, in declaration order (auxiliary
# variables included, as in MATLAB's M_.endo_names)
function latex_symbols(context::Context, type::SymbolType)
    entries = [(s.orderintype, name, s.texname, s.longname)
               for (name, s) in context.symboltable if s.symboltype == type]
    sort!(entries, by = first)
    return [(name = e[2], tex = e[3], long = e[4]) for e in entries]
end

# MATLAB's regexprep(s, '_', '\\_')
latex_underscores(s::AbstractString) = replace(s, "_" => "\\_")

"""
    write_latex_definitions(context)

Writes `<model>/latex/<model>_latex_definitions.tex`: tables of the endogenous, exogenous,
exogenous deterministic (if any) variables and parameters with their TeX names and long names.
Ported from matlab/latex/write_latex_definitions.m (Dynare 7.2).
"""
function write_latex_definitions(context::Context)
    tables = Pair{String,SymbolType}["Endogenous" => Endogenous, "Exogenous" => Exogenous]
    context.models[1].exogenous_deterministic_nbr == 0 ||
        push!(tables, "Exogenous Deterministic" => ExogenousDeterministic)
    push!(tables, "Parameters" => Parameter)
    open(latex_file(context, "_latex_definitions.tex"), "w") do io
        header = "\\multicolumn{1}{c}{\\textbf{Variable}} &\n" *
                 "\\multicolumn{1}{c}{\\textbf{\\LaTeX}} &\n" *
                 "\\multicolumn{1}{c}{\\textbf{Description}}\\\\%\n" *
                 "\\hline\\hline%\n"
        for (title, type) in tables
            print(io, "\\begin{center}\n\\begin{longtable}{ccc}\n\\caption{$title}\\\\%\n\\hline%\n",
                  header, "\\endfirsthead\n",
                  "\\multicolumn{3}{c}{{\\tablename} \\thetable{} -- Continued}\\\\%\n\\hline%\n",
                  header, "\\endhead\n")
            for s in latex_symbols(context, type)
                print(io, "\\texttt{$(latex_underscores(s.name))} & \$$(s.tex)\$ & $(latex_underscores(s.long))\\\\\n")
            end
            print(io, "\\hline%\n\\end{longtable}\n\\end{center}\n")
        end
    end
    return nothing
end

"""
    write_latex_parameter_table(context)

Writes `<model>/latex/<model>_latex_parameters.tex`: the current values of the parameters, with
their long names if any parameter has one. Ported from
matlab/latex/write_latex_parameter_table.m (Dynare 7.2).
"""
function write_latex_parameter_table(context::Context)
    symbols = latex_symbols(context, Parameter)
    long_names = any(s -> s.name != s.long, symbols)
    params = context.work.params
    open(latex_file(context, "_latex_parameters.tex"), "w") do io
        print(io, "\\begin{center}\n", long_names ? "\\begin{longtable}{ccc}\n" : "\\begin{longtable}{cc}\n",
              "\\caption{Parameter Values}\\\\%\n",
              "\\toprule%\n",
              "\\multicolumn{1}{c}{\\textbf{Parameter}} &\n",
              "\\multicolumn{1}{c}{\\textbf{Value}} ",
              long_names ? "&\n \\multicolumn{1}{c}{\\textbf{Description}}\\\\%\n" : " \\\\%\n",
              "\\midrule%\n\\endfirsthead\n",
              "\\multicolumn{$(long_names ? 3 : 2)}{c}{{\\tablename} \\thetable{} -- Continued}\\\\%\n",
              "\\midrule%\n",
              "\\multicolumn{1}{c}{\\textbf{Parameter}} &\n",
              "\\multicolumn{1}{c}{\\textbf{Value}} ",
              long_names ? "&\n  \\multicolumn{1}{c}{\\textbf{Description}}\\\\%\n" : "\\\\%\n",
              "\\midrule%\n\\endhead\n")
        for (k, s) in enumerate(symbols)
            value = @sprintf("%4.3f", params[k])
            if long_names
                long = replace(latex_underscores(s.long), "%" => "\\%")
                print(io, "\$$(s.tex)\$ \t & \t $value \t & \t $long\\\\\n")
            else
                print(io, "\$$(s.tex)\$ \t & \t $value \\\\\n")
            end
        end
        print(io, "\\bottomrule%\n\\end{longtable}\n\\end{center}\n")
    end
    return nothing
end

# MATLAB's order of the estimated parameters (set_prior.m): stderr of shocks, stderr of
# measurement errors, correlations of shocks, correlations of measurement errors, parameters
latex_estimated_rank(type) = type in (EstSDShock, EstVarShock) ? 1 :
    type in (EstSDMeasurement, EstVarMeasurement) ? 2 :
    type == EstCorrShock ? 3 : type == EstCorrMeasurement ? 4 : 5

# the TeX name of an estimated parameter (matlab/estimation/get_the_name.m, Dynare 7.2)
function latex_estimated_name(context::Context, name, type)
    tex(n) = context.symboltable[String(n)].texname
    type in (EstVarShock, EstVarMeasurement) &&
        error("write_latex_prior_table: a prior on a variance (prior!) has no MATLAB counterpart; declare it on the standard deviation")
    rank = latex_estimated_rank(type)
    rank == 1 && return "\$ \\sigma_{$(tex(name))} \$"
    rank == 2 && return "\$ \\sigma^{ME}_{$(tex(name))} \$"
    rank == 3 && return "\$ \\rho_{$(tex(first(name))),$(tex(last(name)))} \$"
    rank == 4 && return "\$ \\rho^{ME}_{$(tex(first(name))),$(tex(last(name)))} \$"
    return "\$ $(tex(name)) \$"
end

# MATLAB's names of the prior shapes (write_latex_prior_table.m)
const LATEX_PRIOR_NAMES = ("Beta", "Gamma", "Gaussian", "Inv. Gamma", "Uniform", "Inv. Gamma -- 2", "", "Weibull")

latex_6_4(x::Real) = @sprintf("%6.4f", x)
latex_6_4(x::AbstractString) = x

# the lower and upper bound columns of the prior table: the support of the density (p3, p4),
# intersected with the bounds (lb, ub) of the prior with the option prior_trunc
function latex_prior_table_bounds(pshape, p3, p4, lb, ub)
    lower = isinf(lb) ? p3 : max(p3, lb)
    if pshape in (1, 5)
        upper = isinf(ub) ? p4 : min(p4, ub)
    elseif pshape == 3
        isinf(p3) && isinf(lb) && (lower = "\$-\\infty\$")
        upper = isinf(p4) && isinf(ub) ? "\$\\infty\$" : (isinf(ub) ? p4 : min(p4, ub))
    else
        upper = isinf(ub) ? "\$\\infty\$" : ub
    end
    return lower, upper
end

"""
    write_latex_prior_table(context)

Writes `<model>/latex/<model>_priors_table.tex`: distribution, mean, mode, standard deviation,
bounds and 90% highest density interval (MATLAB's `options_.prior_interval`) of each prior, with
the bounds after the option `prior_trunc` of the last `estimation` command. Without priors, a
message and no file. Ported from matlab/latex/{write_latex_prior_table, isbayes}.m
(Dynare 7.2).
"""
function write_latex_prior_table(context::Context)
    ep = context.work.estimated_parameters
    if isempty(ep.prior)
        println("\nwrite_latex_prior_table:: No prior distributions detected. Skipping table creation.")
        return nothing
    end
    ranks = latex_estimated_rank.(ep.parametertype)
    if any(r -> r in (2, 4), ranks) && isempty(context.work.observed_variables)
        println("\nwrite_latex_prior_table:: varobs should be declared before. Skipping table creation.")
        return nothing
    end
    prior_trunc = current_prior_trunc(context)
    lb, ub = prior_bounds(ep, prior_trunc)
    prior_interval = 0.90
    interval_lb, interval_ub = prior_bounds(ep, (1 - prior_interval) / 2)
    open(latex_file(context, "_priors_table.tex"), "w") do io
        print(io, "% TeX-table generated by Dynare write_latex_prior_table.m.\n",
              "% Prior Information\n",
              "% ", Dates.format(now(), dateformat"dd-u-yyyy HH:MM:SS"), " \n \n",
              "\\begin{center}\n",
              "\\begin{longtable}{lcccccccc} \n",
              "\\caption{Prior information (parameters)}\\\\\n ",
              "\\label{Table:Prior}\\\\\n",
              "\\toprule%\n")
        columns = "  &  &  &  &  & \\multicolumn{2}{c}{$(prior_trunc == 0 ? "Bounds" : "Bounds*")} & \\multicolumn{2}{c}{90\\% HPDI} \\\\ \n" *
                  "  \\cmidrule(r{.75em}){6-7} \\cmidrule(r{.75em}){8-9}\n" *
                  "  & Distribution & Mean & Mode & Std.dev. & Lower & Upper & Lower & Upper  \\\\ \n"
        print(io, columns, "\\midrule\n\\endfirsthead\n", "\\caption{(continued)}\\\\\n ", "\\toprule%\n",
              columns, "\\midrule\n\\endhead\n")
        if prior_trunc != 0
            print(io, "\\midrule\n",
                  "\\caption*{*Displayed bounds are after applying a prior truncation of options_.trunc=",
                  @sprintf("%4.3f", prior_trunc), "}\\\\\n")
        end
        print(io, "\\midrule\n\\multicolumn{9}{r}{(Continued on next page)} \\\\ \n\\bottomrule\n\\endfoot\n")
        if prior_trunc != 0
            print(io, "\\midrule\n",
                  "\\caption*{\\emph{Note:} Displayed bounds are after applying a prior truncation of options\\_.prior\\_trunc=",
                  @sprintf("%3.2e", prior_trunc), "}\\\\\n")
        end
        print(io, "\\bottomrule\n\\endlastfoot\n")
        for i in sortperm(ranks)
            pshape, p3, p4, _, _ = prior_hyperparameters(ep, i)
            prior_mean_i, prior_std_i = declared_prior_moments(ep, i)
            # a uniform density has no mode (set_prior.m: NaN, printed with %s)
            mode_i = pshape == 5 ? NaN : prior_mode(ep.prior[i])
            lower, upper = latex_prior_table_bounds(pshape, p3, p4, lb[i], ub[i])
            print(io, latex_estimated_name(context, ep.name[i], ep.parametertype[i]), " & ",
                  LATEX_PRIOR_NAMES[pshape], " & ", latex_6_4(prior_mean_i), " &",
                  " ", isnan(mode_i) ? "NaN" : latex_6_4(mode_i), " &",
                  " ", latex_6_4(prior_std_i), " &",
                  " ", latex_6_4(lower), " &",
                  " ", latex_6_4(upper), " &",
                  " ", latex_6_4(interval_lb[i]), " & ", latex_6_4(interval_ub[i]), " \\\\ \n")
        end
        print(io, "\\end{longtable}\n ", "\\end{center}\n", "% End of TeX file.\n")
    end
    return nothing
end

# the names (without .tex) of the files of `folder` that end in .tex and start with `prefix`
function latex_tex_files(folder::AbstractString, prefix::AbstractString = "")
    isdir(folder) || return String[]
    return [f[1:end-4] for f in sort(readdir(folder))
            if endswith(f, ".tex") && startswith(f, prefix) && !startswith(f, ".") &&
               isfile(joinpath(folder, f))]
end

latex_subfolders(folder::AbstractString) =
    isdir(folder) ? [f for f in sort(readdir(folder)) if isdir(joinpath(folder, f))] : String[]

"""
    collect_latex_files(context)

Writes `<model>_TeX_binder.tex`, in the folder of the `.mod` file: a document that includes the
`.tex` files of the model's `latex` folder (but the standalone `original`, `dynamic`, `static`
and `steady_state` ones) and those of its `Output`, `graphs`, `identification` and `gsa` folders.
Ported from matlab/latex/collect_latex_files.m (Dynare 7.2).
"""
function collect_latex_files(context::Context)
    modelfolder = context.modfileinfo.modfilepath
    fname = latex_fname(context)
    binder = fname * "_TeX_binder"
    open(joinpath(dirname(modelfolder), binder * ".tex"), "w") do io
        for line in ("\\documentclass[12pt]{article}", "\\usepackage[margin=2cm]{geometry}",
                     "\\usepackage{psfrag}", "\\usepackage{graphicx}", "\\usepackage{epstopdf}",
                     "\\usepackage{longtable,booktabs}", "\\usepackage{amsmath,amsfonts,amssymb}",
                     "\\usepackage{breqn}", "\\usepackage{float,morefloats,caption}", "\\begin{document}")
            print(io, line, " \n")
        end
        include_line(parts...) = print(io, "\\include{", join((fname, parts...), "/"), "} \n")
        for f in latex_tex_files(joinpath(modelfolder, "latex"))
            f in ("dynamic", "static", "original", "steady_state") || include_line("latex", f)
        end
        function include_folder(parts...)
            for f in latex_tex_files(joinpath(modelfolder, parts...), fname)
                f == binder || include_line(parts..., f)
            end
        end
        include_folder("Output")
        include_folder("graphs")
        include_folder("identification")
        include_folder("identification", "Output")
        include_folder("gsa")
        include_folder("gsa", "Output")
        for redform in latex_subfolders(joinpath(modelfolder, "gsa"))
            startswith(redform, "redform") || continue
            for sub in latex_subfolders(joinpath(modelfolder, "gsa", redform))
                include_folder("gsa", redform, sub)
                include_folder("gsa", redform, sub, "Output")
            end
        end
        print(io, "\\end{document} \n")
    end
    return nothing
end
