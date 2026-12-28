# The report of identification, with MATLAB's text. Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/+identification/display.m, and the LaTeX
# tables of matlab/+identification/bruteforce.m.

# MATLAB's fprintf('%.0d', x): nothing for 0
matlab_d(x::Float64) = x == 0 ? "" : isinteger(x) ? string(Int(x)) : @sprintf("%.0e", x)

"""
    display_identification(io, r::IdentificationResults)

Prints the report: the settings, then for each criterion the parameters that are not identified, alone or together, or that all are; with `advanced`
the groups of parameters that explain each parameter best.
"""
function display_identification(io::IO, r::IdentificationResults)
    o = r.options
    tol = o.tol_rank === nothing ? "robust" : matlab_num2str(o.tol_rank)
    println(io, "  \nNote that differences in the criteria could be due to numerical settings,\n",
            "numerical errors or the method used to find problematic parameter sets.\nSettings:")
    println(io, "    Derivation mode for Jacobians:                         ",
            o.analytic_derivation_mode == 0 ? "Analytic using sylvester equations" :
            o.analytic_derivation_mode == 1 ? "Analytic using kronecker products" : "Numerical")
    println(io, "    Method to find problematic parameters:                 ",
            o.checks_via_subsets ? "Rank condition on all possible subsets" : "Nullspace and multicorrelation coefficients")
    println(io, "    Normalize Jacobians:                                   ", o.normalize_jacobians ? "Yes" : "No")
    println(io, "    Tolerance level for rank computations:                 ", tol)
    println(io, "    Tolerance level for selecting nonzero columns:         ", matlab_d(o.tol_deriv))
    println(io, "    Tolerance level for selecting nonzero singular values: ", matlab_d(o.tol_sv))
    criteria = (("REDUCED-FORM", "Tau", "Jacobian of steady state and reduced-form solution matrices", r.ide_reducedform, :dREDUCEDFORM),
                ("MINIMAL SYSTEM (KOMUNJER AND NG, 2011)", "Deltabar", "Jacobian of steady state and minimal system", r.ide_minimal, :dMINIMAL),
                ("SPECTRUM (QU AND TKACHENKO, 2012)", "Gbar", "Jacobian of mean and spectrum", r.ide_spectrum, :dSPECTRUM),
                ("MOMENTS (ISKREV, 2010)", "J", "Jacobian of first two moments", r.ide_moments, :dMOMENTS))
    for (title, symbol, meaning, ide, jacobian) in criteria
        haskey(ide, :rank) || continue
        deficient = o.checks_via_subsets ? ide.rank < size(ide[jacobian], 2) : ide.ino > 0 || !all(ide.ind0) || any(ide.jweak_pair)
        println(io, "\n", title, ":")
        if !deficient
            println(io, "    All parameters are identified in the $meaning (rank($symbol) is full with tol = $tol).")
            continue
        end
        println(io, "    !!!WARNING!!!\n    The rank of $symbol ($meaning) is deficient!")
        o.checks_via_subsets ? display_subsets(io, ide.problpars, r.names) : display_checks(io, ide, r.names)
    end
    o.advanced && haskey(r.ide_moments, :pars) && display_collinearity(io, r.ide_moments, r.names)
    return nothing
end

function display_checks(io::IO, ide::NamedTuple, names::Vector{String})
    println(io)
    for j in findall(!, ide.ind0)
        println(io, "    ", names[j], " is not identified!")
    end
    in_pairs = Set{Int}()
    k = 0
    for j in eachindex(names), i in 1:j
        k += 1
        ide.jweak_pair[k] || continue
        println(io, "    [", names[j], ",", names[i], "] are PAIRWISE collinear!")
        push!(in_pairs, i, j)
    end
    for j in findall(ide.jweak)
        j in in_pairs || println(io, "    ", names[j], " is collinear w.r.t. all other parameters!")
    end
    return nothing
end

function display_subsets(io::IO, problpars::Vector{Matrix{Int}}, names::Vector{String})
    if all(isempty, problpars)
        println(io, "    No problematic parameter combinations with maximum dimension $(length(problpars)) were found. Increase max_dim_subsets_groups.\n")
        return nothing
    end
    println(io, "    Displaying problematic parameter combinations (with maximum dimension $(length(problpars))):\n")
    for sets in problpars, set in eachrow(sets)
        list = join(names[set], ",")
        println(io, length(set) == 1 ? "    $list is not identified!" : "    [$list] are collinear!")
    end
    return nothing
end

function display_collinearity(io::IO, ide::NamedTuple, names::Vector{String})
    println(io)
    for k in axes(ide.pars, 2)
        println(io, "\nCollinearity patterns with $k parameter(s)")
        println(io, rpad("Parameter", 15), " [", rpad(" Expl. params ", 16k), "] ", lpad("cosn", 10))
        for i in eachindex(names)
            list = join(" " * rpad(isnan(j) ? "--" : names[Int(j)], 15) for j in ide.pars[i, k])
            println(io, rpad(names[i], 15), " [", list, "] ", @sprintf("%14.7f", ide.cosndMOMENTS[i, k]))
        end
    end
    return nothing
end

"""
    write_collinearity_tables(context, pars, cosnJ, names_tex, label)

The LaTeX tables of the option `tex` with `advanced`: `<model>/identification/<model>_collin_patterns_<label>_<k>.tex` for groups of `k` parameters.
"""
function write_collinearity_tables(context::Context, pars, cosnJ, names_tex::Vector{String}, label::String)
    folder = joinpath(context.modfileinfo.modfilepath, "identification")
    mkpath(folder)
    for k in axes(pars, 2)
        open(joinpath(folder, "$(latex_fname(context))_collin_patterns_$(label)_$k.tex"), "w") do io
            header = "  Parameter & Explanatory & cosn \\\\ \n            & parameter(s)   &  \\\\ \n"
            print(io, "% TeX-table generated by ident_bruteforce (Dynare).\n",
                  "% Collinearity patterns with $k parameter(s): $label\n",
                  "% ", Dates.format(now(), "dd-u-yyyy HH:MM:SS"), " \n \n",
                  "{\\tiny \n\\begin{longtable}{llc} \n",
                  "\\caption{Collinearity patterns with $k parameter(s): $label}\n ",
                  "\\label{Table:CollinearityPatterns:$label:$k}\\\\\n",
                  "\\toprule \n", header, "\\midrule \\endfirsthead \n",
                  "\\caption{(continued)}\\\\\n ", "\\bottomrule \n", header, "\\midrule \\endhead \n",
                  "\\bottomrule \\multicolumn{3}{r}{(Continued on next page)}\\endfoot \n",
                  "\\bottomrule\\endlastfoot \n")
            for i in eachindex(names_tex)
                list = join(isnan(j) ? " ---- " : " " * names_tex[Int(j)] * "\\;\\;  " for j in pars[i, k])
                print(io, names_tex[i], " & [", list, "] & ", @sprintf("%7.3f", cosnJ[i, k]), " \\\\ \n")
            end
            print(io, "\\bottomrule \n\\end{longtable}\n} \n% End of TeX file.\n")
        end
    end
    return nothing
end
