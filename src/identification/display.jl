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
    display_settings(io, o)
    display_criteria(io, r, o, r.names)
    o.advanced && haskey(r.ide_moments, :pars) && display_collinearity(io, r.ide_moments, r.names)
    return nothing
end

"""
    display_identification(io, s::IdentificationSample, o, names)

The report of a sample of parameters: for each criterion how often the rank is deficient, and for how many of the draws each parameter is not identified or collinear.
Difference from MATLAB, a fault: display.m leaves the minimal system out of this report (it looks for a field, `dMINIMAL`, that the results of a sample never have).
"""
function display_identification(io::IO, s::IdentificationSample, o::IdentificationOptions, names::Vector{String})
    display_settings(io, o)
    fields = (ide_reducedform = s.IDE_REDUCEDFORM, ide_minimal = s.IDE_MINIMAL, ide_spectrum = s.IDE_SPECTRUM, ide_moments = s.IDE_MOMENTS)
    return display_criteria(io, fields, o, names)
end

function display_settings(io::IO, o::IdentificationOptions)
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
    return nothing
end

function display_criteria(io::IO, r, o::IdentificationOptions, names::Vector{String})
    tol = o.tol_rank === nothing ? "robust" : matlab_num2str(o.tol_rank)
    pruned = o.order > 1
    minimal = pruned ? "Jacobian of first-order minimal system and $(o.order == 2 ? "second" : "third")-order accurate mean" : "Jacobian of steady state and minimal system"
    criteria = (("REDUCED-FORM", "Tau", "Jacobian of steady state and reduced-form solution matrices", r.ide_reducedform, :dREDUCEDFORM),
                ("MINIMAL SYSTEM (KOMUNJER AND NG, 2011)", "Deltabar", minimal, r.ide_minimal, :dMINIMAL),
                (pruned ? "SPECTRUM (MUTSCHLER, 2015)" : "SPECTRUM (QU AND TKACHENKO, 2012)", "Gbar", "Jacobian of mean and spectrum", r.ide_spectrum, :dSPECTRUM),
                (pruned ? "MOMENTS (MUTSCHLER, 2015)" : "MOMENTS (ISKREV, 2010)", pruned ? "Mbar" : "J", "Jacobian of first two moments", r.ide_moments, :dMOMENTS))
    for (title, symbol, meaning, ide, jacobian) in criteria
        haskey(ide, :rank) || continue
        if ide.rank isa Vector
            display_sample_checks(io, ide, title, symbol, meaning, tol, names)
            continue
        end
        deficient = o.checks_via_subsets ? ide.rank < size(ide[jacobian], 2) : ide.ino > 0 || !all(ide.ind0) || any(ide.jweak_pair)
        println(io, "\n", title, ":")
        if !deficient
            println(io, "    All parameters are identified in the $meaning (rank($symbol) is full with tol = $tol).")
            continue
        end
        println(io, "    !!!WARNING!!!\n    The rank of $symbol ($meaning) is deficient!")
        o.checks_via_subsets ? display_subsets(io, ide.problpars, names) : display_checks(io, ide, names)
    end
    return nothing
end

# the checks of the draws of a sample; the minimal system: of those that have one
function display_sample_checks(io::IO, ide::NamedTuple, title, symbol, meaning, tol, names::Vector{String})
    total = length(ide.rank)
    draws = haskey(ide, :minimal_state_space) ? findall(ide.minimal_state_space) : collect(1:total)
    n = length(draws)
    ino, ind0, jweak, pair = ide.ino[draws], ide.ind0[draws, :], ide.jweak[draws, :], ide.jweak_pair[draws, :]
    println(io, "\n", title, ":")
    if n == total && all(==(0), ino) && all(ind0) && !any(pair)
        println(io, "    All parameters are identified in the $meaning (rank($symbol) is full with tol = $tol).")
        return nothing
    end
    println(io, "    !!!WARNING!!!")
    n < total && println(io, "\n    The minimal state space could not be computed for $(total - n) out of $total cases.")
    deficient = count(!=(0), ino)
    (deficient > 0 || !haskey(ide, :minimal_state_space)) &&
        println(io, "    The rank of $symbol ($meaning) is deficient for $deficient out of $n effective MC runs!")
    println(io)
    percentage(k) = matlab_num2str(100*k/n)
    for j in eachindex(names)
        k = count(!, view(ind0, :, j))
        k > 0 && println(io, "    ", names[j], " is not identified for ", percentage(k), "% of MC runs!")
    end
    in_pairs = Set{Int}()
    q = 0
    for j in eachindex(names), i in 1:j
        q += 1
        k = count(view(pair, :, q))
        k == 0 && continue
        println(io, "    [", names[j], ",", names[i], "] are PAIRWISE collinear for ", percentage(k), "% of MC runs!")
        push!(in_pairs, i, j)
    end
    for j in eachindex(names)
        k = count(view(jweak, :, j))
        k > 0 && !(j in in_pairs) && println(io, "    ", names[j], " is collinear w.r.t. all other parameters for ", percentage(k), "% of MC runs!")
    end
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
