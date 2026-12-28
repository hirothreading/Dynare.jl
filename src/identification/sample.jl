# The Monte Carlo analysis of identification: the checks at a sample of parameters from the priors. Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3):
# matlab/+identification/run.m (from its loop over the draws) and matlab/@dprior/draw.m.

"""
    prior_parameters(setup) -> values

A draw of the studied parameters from their priors, without the values that `prior_trunc` cuts off (matlab/@dprior/draw.m, Dynare 7.2); with the option `prior_range` a uniform
draw between their bounds.

Difference from MATLAB with `prior_range`, a fault: there the draws are uniform between the bounds of the prior's support before `prior_trunc`, `NaN` where a bound is infinite
(any normal, gamma or inverse gamma prior), so that no draw ever has a solution and the command doesn't end. Here they are between the bounds of `prior_trunc`, "the range
implied by the prior specifications" of the manual, which have to be finite.
"""
function prior_parameters(setup::IdentificationSetup)
    (; context, p, o, draws) = setup
    isempty(draws.prior) || return popfirst!(draws.prior)
    ep = context.work.estimated_parameters
    lb, ub = prior_bounds(ep, o.prior_trunc)
    if o.prior_range
        infinite = findall(k -> !(isfinite(lb[k]) && isfinite(ub[k])), p.perm)
        isempty(infinite) || error("identification: prior_range needs priors with finite bounds, which $(join(p.names[infinite], ", ")) don't have: set prior_trunc, the " *
                                   "probability in each tail that is left out")
        return [lb[k] + (ub[k] - lb[k])*rand(draws.rng) for k in p.perm]
    end
    return map(p.perm) do k
        lb[k] < ub[k] || error("identification: prior_trunc = $(o.prior_trunc) leaves nothing of the prior of $(ep.name[k])")
        x = prior_draw(draws.rng, ep, k)
        while !(lb[k] <= x <= ub[k])
            x = prior_draw(draws.rng, ep, k)
        end
        x
    end
end

const SAMPLE_CHECKS = (:cond, :rank, :ino, :ind0, :Mco, :jweak, :jweak_pair)
# the results of the draws with the draws as first dimension
by_draw(x::Vector{<:Number}) = x
by_draw(x::Vector{<:AbstractVector}) = permutedims(reduce(hcat, x))
by_draw(x::Vector{<:AbstractMatrix}) = permutedims(cat(x...; dims = 3), (3, 1, 2))
collect_draws(ides, fields) = (; (f => by_draw([x[f] for x in ides]) for f in fields)...)

"""
    identification_sample(setup) -> IdentificationSample

Draws parameters from their priors until the model has a solution at `prior_mc` of them, and analyses each ([`identification_analysis`](@ref) with `init = false`). Ported
from matlab/+identification/run.m (Dynare 7.2).

What MATLAB does wrong here, or can't do: pydynare's DYNARE_BUGS.md #105 (the first draw has no minimal system) and #826 (the minimal systems of two draws have different sizes): MATLAB
stops; #106 (without the reduced form), #981 (with `checks_via_subsets`: the draws have the checks of [`identification_checks`](@ref), as its comment says), and
`normalize_jacobians = 0`: it stops; #978: the lags that the point needs more than `ar` count for the draws too; a row of a Jacobian that is zero at a draw stays zero (MATLAB: 0/0,
and it stops); a sample that MATLAB saves in several files (`MaxNumberOfBytes`) loses the norms of the first ones. A criterion that a condition rules out at the point (too few moments) is
left out for the draws; MATLAB computes it with the rows of the point. Reproduced: the rows of the Jacobians are those that are not zero at the point, so that a parameter which matters at
a draw only in other rows counts as not identified there. Without a solution at 1000 draws in a row: an error (MATLAB goes on
for ever).
"""
function identification_sample(setup::IdentificationSetup)
    (; p, rows, o) = setup
    # not the settings of the point: no advanced analysis, the checks of checks.m
    options = deepcopy(o)
    options.advanced = options.checks_via_subsets = options.TeX = false
    N, n, shocks = o.prior_mc, length(p), shocks_nbr(p)
    pdraws = zeros(N, n)
    results = Vector{NamedTuple}(undef, N)
    # the squares of the Jacobians, for the norms with the standard deviations over the whole sample
    squares = Vector{NTuple{3, Matrix{Float64}}}(undef, N)
    done = tried = failures = 0
    while done < N
        x = prior_parameters(setup)
        tried += 1
        r = identification_analysis(setup, x, "draw"; init = false, o = options)
        if r isa Tuple
            failures += 1
            failures < 1000 || error("identification: the model has no solution at 1000 draws from the priors in a row (the last one: info = $(r[1]): " *
                                     "$(irf_matching_error_message(r[1])))")
            continue
        end
        failures = 0
        done += 1
        pdraws[done, :] = x
        square(ide, k) = haskey(ide, k) ? abs2.(ide[k]) : zeros(0, 0)
        squares[done] = (square(r.ide_moments, :si_dMOMENTS), square(r.ide_reducedform, :si_dREDUCEDFORM), square(r.ide_dynamic, :si_dDYNAMIC))
        keep(ide, more...) = haskey(ide, :rank) ? NamedTuple{(SAMPLE_CHECKS..., more...)}(ide) : (;)
        minimal = r.ide_minimal
        if haskey(minimal, :minimal_state_space)
            minimal = minimal.minimal_state_space ? keep(minimal, :minimal_state_space) :
                      (cond = NaN, rank = 0, ino = 0, ind0 = falses(n), Mco = fill(NaN, n), jweak = falses(n), jweak_pair = falses(n*(n + 1) ÷ 2), minimal_state_space = false)
        end
        results[done] = (moments = keep(r.ide_moments, :S, :V, :MOMENTS), reducedform = keep(r.ide_reducedform, :REDUCEDFORM), dynamic = keep(r.ide_dynamic, :DYNAMIC),
                         spectrum = keep(r.ide_spectrum), minimal = minimal)
    end
    σ = vec(std(pdraws; dims = 1))
    # the criterion k of all the draws, the values of the moments (elements) and the norms
    function criterion(k, q, values, indices, scale, norms, more...)
        ides = [r[k] for r in results]
        isempty(ides[1]) && return (;), zeros(0, 0)
        X = reduce(hcat, [x[values] for x in ides])
        w = 1 ./ vec(var(X; dims = 2))
        si = permutedims(reduce(hcat, [sqrt.(vec(w'*squares[i][q])) .* scale for i in 1:N]))
        return merge(collect_draws(ides, (SAMPLE_CHECKS..., more...)), (; norms => si), indices), X
    end
    M, MX = criterion(:moments, 1, :MOMENTS, (ind_dMOMENTS = rows.moments,), σ, :si_dMOMENTSnorm, :S, :V)
    R, RX = criterion(:reducedform, 2, :REDUCEDFORM, (ind_dREDUCEDFORM = rows.reducedform,), σ, :si_dREDUCEDFORMnorm)
    D, DX = criterion(:dynamic, 3, :DYNAMIC, (ind_dDYNAMIC = rows.dynamic,), σ[shocks+1:end], :si_dDYNAMICnorm)
    others(k, more...) = isempty(results[1][k]) ? (;) : collect_draws([r[k] for r in results], (SAMPLE_CHECKS..., more...))
    return IdentificationSample(pdraws = pdraws, tried = tried, IDE_MOMENTS = M, IDE_REDUCEDFORM = R, IDE_DYNAMIC = D, IDE_SPECTRUM = others(:spectrum),
                                IDE_MINIMAL = others(:minimal, :minimal_state_space), STO_MOMENTS = MX, STO_REDUCEDFORM = RX, STO_DYNAMIC = DX)
end

"""
    report_sample!(setup, results)

The report and the figures of the sample `results.sample` and, with `advanced`, the analysis of its draws with the largest and the smallest condition number of the Jacobian of the
moments or, if there are any (but not all), of those where it doesn't have full rank. Ported from matlab/+identification/run.m (Dynare 7.2).
"""
function report_sample!(setup::IdentificationSetup, results::IdentificationResults)
    (; context, p, o) = setup
    s = results.sample
    println("\nTesting MC sample")
    display_identification(stdout, s, sample_options(o), p.names)
    if haskey(results.ide_hess, :ide_strength_dMOMENTS) && haskey(s.IDE_MOMENTS, :rank)
        if o.advanced && !o.nograph
            o.nodisplay || println("\nDisplaying advanced diagnostics")
        end
        o.advanced && (s.filtering = collect(Any, condition_number_filtering(o.nograph ? devnull : stdout, s, p.names)))
        append!(s.figures, identification_figures(s, p.names, results.ide_hess.ide_strength_dMOMENTS; advanced = o.advanced, filtering = s.filtering))
        o.nograph || draw_identification_figures!(context, s.figures, o.graph_format; display = !o.nodisplay && GRAPH_DISPLAY[])
    end
    o.advanced && haskey(s.IDE_MOMENTS, :rank) || return nothing
    options = sample_options(o)
    options.advanced = true
    # as MATLAB: these figures are only saved
    options.nodisplay = true
    function analyse(title, draw, text)
        print(text)
        r = identification_analysis(setup, s.pdraws[draw, :], title; o = options)
        r isa Tuple && error("identification: the model has no solution at draw $draw of the sample any more (info = $(r[1]))")
        push!(s.analyses, title => (draw = draw, results = r))
        display_identification(stdout, r)
        show_figures!(context, r.figures, r, options)
    end
    deficient = findall(!=(0), s.IDE_MOMENTS.ino)
    if isempty(deficient)
        cond = s.IDE_MOMENTS.cond
        analyse("Draw with HIGHEST condition number", argmax(cond), "\nTesting Draw with HIGHEST condition number.\n")
        analyse("Draw with SMALLEST condition number", argmin(cond), "Testing Draw with SMALLEST condition number.\n")
    elseif length(deficient) < size(s.pdraws, 1)
        for (j, draw) in enumerate(deficient)
            analyse("Rank deficient draw nr. $j", draw, "\nTesting Rank deficient draw nr. $j.\n")
        end
    end
    return nothing
end

# the settings that the report of the sample shows
function sample_options(o::IdentificationOptions)
    options = deepcopy(o)
    options.checks_via_subsets = options.advanced = false
    return options
end

# draws the figures of an analysis, with what plot.m prints
function show_figures!(context::Context, figures::Vector{IdentificationFigure}, r::IdentificationResults, o::IdentificationOptions)
    (o.nograph || isempty(figures)) && return nothing
    if r.options.advanced
        o.nodisplay || println("\nPlotting advanced diagnostics")
        any(f -> startswith(f.file, "sensitivity"), figures) ||
            println("\nIDENTIFICATION: Skipping sensitivity plot, because standard deviation of parameters is NaN, possibly due to the use of ML.")
        println()
    end
    draw_identification_figures!(context, figures, o.graph_format; display = !o.nodisplay && GRAPH_DISPLAY[])
    return nothing
end
