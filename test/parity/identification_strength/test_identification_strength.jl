# Parity test: the identification strength, the Monte Carlo sample and the figures of the command identification at order 1 (src/identification/), against MATLAB Dynare 7.2. Cases: cases.txt;
# fixtures: inputs.csv (MATLAB's random numbers), fixtures.csv, figures.csv, reports.txt (make_fixtures.m, run by run_matlab.sh). What is compared, how and with which
# corrections of MATLAB: README.md.
using Dynare
using Dynare.Printf: @printf
using LinearAlgebra
using Test
include(joinpath(@__DIR__, "..", "measured_noise.jl"))   # for the values listed as ill conditioned (IS_LISTED)

const IS_DIR = @__DIR__
is_lines(file) = [l for l in eachline(joinpath(IS_DIR, file)) if !startswith(l, "# ") && !isempty(strip(l))]
const IS_CASES = [NamedTuple{(:name, :model, :defines, :options)}(Tuple(String.(strip.(split(l, '|'))))) for l in is_lines("cases.txt")]

# case => part => field => matrix
const IS_FX = Dict{String, Dict{String, Dict{String, Matrix{Float64}}}}()
for l in is_lines("fixtures.csv")
    f = split(l, ',')
    x = zeros(parse(Int, f[4]), parse(Int, f[5]))
    for k in 6:2:length(f)
        x[parse(Int, f[k])] = parse(Float64, f[k+1])
    end
    get!(get!(IS_FX, String(f[1]), Dict{String, Dict{String, Matrix{Float64}}}()), String(f[2]), Dict{String, Matrix{Float64}}())[String(f[3])] = x
end
is_matrix(rows, columns, values) = reshape(parse.(Float64, values), parse(Int, rows), parse(Int, columns))
# case => MATLAB's random numbers
const IS_INPUTS = Dict(c.name => (prior = Vector{Float64}[], data = Matrix{Float64}[], normals = Matrix{Float64}[]) for c in IS_CASES)
for l in is_lines("inputs.csv")
    f = split(l, ',')
    x = is_matrix(f[4], f[5], f[6:end])
    kind = Symbol(f[2])
    push!(IS_INPUTS[f[1]][kind], kind == :prior ? vec(x) : kind == :normals ? x ./ 1e6 : x)
end
# case => file => (name, number of panels, rows (panel, kind, value))
const IS_FIGURES = Dict(c.name => Pair{String, Any}[] for c in IS_CASES)
for l in is_lines("figures.csv")
    f = split(l, ','; limit = 5)
    if f[4] == "figure"
        n, name = split(f[5], ','; limit = 2)
        push!(IS_FIGURES[f[1]], String(f[2]) => (name = String(name), axes = parse(Int, n), rows = []))
    else
        q = startswith(f[5], "=") ? String(f[5][2:end]) : (v = split(f[5], ','); is_matrix(v[1], v[2], v[3:end]))
        push!(IS_FIGURES[f[1]][end].second.rows, (panel = parse(Int, f[3]), kind = String(f[4]), value = q))
    end
end
const IS_REPORTS = Dict(String(first(split(p, '\n'))) => String(last(split(p, '\n'; limit = 2)))
                        for p in split(read(joinpath(IS_DIR, "reports.txt"), String), "##### ")[2:end])

# the model of this folder with its macro variables, then the commands. f(context, what was printed)
function is_run(f, model, defines, commands)
    text = join("@#define " * replace(d, "=" => " = ") * "\n" for d in split(defines)) *
           replace(read(joinpath(IS_DIR, model * ".mod"), String), "\"../" => "\"" * joinpath(dirname(IS_DIR), ""))
    return mktempdir() do tmp
        cd(tmp) do
            write("m.mod", text * "\n" * commands * "\n")
            context = open(io -> redirect_stdout(() -> dynare("m.mod", "stoponerror"), io), "out.txt", "w")
            f(context, read("out.txt", String))
        end
    end
end
# the options of a command, as the preprocessor's JSON gives them
is_options(text) = Dict{String, Any}(length(q) == 1 ? q[1] => true : q[1] => something(tryparse(Int, q[2]), tryparse(Float64, q[2]), q[2])
                                     for q in (String.(strip.(split(o, '='))) for o in split(text, ',') if !isempty(strip(o))))
# the command with MATLAB's random numbers: the results, what it prints and the numbers left
function is_identification(context, c; more...)
    draws = Dynare.IdentificationDraws(; map(copy, IS_INPUTS[c.name])...)
    options = merge(is_options(c.options), Dict{String, Any}("nodisplay" => true, "graph_format" => "none"), Dict{String, Any}(String(k) => v for (k, v) in more))
    file, io = mktemp()
    r = redirect_stdout(() -> Dynare.identification!(context, Dict{String, Any}("options" => options); draws = draws), io)
    close(io)
    return r, read(file, String), draws
end

as_matrix(x::Number) = fill(Float64(x), 1, 1)
as_matrix(x::AbstractVector) = reshape(Float64.(x), :, 1)
as_matrix(x::AbstractMatrix) = Matrix{Float64}(x)
# MATLAB's row vectors: columns here
same_shape(x, y) = size(x) == size(y) ? y : isempty(x) && isempty(y) ? x : length(x) == length(y) && 1 in size(y) ? reshape(y, size(x)) : y

# |x - y| <= tol*scale for each element, the same NaN and infinite values
function is_close(label, x, y, tol, scale = max.(1, abs.(y)))
    if size(x) != size(y) || isnan.(x) != isnan.(y)
        println("  $label: sizes $(size(x)) and $(size(y)), or not the same NaN")
        return false
    end
    scale isa Number && (scale = fill(Float64(scale), size(y)))
    gap = [isequal(a, b) || a == b || isnan(a) ? 0.0 : isinf(b) ? Inf : abs(a - b)/s for (a, b, s) in zip(x, y, scale)]
    worst = maximum(gap; init = 0.0)
    worst <= tol || println("  $label: the largest gap is $worst, the tolerance $tol")
    return worst <= tol
end

# condition numbers: 1e-6 relative, or an error of 1e-13 of the smallest singular value (in units of the largest one): that of a singular matrix is made of rounding errors
is_condition(x, y) = isequal(x, y) || abs(inv(x) - inv(y)) <= max(1e-6*inv(y), 1e-13)

const IS_EXACT = ("rank", "ind0", "ino", "jweak", "jweak_pair", "flag_score", "identified_parameter_indices", "sensitivity_zero_pos", "minimal_state_space")

"""
Compares the criterion `part` of one point (`hess`, the strength; `moments`...) with MATLAB's, one @test per field. Listed as ill conditioned by its cause (README.md) and not
compared: a collinearity coefficient or condition number of a matrix without full rank. `singular`: whether the information matrix is.
"""
function is_compare_point(label, part, ide, fx, mode, singular)
    haskey(fx, "rank") || return @test !haskey(ide, :rank)
    # (the subset checks have the rank only)
    deficient = haskey(fx, "ino") && (0 in fx["ind0"] || only(fx["ino"]) > 0)
    nullity = haskey(fx, "indno") ? size(fx["indno"], 1) - (0 in fx["ind0"]) : 0
    for (field, y) in fx
        (startswith(field, "stock_") || (part == "minimal" && field in ("cond", "Mco"))) && continue
        x = as_matrix(ide[Symbol(field)])
        y = same_shape(x, y)
        l = "$label $part $field"
        if field in IS_EXACT || startswith(field, "ind_")
            @test x == y
        elseif field == "indno"
            # with several null vectors, their basis, and so the sets, depend on the LAPACK library
            @test size(x) == size(y) && (nullity <= 1 ? x == y : any(!iszero, x; dims = 1) == any(!iszero, y; dims = 1))
        elseif field == "cond"
            deficient || @test is_condition(only(x), only(y))
        elseif field == "AHess"
            d = sqrt.(diag(y))
            @test is_close(l, x, y, mode == 0 && only(fx["flag_score"]) == 1 ? 1e-9 : 1e-6, max.(d*d', floatmin()))
        elseif field in ("Mco", "Pco")
            # MATLAB's Mco of the information matrix stops at the last identified parameter and has zeros for those that are not
            k = part == "hess" && field == "Mco" ? findall(!iszero, vec(fx["ind0"])) : eachindex(x)
            deficient && continue
            @test is_close(l, x[k], (field == "Mco" ? vec(fx[field]) : y)[k], part == "hess" ? 1e-7 : 1e-9)
        elseif field in ("ide_strength_dMOMENTS", "ide_strength_dMOMENTS_prior")
            @test is_close(l, x, y, 1e-6, abs.(y))
        elseif startswith(field, "si_") && singular
            # a parameter all of whose rows have no weight: rounding errors, compared with the largest norm
            @test is_close(l, x, y, 1e-8, max.(abs.(y), maximum(filter(isfinite, y); init = 0.0)))
        else
            @test is_close(l, x, y, 1e-8, abs.(y))
        end
    end
end

"""
Compares a criterion of the sample (`s.IDE_MOMENTS`...) with MATLAB's `mc_*` parts. `Mco` and `cond` only at the draws with full rank and, for the minimal system, with a basis of the
states that MATLAB fixes (`same_basis`).
"""
function is_compare_sample(label, ide, fx, same_basis)
    regular = findall(iszero, fx["ino"][:, 1])
    haskey(fx, "minimal_state_space") && intersect!(regular, findall(!iszero, vec(fx["minimal_state_space"])))
    for (field, y) in fx
        haskey(ide, Symbol(field)) || continue
        x = as_matrix(ide[Symbol(field)])
        l = "$label $field"
        if field == "ino"
            @test vec(x) == y[:, 1]
        elseif field in ("ind0", "jweak", "jweak_pair", "minimal_state_space") || startswith(field, "ind_")
            # (MATLAB leaves zeros where there is no minimal system)
            @test same_shape(x, y) == x
        elseif field == "cond"
            same_basis && @test all(k -> is_condition(x[k], y[k]), regular)
        elseif field == "Mco"
            same_basis && @test is_close(l, x[regular, :], y[regular, :], 1e-9)
        elseif field == "S"
            @test all(abs.(x .- y) .<= max.(1e-6 .* y, 1e-13 .* y[:, 1]))
        elseif startswith(field, "si_")
            @test is_close(l, x, y, 1e-8, abs.(y))
        end
    end
end

"""
Compares a figure with the data that MATLAB's figure holds: name, titles, legends, names of the parameters, and the numbers at 1e-8 (`tolerance(panel, series)` gives another one).
"""
function is_compare_figure(label, f, fx, tolerance)
    @test f.name == fx.name
    @test f.panels[1].kind == :scatter || length(f.panels) == fx.axes
    for (i, p) in enumerate(f.panels)
        p.kind == :scatter && continue
        rows = [q for q in fx.rows if q.panel == i]
        text(kind) = (q = [r.value for r in rows if r.kind == kind]; isempty(q) ? "" : only(q))
        # the singular values in the titles: the number apart
        number(t) = something(tryparse(Float64, last(split(t))), NaN)
        @test p.title == text("title") || (occursin("ingular value", p.title) && abs(number(p.title) - number(text("title"))) <= 1e-4*number(text("title")) + 1e-12*f_scale(f))
        @test join(p.legend, "|") == text("legend")
        # an image has each name at both axes; the names are under the last panel of the singular vectors only
        isempty(text("names")) || @test join(p.kind == :image ? repeat(p.names; inner = 2) : p.names, "|") == text("names")
        matlab = [r.value for r in rows if r.kind in ("bar", "line", "image", "histogram")]
        own = p.kind == :bar ? [[permutedims(c) for c in eachcol(p.values)]; p.lines] : p.kind == :image ? [p.values] : [permutedims(p.values)]
        @test length(own) == length(matlab)
        for (k, (x, y)) in enumerate(zip(own, matlab))
            tol = tolerance(i, k)
            isinf(tol) && continue
            # percentages of the largest norm, on a logarithmic scale, with rounding errors for the parameters without weight
            startswith(f.file, "sensitivity") && ((x, y) = (exp.(x), exp.(y)))
            @test is_close("$label $(f.file), panel $i, series $k", x, y, tol)
        end
    end
end
f_scale(f) = maximum(p -> something(tryparse(Float64, last(split(p.title))), 0.0), f.panels)

# The singular vectors of the information matrix: 1e-8 plus the error that the distance to the next singular value allows for rounding errors of the matrix; not those of a null space of two or
# more dimensions, whose basis is arbitrary
function vector_tolerance(S, k)
    count(<(1e-12*S[1]), S) > 1 && S[k] < 1e-12*S[1] && return Inf
    return 1e-8 + 100*eps()*S[1]/minimum(abs(S[k] - S[j]) for j in eachindex(S) if j != k; init = S[1])
end

function is_figure_tolerance(r, f)
    if startswith(f.file, "ident_pattern")
        S = svdvals(r.ide_hess.AHess)
        n = length(S)
        first_panel = endswith(f.file, "_1") ? 0 : 4
        return (i, _) -> vector_tolerance(S, first_panel == 0 ? n - i + 1 : i)
    end
    return (_, _) -> 1e-8
end

# what MATLAB prints and Dynare.jl doesn't: a warning of the estimation's initialization
is_text(text) = strip(join(rstrip.(split(replace(text, r"^\[Warning: Some of the parameters.*?\]\s*?\n"ms => ""), '\n')), "\n"))

const IS_CRITERIA = ("hess", "moments", "reducedform", "dynamic", "spectrum", "minimal")
function is_compare_analysis(label, prefix, r, fx)
    singular = !isempty(r.ide_hess) && r.ide_hess.rank < length(r.names)
    for part in IS_CRITERIA
        f = get(fx, prefix * part, Dict{String, Matrix{Float64}}())
        # (a criterion that failed has MATLAB's flag only)
        is_compare_point("$label $prefix", part, getfield(r, Symbol("ide_", part)), f, r.options.analytic_derivation_mode, singular)
    end
end

@testset "identification: strength, sample and figures" begin
@testset "$model $defines" for (model, defines) in unique((c.model, c.defines) for c in IS_CASES)
    # (the command in the file: the parser has to know that there is one)
    is_run(model, defines, "identification($(model == "unit_root" ? "diffuse_filter, prior_trunc=0, " : "")no_identification_strength, no_identification_minimal, no_identification_spectrum, nograph);") do context, _
        before = deepcopy((context.work.params, context.models[1].Sigma_e, context.work.likelihood))
        @testset "$(c.name)" for c in filter(c -> (c.model, c.defines) == (model, defines), IS_CASES)
            r, text, draws = is_identification(context, c)
            fx = IS_FX[c.name]
            @test r === Dynare.identification_results(context) && isequal(before, (context.work.params, context.models[1].Sigma_e, context.work.likelihood))
            # as many random numbers as MATLAB, which simulates a sample also where it can't use it
            @test isempty(draws.prior) && isempty(draws.normals) && (isempty(draws.data) || !r.ide_hess.flag_score)
            @test is_close("$(c.name) params", as_matrix(r.params), as_matrix(vec(fx["point"]["params"])), 1e-9)
            @test r.options.analytic_derivation_mode == only(fx["point"]["analytic_derivation_mode"])
            is_compare_analysis(c.name, "", r, fx)
            @test is_text(text) == is_text(IS_REPORTS[c.name])
            figures = [(r, f) for f in r.figures]
            s = r.sample
            @test (s === nothing) == !haskey(fx, "mc")
            if s !== nothing
                @test s.pdraws == fx["mc"]["pdraws"] || is_close("$(c.name) pdraws", s.pdraws, fx["mc"]["pdraws"], 1e-14, abs.(fx["mc"]["pdraws"]))
                for (k, ide) in (("moments", s.IDE_MOMENTS), ("reducedform", s.IDE_REDUCEDFORM), ("dynamic", s.IDE_DYNAMIC), ("spectrum", s.IDE_SPECTRUM), ("minimal", s.IDE_MINIMAL))
                    if !haskey(fx, "mc_" * k)
                        @test isempty(ide)
                        continue
                    end
                    is_compare_sample("$(c.name) mc_$k", ide, fx["mc_" * k], k != "minimal" || model in ("nkm", "as2007"))
                end
                for (k, X) in (("moments", s.STO_MOMENTS), ("reducedform", s.STO_REDUCEDFORM), ("dynamic", s.STO_DYNAMIC))
                    haskey(fx, "mc_" * k) && haskey(fx["mc_" * k], "std") && @test is_close("$(c.name) STO $k", as_matrix(Dynare.std(X; dims = 2)), fx["mc_" * k]["std"], 1e-8, max.(abs.(fx["mc_" * k]["std"]), 1e-12))
                end
                for f in s.filtering
                    y = fx[f.name]
                    @test is_close("$(c.name) $(f.name)", f.pvalue, vec(y["pvalue"]), 1e-9) && is_close("$(c.name) $(f.name)", f.statistic, vec(y["statistic"]), 1e-9)
                    @test f.selected == vec(y["selected"])
                end
                append!(figures, [(r, f) for f in s.figures])
                draw_numbers = haskey(fx, "def") ? vec(fx["def"]["draws"]) : haskey(fx, "max") ? [only(fx["max"]["draw"]), only(fx["min"]["draw"])] : Float64[]
                @test [a.second.draw for a in s.analyses] == draw_numbers
                for (j, a) in enumerate(s.analyses)
                    is_compare_analysis(c.name, haskey(fx, "def") ? "def$(j)_" : ("max_", "min_")[j], a.second.results, fx)
                    append!(figures, [(a.second.results, f) for f in a.second.results.figures])
                end
            end
            @test [replace(k, r"^run_\w+?_(?=(ident_|sensitivity|MC_))" => "") for (k, _) in IS_FIGURES[c.name]] == [f.file for (_, f) in figures]
            if length(figures) == length(IS_FIGURES[c.name])
                foreach(((q, f), (_, y)) -> is_compare_figure(c.name, f, y, is_figure_tolerance(q, f)), figures, IS_FIGURES[c.name])
            end
        end
    end
end
end

# a small model with a command, run with Dynare.jl's own random numbers
is_own(f, options; defines = "") = is_run(f, "switch", defines, "identification($options);")

@testset "identification: own random numbers, files and options" begin
    @testset "a sample, with its files" begin
        results = map(1:2) do _
            is_own("prior_mc=30, advanced=1, tol_rank=1e-9, grid_nbr=100, nodisplay, graph_format=(pdf)") do context, text
                r = Dynare.identification_results(context)
                files = [r.figures; r.sample.figures; [f for a in r.sample.analyses for f in a.second.results.figures]]
                @test all(f -> length(f.files) == 1 && isfile(joinpath(pwd(), only(f.files))) && endswith(only(f.files), "m_$(f.file).pdf"), files)
                @test occursin("Monte Carlo Testing", text) && occursin("Testing MC sample", text)
                r
            end
        end
        a, b = results
        # the same numbers each time
        @test a.ide_hess.AHess == b.ide_hess.AHess && a.sample.pdraws == b.sample.pdraws
        s = a.sample
        @test size(s.pdraws) == (30, 4) && s.tried >= 30 && all(isfinite, s.pdraws)
        # theta < 0: x has no shock, and rho and theta are not identified
        negative = findall(<(0), s.pdraws[:, 2])
        @test !isempty(negative) && findall(!iszero, s.IDE_MOMENTS.ino) == negative == [x.second.draw for x in s.analyses]
        @test all(k -> s.IDE_MINIMAL.minimal_state_space[k] && s.IDE_MOMENTS.rank[k] == (k in negative ? 2 : 4), 1:30)
        # the information matrix of the variance parts, which don't depend on the sample: T/(2v^2)*(2 sigma)^2 = 2T/sigma^2 for sig, T/sig^2 for the mean of y
        @test a.ide_hess.flag_score && a.ide_hess.AHess[4, 4] ≈ 2*300/0.4^2 && a.ide_hess.AHess[3, 3] ≈ 300/0.4^2
    end
    @testset "prior_range" begin
        is_own("prior_mc=20, prior_range=1, prior_trunc=0.1, no_identification_strength, grid_nbr=100, nograph") do context, _
            r = Dynare.identification_results(context)
            lb, ub = Dynare.prior_bounds(context.work.estimated_parameters, 0.1)
            @test all(lb' .<= r.sample.pdraws .<= ub') && isempty(r.figures) && isempty(r.sample.figures) && isempty(r.ide_hess)
        end
        @test_throws "prior_range needs priors with finite bounds" is_own((c, t) -> nothing, "prior_mc=20, prior_range=1, no_identification_strength")
    end
    @testset "a variance that rounding made negative" begin
        # the inverse of a matrix that is singular to rounding (kron_strength of ../identification on arm64 under Julia 1.13): NaN, MATLAB a complex number
        @test isnan(Dynare.sqrt_or_nan(-1.135607434932581e15)) && Dynare.sqrt_or_nan(4.0) == 2.0 && Dynare.sqrt_or_nan(0.0) == 0.0
    end
    @testset "options" begin
        is_own("no_identification_strength, nograph") do context, _
            run(options...) = redirect_stdout(devnull) do
                Dynare.identification!(context, Dict{String, Any}("options" => Dict{String, Any}("nograph" => true, "grid_nbr" => 100, options...)))
            end
            @testset "not supported: $(first(option))" for (option, message) in (
                    ("order" => 4) => "order = 4 is not supported", ("gsa_sample_file" => 1) => "gsa_sample_file is not supported",
                    ("load_ident_files" => 1) => "load_ident_files is not supported", ("heteroskedastic_filter" => true) => "option heteroskedastic_filter is not supported",
                    ("fast_kalman_filter" => true) => "option fast_kalman_filter is not supported", ("kalman_algo" => 5) => "kalman_algo = 5 is not supported",
                    ("periods" => 0) => "a positive number is needed", ("replic" => 0) => "a positive number is needed")
                @test_throws message run(option)
            end
            # the length of the simulated sample; the simulated moments leave out 100 periods
            @test run("periods" => 50).ide_hess.AHess[3, 3] ≈ 50/0.4^2
            @test_throws "is shorter than the number of observations to be dropped" run("periods" => 100, "lik_init" => 4)
            @test !run("lik_init" => 4).ide_hess.flag_score
            # the multivariate filter unless kalman_algo = 2 (as2007_univariate); 3 and 4, the diffuse filters, are taken as 1
            draws() = Dynare.IdentificationDraws(data = [IS_INPUTS["switch_point"].data[1]])
            H(options...) = redirect_stdout(devnull) do
                Dynare.identification!(context, Dict{String, Any}("options" => Dict{String, Any}("nograph" => true, options...)); draws = draws()).ide_hess.AHess
            end
            @test H() == H("kalman_algo" => 1, "kalman_tol" => 1e-12) == H("kalman_algo" => 4)
        end
        # without priors the sample is left out, with a warning
        is_own("no_identification_strength, nograph"; defines = "NOPRIOR=1") do context, _
            r = @test_logs (:warn, r"prior_mc needs priors") match_mode = :any redirect_stdout(devnull) do
                Dynare.identification!(context, Dict{String, Any}("options" => Dict{String, Any}("prior_mc" => 5, "no_identification_strength" => true)))
            end
            @test r.sample === nothing
        end
        @test_throws r"The model does not solve for prior_mean \(info = 3.*any of 50 attempts"s is_own((c, t) -> nothing, "nograph"; defines = "RHO=\"3,0.01\"")
    end
end
