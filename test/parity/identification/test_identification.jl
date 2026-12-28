# Parity test: the command identification at order 1 and at one point (src/identification/), against MATLAB Dynare 7.2 (stock files). Cases: cases.txt;
# fixtures: fixtures.csv, margins.csv, reports.txt (make_fixtures.m, run by run_matlab.sh). What is compared and how: README.md. The .mod files run through
# dynare() in a temporary folder, the cases of a model one command after the other.
using Dynare
using Dynare.Printf: @printf
using LinearAlgebra
using Test
include(joinpath(@__DIR__, "..", "measured_noise.jl"))   # for the values listed as ill conditioned (ID_LISTED)

const ID_DIR = @__DIR__
id_lines(file) = [l for l in eachline(joinpath(ID_DIR, file)) if !startswith(l, "# ") && !isempty(strip(l))]
const ID_CASES = [NamedTuple{(:name, :model, :defines, :options)}(Tuple(String.(strip.(split(l, '|'))))) for l in id_lines("cases.txt")]

# case => criterion => field => array (cell arrays: field => (row, column) => array)
const ID_FX = Dict{String, Dict{String, Dict{String, Any}}}()
for l in id_lines("fixtures.csv")
    f = split(l, ',')
    x = zeros(parse(Int, f[4]), parse(Int, f[5]))
    for k in 6:2:length(f)
        x[parse(Int, f[k])] = parse(Float64, f[k+1])
    end
    d = get!(get!(ID_FX, String(f[1]), Dict{String, Dict{String, Any}}()), String(f[2]), Dict{String, Any}())
    q = split(f[3], ':')
    length(q) == 1 ? (d[q[1]] = x) : (get!(d, String(q[1]), Dict{Tuple{Int, Int}, Matrix{Float64}}())[(parse(Int, q[2]), parse(Int, q[3]))] = x)
end
const ID_REPORTS = Dict(String(first(split(p, '\n'))) => String(last(split(p, '\n'; limit = 2)))
                        for p in split(read(joinpath(ID_DIR, "reports.txt"), String), "##### ")[2:end])

# (case, criterion, field) => how far MATLAB's own value moves, element by element (make_noise.m); 0: not above the plain tolerance
const ID_NOISE = Dict{NTuple{3, String}, Vector{Tuple{Int, Float64}}}()
for l in id_lines("noise.csv")
    f = split(l, ',')
    ID_NOISE[(String(f[1]), String(f[2]), String(f[3]))] = [(parse(Int, f[k]), parse(Float64, f[k+1])) for k in 4:2:length(f)]
end

const ID_TOL = 1e-9

# the statements of a .mod file: the model of this folder with its macro variables (or a text), then the commands. f(context, what was printed)
function id_run(f, model, defines, commands; text = read(joinpath(ID_DIR, model * ".mod"), String))
    text = join("@#define " * replace(d, "=" => " = ") * "\n" for d in split(defines)) * replace(text, "\"../" => "\"" * joinpath(dirname(ID_DIR), ""))
    return mktempdir() do tmp
        cd(tmp) do
            write("m.mod", text * "\n" * join(commands, "\n") * "\n")
            context = open(io -> redirect_stdout(() -> dynare("m.mod", "stoponerror"), io), "out.txt", "w")
            f(context, read("out.txt", String))
        end
    end
end
id_command(options) = isempty(options) ? "identification;" : "identification($options);"

as_matrix(x::Number) = fill(Float64(x), 1, 1)
as_matrix(x::AbstractVector) = reshape(Float64.(x), :, 1)
as_matrix(x::AbstractMatrix) = Matrix{Float64}(x)
# MATLAB's row vectors: columns here
same_shape(x, y) = size(x) == size(y) ? y : length(x) == length(y) && 1 in size(y) ? reshape(y, size(x)) : y

# The values listed as ill conditioned, by their cause (README.md), which have the measured-noise criterion where MATLAB's own value moves:
# 1. everything in the modes with finite differences (-1 and -2), where the rounding errors of the solution are divided by a distance of 2e-5;
# 2. Mco of the spectrum when its matrix is singular: MATLAB takes it from the inverse of this matrix
id_listed(criterion, field, mode, deficient) = mode < 0 || (criterion == "spectrum" && field == "Mco" && deficient)

# how far each element of MATLAB's value moves (0: not above the plain tolerance), zero for the values that are not listed
function id_move(name, criterion, field, listed, n)
    move = zeros(n)
    listed || return move
    for (i, v) in get(ID_NOISE, (name, criterion, field), Tuple{Int, Float64}[])
        move[i] = v
    end
    return move
end

# |x - y| <= 1e-9 times the largest element of the column of y (of the vector for a vector; 1 for a column of zeros), or the measured-noise criterion
function values_ok(label, x::Matrix{Float64}, y::Matrix{Float64}, move::Vector{Float64})
    if size(x) != size(y) || isnan.(x) != isnan.(y)
        println("  $label: sizes $(size(x)) and $(size(y)), or not the same NaN")
        return false
    end
    scale = [(s = maximum(abs, filter(!isnan, c); init = 0.0); s == 0 ? 1.0 : s) for c in eachcol(y)]
    keep = findall(!isnan, vec(y))
    plain = ID_TOL .* vec(repeat(scale', size(y, 1), 1))
    any(>(0), move) && return measured_noise_check(label, vec(x)[keep], vec(y)[keep], move[keep]; plain = plain[keep]).ok
    gap = abs.(vec(x)[keep] .- vec(y)[keep])
    ok = all(gap .<= plain[keep])
    ok || println("  $label: the largest gap is ", maximum(gap ./ plain[keep]), " times the tolerance")
    return ok
end

# condition numbers: 1e-6 relative; with an error of 1e-13 (in units of the largest singular value) of the smallest singular value, which decides for a
# singular matrix, whose condition number is made of rounding errors
cond_ok(x, y) = abs(inv(x) - inv(y)) <= max(1e-6*inv(y), 1e-13)

"""
The singular values `S` and vectors `V` of the moments (with more than 8 parameters the first and last 4) against MATLAB's, one @test each: `S` at 1e-6 relative or 1e-13 of the largest; the
vectors of the singular values that are not zero up to their sign, at 1e-9 plus the error that the distance to the next singular value allows for an error of 1e-13 of the
matrix, or in the modes with finite differences with the moves of MATLAB's vectors; the vectors of the zero ones (`rank`) as the space that they span or, when some of them
are not among the last 4, by the product of the Jacobian with them.
"""
function id_compare_singular(label, ide, fx, mode, move)
    S0, V0 = vec(fx["S"]), fx["V"]
    n = size(V0, 1)
    null = (n > 8 ? [1:4; n-3:n] : collect(1:n)) .> only(fx["rank"])
    all_values = svdvals(ide.si_dMOMENTS)
    @test all(abs.(ide.S .- S0) .<= max.(1e-6 .* S0, 1e-13*S0[1])) || values_ok("$label S", as_matrix(ide.S), as_matrix(S0), move("S", S0))
    V = ide.V .* [dot(a, b) < 0 ? -1.0 : 1.0 for (a, b) in zip(eachcol(ide.V), eachcol(V0))]'
    if mode < 0
        moves = reshape(move("V", V0), size(V0))[:, .!null]
        @test values_ok("$label V", V[:, .!null], V0[:, .!null], vec(moves))
    else
        @test all(findall(.!null)) do k
            distance = minimum(abs(S0[k] - s) for s in all_values if abs(S0[k] - s) > 1e-9*S0[k]; init = S0[1])
            maximum(abs, V[:, k] - V0[:, k]) <= ID_TOL + 1e-12*S0[1]/distance
        end
    end
    any(null) || return nothing
    if count(null) == n - only(fx["rank"])
        error = mode < 0 ? 1e-5 : 1e-8
        @test norm(V[:, null]*V[:, null]' - V0[:, null]*V0[:, null]') <= error
    else
        @test norm(ide.si_dMOMENTS*V[:, null]) <= (mode < 0 ? 1e-8 : 1e-13)*S0[1]
    end
    return nothing
end

"""
Compares a criterion of Dynare.jl with the fixtures of MATLAB, one @test per field.
"""
function id_compare(name, criterion, ide, fx, mode; fields = keys(fx))
    deficient = only(fx["rank"]) < size(ide[Symbol("d", uppercase(criterion))], 2)
    move(field, y) = id_move(name, criterion, field, id_listed(criterion, field, mode, deficient), length(y))
    haskey(fx, "S") && id_compare_singular("$name $criterion", ide, fx, mode, move)
    nullity = haskey(fx, "indno") ? size(fx["indno"], 1) - (0 in fx["ind0"]) : 0
    for (field, y) in fx
        (field in ("S", "V") || !(field in fields)) && continue
        if startswith(field, "singular_values")
            J = field == "singular_values" ? ide.dMINIMAL : ide.dMINIMAL[:, 1:length(fx["singular_values_par"])]
            @test values_ok("$name $criterion $field", as_matrix(svdvals(J)), y, move(field, y))
            continue
        end
        x = ide[Symbol(field)]
        if field == "pars"
            @test all(isequal(Float64.(x[i, k]), vec(m)) for ((i, k), m) in y)
        elseif field == "problpars"
            @test length(x) == length(y) && all(isempty(m) ? isempty(x[k]) : x[k] == m for ((_, k), m) in y)
        elseif field == "cond"
            @test cond_ok(x, only(y)) || values_ok("$name $criterion cond", as_matrix(x), y, move(field, y))
        elseif field == "indno"
            # with several null vectors, their basis, and so the sets, depend on the LAPACK library: the number of sets and the parameters in any of them
            @test size(x) == size(y) && (nullity <= 1 ? x == y : any(x; dims = 1) == any(!iszero, y; dims = 1))
        elseif field in ("rank", "ind0", "ino", "jweak", "jweak_pair", "minimal_state_space") || startswith(field, "ind_")
            m = as_matrix(x)
            @test m == same_shape(m, y)
        else
            m = as_matrix(x)
            @test values_ok("$name $criterion $field", m, same_shape(m, y), move(field, y))
        end
    end
end

# the report without what MATLAB prints about the identification strength, which Dynare.jl doesn't compute (sw_strength, kim2_strength)
function id_report(text)
    text = replace(text, r"^(Evaluating simulated moment uncertainty|Doing \d+ replicas|Simulated moment uncertainty).*\n"m => "", r"^\[Warning: Some of the parameters.*?\]\s*?\n"ms => "")
    return strip(text)
end
# what each command of a run printed: from its first line (the grid, the parameters that the steady state changes or the title) to the last one
function id_reports(text)
    last_line = "==== Identification analysis completed ===="
    return map(split(text, last_line)[1:end-1]) do part
        i = first(findfirst(r"^(IDENTIFICATION: 'grid_nbr'|The steadystate file changed|After computing the steadystate|======== Identification Analysis)"m, part))
        strip(part[i:end] * last_line)
    end
end

# Smets and Wouters at the prior mean: the header of the original file (../../models/DSGE_mod/Smets_Wouters_2007) says that [cmap,crhopinf] and [cmaw,crhow]
# are pairwise collinear
function id_check_sw(r)
    pairs = [(r.names[i], r.names[j]) for j in eachindex(r.names) for i in 1:j]
    for ide in (r.ide_moments, r.ide_spectrum, r.ide_minimal)
        haskey(ide, :rank) || continue
        @test ide.rank == size(ide === r.ide_moments ? ide.dMOMENTS : ide === r.ide_spectrum ? ide.dSPECTRUM : ide.dMINIMAL, 2) - 2
        @test Set(Set(p) for p in pairs[ide.jweak_pair]) == Set([Set(("cmap", "crhopinf")), Set(("cmaw", "crhow"))])
    end
end

const ID_CRITERIA = ("reducedform", "dynamic", "moments", "spectrum", "minimal")

# a model with two or one endogenous variables, for the options and the limit cases (make_behaviour.m)
const ID_SMALL = """
var y x; varexo e; parameters rho mu; rho = 0.5; mu = 0.2;
model; y = rho*y(-1) + mu + e; x = y; end;
steady_state_model; y = mu/(1-rho); x = y; end;
shocks; var e; stderr 0.1; end;
"""
id_priors(lines...) = "estimated_params;\n" * join(lines, "\n") * "\nend;\n"
const ID_RHO = "rho, beta_pdf, 0.5, 0.1;"
# case => what MATLAB printed, after its error if it fails
const ID_BEHAVIOUR = Dict(String(first(split(p, ':'))) => String(last(split(p, '\n'; limit = 2)))
                          for p in split(read(joinpath(ID_DIR, "matlab_behaviour.txt"), String), r"^===== (?=\w+: identification)"m)[2:end])
id_quiet(f, text, command = "") = id_run(f, "", "", [command]; text = text)

@testset "identification at order 1" begin
@testset "identification" begin
    @testset "$model $defines" for (model, defines) in unique((c.model, c.defines) for c in ID_CASES)
        cases = [c for c in ID_CASES if (c.model, c.defines) == (model, defines)]
        id_run(model, defines, [id_command(c.options) for c in cases]) do context, text
            reports = id_reports(text)
            @test length(reports) == length(cases)
            @testset "$(c.name)" for (k, c) in enumerate(cases)
                r = Dynare.identification_results(context; command = k)
                fx = ID_FX[c.name]
                strength = !occursin("no_identification_strength", c.options)
                @test values_ok("point", as_matrix(r.params), vec(fx["point"]["params"])[:, :], zeros(length(r.params)))
                @test r.options.analytic_derivation_mode == only(fx["point"]["analytic_derivation_mode"])
                # the minimal system with fewer states than the solution: MATLAB with the fixed derivatives
                fixed = haskey(fx, "minimal_fixed")
                for criterion in ID_CRITERIA
                    ide = getfield(r, Symbol("ide_", criterion))
                    f = get(fx, criterion == "minimal" && fixed ? "minimal_fixed" : criterion, Dict{String, Any}())
                    if !haskey(f, "rank")
                        @test !haskey(ide, :rank)
                        continue
                    end
                    # the strength analysis takes rows out of these two
                    fields = strength && criterion in ("reducedform", "dynamic") ? ("dREDUCEDFORM", "dDYNAMIC", "rank", "ind0", "ino", "jweak", "jweak_pair") : keys(f)
                    id_compare(c.name, criterion, ide, f, r.options.analytic_derivation_mode; fields = fields)
                end
                model == "sw2007" && id_check_sw(r)
                @test reports[k] == id_report(ID_REPORTS[c.name * (fixed ? ":fixed" : "")])
            end
        end
    end
end

@testset "identification: options and limit cases" begin
    base = ID_SMALL * "varobs y;\n"
    id_quiet(base * id_priors(ID_RHO, "mu, normal_pdf, 0.2, 0.1;")) do context, _
        run(options...) = redirect_stdout(devnull) do
            Dynare.identification!(context, Dict{String, Any}("options" => Dict{String, Any}("no_identification_strength" => true, options...)))
        end
        @testset "not supported: $(first(option))" for (option, message) in (
                ("order" => 2) => "order = 2 is not supported", ("order" => 3) => "order = 3 is not supported", ("prior_mc" => 10) => "prior_mc = 10 is not supported",
                ("prior_range" => 1) => "prior_range is not supported", ("gsa_sample_file" => 1) => "gsa_sample_file is not supported",
                ("load_ident_files" => 1) => "load_ident_files is not supported", ("periods" => 200) => "option periods is not supported",
                ("replic" => 10) => "option replic is not supported", ("kalman_algo" => 1) => "option kalman_algo is not supported",
                ("unknown" => 1) => "option unknown is not supported", ("analytic_derivation_mode" => 2) => "the modes are 0, 1, -1 and -2",
                ("parameter_set" => "mle_mode") => "The option parameter_set has to be equal to", ("parameter_set" => "posterior_mode") => "needs the posterior mode",
                ("lik_init" => 6) => "a number from 1 to 5", ("max_dim_subsets_groups" => 0) => "a positive number is needed")
            @test_throws message run(option)
        end
        # the context is not changed, and the values that say nothing are accepted
        params, Σ = copy(context.work.params), copy(context.models[1].Sigma_e)
        r = run("order" => 1, "prior_mc" => 1, "prior_range" => 0, "gsa_sample_file" => 0, "load_ident_files" => 0, "nodisplay" => true, "graph_format" => "pdf")
        @test context.work.params == params && context.models[1].Sigma_e == Σ
        @test r === Dynare.identification_results(context) && r.names == ["rho", "mu"] && r.params == [0.5, 0.2]
        @test r.ide_moments.rank == 2 && r.ide_moments.dMOMENTS[1, :] ≈ [0.2/0.25, 2.0]   # the mean, mu/(1 - rho)
        # what is left out is said
        @test_logs (:warn, r"left out: the identification strength .* and the graphs") match_mode = :any redirect_stdout(devnull) do
            Dynare.identification!(context, Dict{String, Any}())
        end
        @test_logs min_level = Dynare.Logging.Warn run()
    end
    failure(text, options, message) = @test_throws message id_quiet((c, t) -> nothing, text, id_command("no_identification_strength" * options))
    @testset "errors, as in MATLAB" begin
        for (case, model, options, message) in (
                ("unit_root_in_a_observed_variable", "ident_unit_root_levels", ", diffuse_filter, prior_trunc=0", "There are NaN's in the theoretical moments. Make sure"),
                ("unit_root_without_diffuse_filter", "ident_unit_root", ", prior_trunc=0", "The model does not solve for ML_Starting_value (info = 3: Blanchard & Kahn conditions are not satisfied: no stable equilibrium.)"))
            @test occursin(message, ID_BEHAVIOUR[case])
            failure(read(joinpath(ID_DIR, model * ".mod"), String), options, message)
        end
        message = "The model does not solve for prior_mean (info = 3"
        @test occursin(message, ID_BEHAVIOUR["no_solution_at_the_prior_mean"])
        failure(base * id_priors("rho, normal_pdf, 1.5, 0.01;"), "", message)
        message = "VAROBS statement is missing!"
        @test occursin(message, ID_BEHAVIOUR["no_varobs"])
        failure(ID_SMALL * id_priors(ID_RHO), "", message)
        message = "Identification does not (yet) support measurement errors."
        @test occursin(message, ID_BEHAVIOUR["measurement_error"])
        failure(base * id_priors(ID_RHO, "stderr y, inv_gamma_pdf, 0.1, 0.01;"), "", message)
    end
    @testset "report, as in MATLAB: $case" for (case, priors, options) in (
            ("one_parameter", (ID_RHO,), "no_identification_strength, advanced=1"),
            ("two_parameters_advanced", (ID_RHO, "mu, normal_pdf, 0.2, 0.1;"), "no_identification_strength, advanced=1, max_dim_cova_group=5"),
            ("tolerances", (ID_RHO,), "no_identification_strength, tol_deriv=0, tol_sv=1, tol_rank=1.23456789e-9"),
            ("moments_and_reducedform_switches", (ID_RHO,), "no_identification_moments, no_identification_reducedform, no_identification_minimal, no_identification_spectrum"))
        id_quiet(base * id_priors(priors...), id_command(options)) do _, text
            @test id_reports(text) == [strip(ID_BEHAVIOUR[case])]
        end
    end
    @testset "where MATLAB fails" begin
        # one parameter with checks_via_subsets; the moments left out with checks_via_subsets; one endogenous variable; the spectrum with tol_rank = 'robust'
        id_quiet(base * id_priors(ID_RHO), id_command("no_identification_strength, checks_via_subsets=1")) do context, _
            r = Dynare.identification_results(context)
            @test startswith(ID_BEHAVIOUR["subsets_one_parameter"], "ERROR [checks_via_subsets")
            @test all(x -> x.rank == 1 && all(isempty, x.problpars), (r.ide_moments, r.ide_spectrum, r.ide_reducedform, r.ide_dynamic))
        end
        id_run("fwd_varobs_x", "", [id_command("no_identification_strength, checks_via_subsets=1, tol_rank=1e-9")]) do context, text
            r = Dynare.identification_results(context)
            matlab = ID_BEHAVIOUR["subsets_moments_skipped"]
            @test startswith(matlab, "ERROR [display") && isempty(r.ide_moments) && r.error_indicator.identification_moments
            @test startswith(only(id_reports(text)), strip(split(matlab, '\n'; limit = 2)[2]))
        end
        id_quiet(replace(ID_SMALL, "var y x;" => "var y;", " x = y;" => "") * "varobs y;\n" * id_priors(ID_RHO), id_command("no_identification_strength")) do context, _
            @test startswith(ID_BEHAVIOUR["one_endogenous_variable"], "ERROR [legacy_dynamic_g1")
            r = Dynare.identification_results(context)
            @test r.ide_moments.rank == r.ide_minimal.rank - 2 == 1 && r.ide_dynamic.dDYNAMIC[:, 1] ≈ [0.8, -1, 0, 0]
        end
        id_run("as2007_QT", "", [id_command("no_identification_strength, checks_via_subsets=1, max_dim_subsets_groups=2, grid_nbr=100")]) do context, text
            r = Dynare.identification_results(context)
            # MATLAB says that no parameter is identified in the spectrum: its sets for the moments, which are the right ones, are those of Dynare.jl's spectrum
            sets(report, title) = split(match(Regex(title * ".*?:\n\n(.*?)\n\n", "s"), report)[1], '\n')
            matlab, julia = ID_BEHAVIOUR["subsets_spectrum_robust"], only(id_reports(text))
            @test sets(matlab, "SPECTRUM") == ["    $n is not identified!" for n in r.names]
            @test sets(julia, "SPECTRUM") == sets(matlab, "MOMENTS")
        end
    end
    @testset "LaTeX tables" begin
        mktempdir() do tmp
            cd(tmp) do
                write("m.mod", base * id_priors(ID_RHO, "mu, normal_pdf, 0.2, 0.1;") * "identification(no_identification_strength, advanced=1, tex);\n")
                redirect_stdout(() -> dynare("m.mod", "stoponerror"), devnull)
                table = read(joinpath("m", "identification", "m_collin_patterns_prior_mean_1.tex"), String)
                @test strip(replace(table, r"^% \d\d-\w+-\d+ .*$"m => "% DATE")) == strip(ID_BEHAVIOUR["tex_table"])
            end
        end
    end
end
end
