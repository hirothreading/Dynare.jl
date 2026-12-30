# Parity test: the samples of parameters and the stability mapping of the command sensitivity (src/gsa/) against MATLAB Dynare 7.2. Cases: cases.txt; fixtures: inputs.csv (MATLAB's
# random numbers), fixtures.csv and reports.txt (make_fixtures.m, run by run_matlab.sh). What is compared and how: README.md.
using Dynare
using LinearAlgebra
using Test

const GS_DIR = @__DIR__
gs_lines(file) = [l for l in eachline(joinpath(GS_DIR, file)) if !startswith(l, "# ") && !isempty(strip(l))]
const GS_CASES = [NamedTuple{(:name, :model, :defines, :options)}(Tuple(String.(strip.(split(l, '|'))))) for l in gs_lines("cases.txt")]
const GS_FX = Dict(c.name => Dict{String, Matrix{Float64}}() for c in GS_CASES)
for l in gs_lines("fixtures.csv")
    f = split(l, ',')
    m, n = parse.(Int, f[3:4])
    GS_FX[f[1]][String(f[2])] = reshape(m*n == 0 ? Float64[] : parse.(Float64, f[5:end]), m, n)
end
const GS_PERMUTATIONS = Dict(c.name => Vector{Int}[] for c in GS_CASES)
const GS_NORMALS = Dict(c.name => Matrix{Float64}[] for c in GS_CASES)
for l in gs_lines("inputs.csv")
    f = split(l, ',')
    if f[2] == "permutation"
        push!(GS_PERMUTATIONS[f[1]], parse.(Int, f[3:end]))
    else
        push!(GS_NORMALS[f[1]], reshape(parse.(Float64, f[5:end]), parse(Int, f[3]), parse(Int, f[4])) ./ 1e6)
    end
end
const GS_REPORTS = Dict(String(strip(first(split(p, '\n')))) => String(last(split(p, '\n'; limit = 2)))
                        for p in split(read(joinpath(GS_DIR, "reports.txt"), String), "##### ")[2:end])

# the options of a command, as the preprocessor's JSON gives them
gs_options(text) = Dict{String, Any}(q[1] => something(tryparse(Int, q[2]), tryparse(Float64, q[2]), q[2])
                                     for q in (String.(strip.(split(o, '='))) for o in split(text, ',') if !isempty(strip(o))))
# the report, from the title of the stability mapping on, without empty lines
gs_report(text) = (s = findfirst("Sensitivity Analysis: Stability mapping", text); [rstrip(l) for l in split(text[first(s):end], '\n') if !isempty(strip(l))])

# the model of this folder with its macro variables, then the commands (in a temporary folder)
function gs_run(f, model, defines, commands = "")
    text = join("@#define " * replace(d, "=" => " = ") * "\n" for d in split(defines)) *
           replace(read(joinpath(GS_DIR, model * ".mod"), String), "\"../" => "\"" * joinpath(dirname(GS_DIR), ""))
    return mktempdir() do tmp
        cd(tmp) do
            cp(joinpath(GS_DIR, "toy_data.csv"), "toy_data.csv")
            cp(joinpath(GS_DIR, "nkm_point.mat"), "nkm_point.mat")
            write("m.mod", text * "\n" * commands * "\n")
            context = open(io -> redirect_stdout(() -> dynare("m.mod", "stoponerror"), io), "out.txt", "w")
            f(context, read("out.txt", String))
        end
    end
end
function gs_sensitivity(context, options; draws = Dynare.SensitivityDraws(), more...)
    file, io = mktemp()
    r = redirect_stdout(() -> Dynare.sensitivity!(context, Dict{String, Any}("options" => options); draws = draws, more...), io)
    close(io)
    return r, read(file, String)
end

function gs_close(label, x, y, tol; scale = max.(1, abs.(y)))
    size(x) == size(y) || (println("  $label: sizes $(size(x)) and $(size(y))"); return false)
    isnan.(x) == isnan.(y) || (println("  $label: not the same NaN"); return false)
    gap = [isequal(a, b) || a == b || isnan(a) ? 0.0 : abs(a - b)/s for (a, b, s) in zip(x, y, scale)]
    worst = maximum(gap; init = 0.0)
    get(ENV, "GS_VERBOSE", "") == "1" && worst > 0 && println("  $label: the largest gap is $worst")
    worst <= tol || println("  $label: the largest gap is $worst, the tolerance $tol")
    return worst <= tol
end
gs_vec(fx, field) = Int.(vec(fx[field]))

function gs_compare(c, r, text, draws)
    fx = GS_FX[c.name]
    l(field) = "$(c.name) $field"
    rows = 1:size(fx["lpmat"], 1)
    X = [r.lpmat0 r.lpmat]
    N = size(X, 1)
    @test isempty(draws.permutations) && isempty(draws.normals)
    @test gs_close(l("lpmat0"), r.lpmat0[rows, :], fx["lpmat0"], 1e-9)
    @test gs_close(l("lpmat"), r.lpmat[rows, :], fx["lpmat"], 1e-9)
    @test gs_close(l("sample_mean"), sum(X; dims = 1) ./ N, fx["sample_mean"], 1e-9)
    @test gs_close(l("sample_square"), sum(abs2, X; dims = 1) ./ N, fx["sample_square"], 1e-9)
    # which draws have a solution, and why the others have none: exactly
    for field in ("istable", "iunstable", "ixun", "iindeterm", "iwrong", "infox")
        @test getfield(r, Symbol(field)) == gs_vec(fx, field)
    end
    @test r.istable == gs_vec(fx, "irestriction")
    # the eigenvalues: 1/|λ| where |λ| > 1 (some are infinite)
    folded(x) = isnan(x) ? NaN : x > 1 ? 2 - 1/x : x
    # (MATLAB sets those before the first draw with a solution to zero: README.md)
    kept = isempty(r.istable) ? rows : max(1, r.istable[1]):last(rows)
    @test gs_close(l("egg"), folded.(abs.(r.egg[:, kept])), folded.(fx["egg_abs"][:, kept]), 1e-9)
    known = [k for k in rows if r.infox[k] in (0, 3, 4, 5)]
    @test gs_close(l("yys"), r.yys[:, known], fx["yys"][:, known], 1e-9)
    @test gs_close(l("x0"), reshape(r.x0, :, 1), reshape(fx["x0"], :, 1), 1e-9)
    # MATLAB's filtering of the (absent) restrictions on moments and IRFs compares all the stable draws with none
    names = unique(first(split(k, '.')) for k in keys(fx) if occursin('.', k) && !endswith(first(split(k, '.')), "_calib"))
    @test sort(names) == sort([f.name for f in r.filters])
    for f in r.filters
        @test gs_close(l(f.name * ".pvalue"), reshape(f.pvalue, :, 1), fx[f.name * ".pvalue"], 1e-9)
        @test gs_close(l(f.name * ".statistic"), reshape(f.statistic, :, 1), fx[f.name * ".statistic"], 1e-9)
        @test f.selected == gs_vec(fx, f.name * ".selected")
        for (k, found) in enumerate(f.correlations)
            pairs = fx[f.name * ".pairs$k"]
            @test [(j, i) for (j, i, _) in found] == [(Int(q[2]), Int(q[1])) for q in eachrow(pairs)] || [(j, i) for (j, i, _) in found] == [(Int(q[1]), Int(q[2])) for q in eachrow(pairs)]
        end
    end
    @test gs_report(text) == gs_report(GS_REPORTS[c.name])
    return nothing
end

@testset "sensitivity: samples and stability mapping against MATLAB Dynare 7.2" begin
    only_models = split(get(ENV, "GS_ONLY", ""), ','; keepempty = false)
    for key in unique((c.model, c.defines) for c in GS_CASES)
        isempty(only_models) || key[1] in only_models || continue
        # (the command in the file, without effect here: parameters without priors are accepted only then)
        gs_run(key..., "sensitivity(stab = 0);") do context, _
            before = (copy(context.work.params), copy(context.models[1].Sigma_e), copy(context.results.model_results[1].trends.endogenous_steady_state))
            for c in GS_CASES
                (c.model, c.defines) == key || continue
                @testset "$(c.name)" begin
                    draws = Dynare.SensitivityDraws(permutations = copy(GS_PERMUTATIONS[c.name]), normals = copy(GS_NORMALS[c.name]))
                    r, text = gs_sensitivity(context, merge(gs_options(c.options), Dict{String, Any}("nograph" => true)); draws = draws)
                    gs_compare(c, r, text, draws)
                    @test Dynare.sensitivity_results(context) === r
                end
            end
            # the command doesn't change the model
            @test isequal(before, (context.work.params, context.models[1].Sigma_e, context.results.model_results[1].trends.endogenous_steady_state))
        end
    end
end

@testset "sensitivity: the command in a .mod file, its figures and its errors" begin
    gs_run("toy", "", "sensitivity(Nsam = 60, nodisplay, graph_format = (pdf), pvalue_ks = 0.5);\nsensitivity(Nsam = 100);\nsensitivity(Nsam = 40, stab = 0);") do context, text
        first_command, second = Dynare.sensitivity_results(context; command = 1), Dynare.sensitivity_results(context)
        @test size(first_command.lpmat, 1) == 60 && size(second.lpmat, 1) == 100
        @test count("Sensitivity Analysis: Stability mapping", text) == 2
        # the options of the figures stay in force for the second command, which replaces the figures of the first
        files = vcat([f.files for f in second.filters]...)
        @test !isempty(files) && all(f -> isfile(f) && filesize(f) > 1000 && occursin(joinpath("gsa", "m_prior_"), f), files)
        @test all(f -> isempty(f.files) == isempty(f.selected), [first_command.filters; second.filters])
        r, _ = gs_sensitivity(context, Dict{String, Any}("Nsam" => 100, "nograph" => true))
        @test all(f -> isempty(f.files), r.filters) && !any(isfile, files)
        # any number of tasks gives the same numbers, and so does a second run
        a, _ = gs_sensitivity(context, Dict{String, Any}("Nsam" => 200); ntasks = 1)
        b, _ = gs_sensitivity(context, Dict{String, Any}("Nsam" => 200); ntasks = 3)
        @test all(isequal(getfield(a, k), getfield(b, k)) for k in (:lpmat0, :lpmat, :infox, :egg, :yys, :istable, :x0))
        @test gs_sensitivity(context, Dict{String, Any}("stab" => 0))[1] === nothing
        for (options, message) in (("load_redform" => 1) => "not supported", ("morris" => 1) => "not supported", ("rmse" => 1) => "needs the option datafile", ("ppost" => 1) => "not supported",
                                   ("identification" => 1) => "not supported", ("load_rmse" => 1) => "not supported", ("loglinear" => 1) => "not supported",
                                   ("namendo" => "nobody") => "no such endogenous variable", ("Nsam" => 0) => "positive integer", ("ilptau" => 3) => "ilptau", ("pprior" => 0) => "mode_file",
                                   ("neighborhood_width" => -0.1) => "positive number", ("prior_range" => 2) => "0 and 1")
            @test_throws message gs_sensitivity(context, Dict{String, Any}(options))
        end
        @test_throws "incompatible with prior sampling" gs_sensitivity(context, Dict{String, Any}("neighborhood_width" => 0.1, "pprior" => 1))
        @test_throws "not found" gs_sensitivity(context, Dict{String, Any}("pprior" => 0, "mode_file" => "nothing_here"))
    end
end
