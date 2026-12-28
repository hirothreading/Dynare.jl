# Parity test: the LaTeX output commands (write_latex_{original,dynamic,static,steady_state}_model, write_latex_definitions,
# write_latex_parameter_table, write_latex_prior_table, collect_latex_files) against the .tex files that MATLAB Dynare 7.2
# writes (stock files). Fixtures: fixtures/<case>/*.tex, written by make_fixtures.m (run_matlab.sh); README.md. The
# files are compared as text. The one line that differs is replaced on both sides: the date of the prior table.
using Dynare
using Test
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # PP_72, pp_last_error_message

const LATEX_DIR = @__DIR__
const LATEX_CASES = ["sw_latex", "NKM_latex", "nonames_latex", "names_latex", "priors_latex", "trunc_latex"]
const LATEX_INPUTS = [joinpath(LATEX_DIR, "NKM_common.inc"), joinpath(LATEX_DIR, "trunc_data.csv"),
                      joinpath(LATEX_DIR, "..", "..", "models", "DSGE_mod", "Smets_Wouters_2007", "usmodel_data.mat")]

# the date line of write_latex_prior_table: "% 28-Dec-2026 02:21:37 " (MATLAB's datestr(now, 0))
normalize_tex(text) = replace(text, r"^% \d{2}-[A-Z][a-z]{2}-\d{4} \d{2}:\d{2}:\d{2} $"m => "% DATE ")

# runs dynare on a copy of the case in `folder`; the .tex files it writes, by name
function run_latex_case(folder, name)
    for f in [joinpath(LATEX_DIR, name * ".mod"); LATEX_INPUTS]
        cp(f, joinpath(folder, basename(f)); force = true)
    end
    context = cd(folder) do
        dynare(name, "stoponerror")
    end
    files = Dict{String,String}()
    latex = joinpath(folder, name, "latex")
    if isdir(latex)
        for f in readdir(latex)
            endswith(f, ".tex") && (files[f] = read(joinpath(latex, f), String))
        end
    end
    binder = name * "_TeX_binder.tex"
    isfile(joinpath(folder, binder)) && (files[binder] = read(joinpath(folder, binder), String))
    return context, files
end

@testset "LaTeX output: the files of MATLAB Dynare 7.2" begin
    @testset "$name" for name in LATEX_CASES
        reference = joinpath(LATEX_DIR, "fixtures", name)
        mktempdir() do folder
            context, files = run_latex_case(folder, name)
            @test context isa Dynare.Context
            @test sort(collect(keys(files))) == sort(readdir(reference))
            for f in readdir(reference)
                expected = normalize_tex(read(joinpath(reference, f), String))
                written = normalize_tex(get(files, f, ""))
                @testset "$f" begin
                    @test written == expected
                end
            end
        end
    end
end

const LATEX_SMALL = "var y; varexo e; parameters rho; rho = 0.5;\nmodel(linear); y = rho*y(-1) + e; end;\n" *
                    "shocks; var e; stderr 0.1; end;\n"

# runs dynare on `text`; returns the context (or the error) and whether the model has a latex folder
function run_latex_text(text; args...)
    mktempdir() do folder
        write(joinpath(folder, "small.mod"), text)
        result = try
            cd(() -> dynare("small", "stoponerror"), folder)
        catch e
            e
        end
        return result, isdir(joinpath(folder, "small", "latex"))
    end
end

@testset "LaTeX output: options and messages" begin
    # nothing is written when no command asks for it
    result, written = run_latex_text(LATEX_SMALL)
    @test result isa Dynare.Context
    @test !written
    # none of the table commands has an option
    result, written = run_latex_text(LATEX_SMALL * "write_latex_definitions(x);\n")
    @test result isa Exception && occursin("take no argument and no option", sprint(showerror, result))
    result, written = run_latex_text(LATEX_SMALL * "write_latex_definitions; y = 1;\n")
    @test result isa Exception && occursin("take no argument and no option", sprint(showerror, result))
    @test !written
    # the preprocessor rejects an unknown option of a model command
    Dynare.LAST_PREPROCESSOR_ERROR[] = nothing
    result, written = run_latex_text(LATEX_SMALL * "write_latex_dynamic_model(no_such_option);\n")
    @test !isempty(pp_last_error_message())
    @test !written
    # @#include relative to the folder of the .mod file, and a macro defined on the command line, in the model files
    mktempdir() do folder
        mkdir(joinpath(folder, "inc"))
        write(joinpath(folder, "inc", "eq.inc"), "model(linear); y = rho*y(-1) + @{COEF}*e; end;\n")
        write(joinpath(folder, "m.mod"), "var y; varexo e; parameters rho; rho = 0.5;\n" *
                                         "@#include \"inc/eq.inc\"\nwrite_latex_dynamic_model;\n")
        context = cd(() -> dynare("m", "-DCOEF=7", "stoponerror"), folder)
        @test context isa Dynare.Context
        content = read(joinpath(folder, "m", "latex", "dynamic_content.tex"), String)
        @test occursin("7", content) && occursin("{y}_{t-1}", content)
    end
end
