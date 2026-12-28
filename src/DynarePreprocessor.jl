using DynarePreprocessor_jll
using Pkg

"""
The environment variable that selects the Dynare preprocessor binary: the path of a
`dynare-preprocessor` executable, for example the one of a MATLAB Dynare 7.2 installation
(`<dynare>/preprocessor/dynare-preprocessor`). Unset or empty: the binary of
`DynarePreprocessor_jll`. Read at every call, so it can be set or unset in a running session.
"""
const PREPROCESSOR_ENV = "DYNARE_PREPROCESSOR"

"""
    external_preprocessor() -> Bool

Whether the environment variable `DYNARE_PREPROCESSOR` selects an external preprocessor binary
(instead of the one of `DynarePreprocessor_jll`).
"""
external_preprocessor() = !isempty(get(ENV, PREPROCESSOR_ENV, ""))

"""
    preprocessor_path() -> String

The path of the Dynare preprocessor binary that `dynare` runs: the value of the environment
variable `DYNARE_PREPROCESSOR` when it is set (checked: an existing executable file), otherwise
the binary of `DynarePreprocessor_jll`.
"""
function preprocessor_path()
    external_preprocessor() || return DynarePreprocessor_jll.dynare_preprocessor_path
    # absolute: the preprocessor runs in the folder of the .mod file
    path = abspath(ENV[PREPROCESSOR_ENV])
    isfile(path) ||
        error("$(PREPROCESSOR_ENV) = \"$path\": no such file (it must be the path of a " *
              "dynare-preprocessor executable, e.g. <dynare>/preprocessor/dynare-preprocessor; " *
              "unset it to use DynarePreprocessor_jll)")
    Sys.isexecutable(path) ||
        error("$(PREPROCESSOR_ENV) = \"$path\": the file is not executable")
    return path
end

# which binary runs, for the messages
function preprocessor_description()
    if external_preprocessor()
        return "$(preprocessor_path()) (external binary, environment variable $(PREPROCESSOR_ENV))"
    else
        return "DynarePreprocessor_jll $(module_version(DynarePreprocessor_jll)) ($(DynarePreprocessor_jll.dynare_preprocessor_path))"
    end
end

# The syntax that only the preprocessor of DynarePreprocessor_jll accepts: its tag julia-7.0.0
# (preprocessor commit e4ba461) adds commits that exist on no Dynare release (PORTING_STATUS.md,
# "Preprocessor 7.2: facts"). A stock preprocessor (DYNARE_PREPROCESSOR) rejects them.
const JULIA_ONLY_PREPROCESSOR_SYNTAX =
    ("the option `nonstationary` of `stoch_simul` (commit 7d3a9984)",
     "an `initval` block after an `endval` block (commit e4ba4611)",
     "a `steady_state_model` block using a symbol that it doesn't define (commit 1f183ba1)")

"""
The Dynare preprocessor stopped with an error: `binary` describes the binary that ran (see
[`preprocessor_path`](@ref)), `external` whether it was set by `DYNARE_PREPROCESSOR`, `status` its
exit status, `output` what it printed.
"""
struct DynarePreprocessorError <: Exception
    modfile::String
    binary::String
    external::Bool
    status::Int
    output::String
end

function Base.showerror(io::IO, e::DynarePreprocessorError)
    lines = split(rstrip(e.output), '\n')
    # the preprocessor prints its errors on lines that start with ERROR (with the line and columns)
    errors = filter(l -> occursin(r"^\s*ERROR", l), lines)
    isempty(errors) && (errors = lines[max(1, end - 4):end])
    print(io, "the Dynare preprocessor failed on $(e.modfile) (exit status $(e.status)):\n  ",
          join(errors, "\n  "), "\n  binary: ", e.binary)
    if !e.external && isfile(e.modfile) && occursin(r"^\s*shock_paths\s*[(;]"m, read(e.modfile, String))
        print(io, "\n  (the block shock_paths is not known to this preprocessor: it needs the one of Dynare 7.2; set the environment variable ",
              "$(PREPROCESSOR_ENV) to its path)")
    end
    if e.external
        print(io, "\n  (a stock preprocessor rejects the Julia-only syntax of DynarePreprocessor_jll: ",
              join(JULIA_ONLY_PREPROCESSOR_SYNTAX, "; "), ". Unset $(PREPROCESSOR_ENV) to use DynarePreprocessor_jll)")
    end
end

# the message of the last preprocessor failure in dynare(), which returns [] then
const LAST_PREPROCESSOR_ERROR = Ref{Union{Nothing, DynarePreprocessorError}}(nothing)

"""
    last_preprocessor_error() -> Union{Nothing, DynarePreprocessorError}

The error of the last `dynare` call whose preprocessing failed (`dynare` then prints it and
returns an empty vector); `nothing` if the last call's preprocessing succeeded.
"""
last_preprocessor_error() = LAST_PREPROCESSOR_ERROR[]

"""
    preprocessor_accepts(text) -> Bool

Whether the preprocessor binary in use (see [`preprocessor_path`](@ref)) preprocesses a `.mod`
file with this text without an error. It runs the binary on a file in a temporary folder, with
the arguments of `dynare`. For telling the binaries apart (the pinned build, the one of Dynare
7.2, the build of `preprocessor/`), which accept different options and syntax.
"""
function preprocessor_accepts(text::AbstractString)
    mktempdir() do folder
        write(joinpath(folder, "probe.mod"), text)
        args = ["probe.mod", "language=julia", "json=compute", "notmpterms"]
        cmd = external_preprocessor() ? `$(preprocessor_path()) $args` : `$(dynare_preprocessor()) $args`
        success(pipeline(Cmd(ignorestatus(cmd); dir = folder), stdout = devnull, stderr = devnull))
    end
end

# the .mod file (absolute path) of the last run of the preprocessor and its -D and -I arguments, for bvar_arguments (src/bvar.jl)
const LAST_PREPROCESSOR_ARGUMENTS = Ref{Tuple{String, Vector{String}}}(("", String[]))

function dynare_preprocess(modfilename::String, args::Vector{Any})
    dynare_args = [basename(modfilename), "language=julia", "json=compute"]
    offset = 0
    for a in args
        astring = string(a)
        if !occursin(r"^json=", astring)
            push!(dynare_args, astring)
        end
    end
    @info dynare_args
    LAST_PREPROCESSOR_ARGUMENTS[] = (abspath(modfilename), filter(a -> startswith(a, "-D") || startswith(a, "-I"), dynare_args))
    run_dynare(modfilename, dynare_args)
    write_latex_model_files(modfilename, dynare_args)
    println("")
end

# the statements whose files the preprocessor itself writes
const LATEX_MODEL_STATEMENTS = ("write_latex_original_model", "write_latex_dynamic_model",
                                "write_latex_static_model", "write_latex_steady_state_model")

"""
    write_latex_model_files(modfilename, dynare_args)

If the `.mod` file has one of the commands `write_latex_{original,dynamic,static,steady_state}_model`
(with the option `write_equation_tags`, which the preprocessor checks and applies), writes their
`.tex` files to `<model>/latex/`, as MATLAB Dynare 7.2 does. The preprocessor writes them only when
its output language is MATLAB, so it runs a second and third time: once to expand the macros of
the `.mod` file in its own folder (where `@#include` paths resolve), once in a temporary folder, in
MATLAB mode, on the expanded file. Nothing else runs if the file has no such command.
"""
function write_latex_model_files(modfilename::String, dynare_args::Vector{String})
    folder = isempty(dirname(modfilename)) ? "." : dirname(modfilename)
    file = basename(modfilename)
    name = splitext(file)[1]
    json = joinpath(folder, name, "model", "json", "modfile.json")
    command = Regex("\"statementName\"\\s*:\\s*\"(" * join(LATEX_MODEL_STATEMENTS, "|") * ")\"")
    (isfile(json) && occursin(command, read(json, String))) || return nothing
    # the user's options (macro definitions and the like), without those of Julia's run
    options = filter(a -> !occursin(r"^(language=|json=|output=|onlyjson$|onlymacro|savemacro)", a),
                     dynare_args[2:end])
    mktempdir() do tmp
        expanded = joinpath(tmp, file)
        run_dynare(modfilename, [file; options; "onlymacro"; "savemacro=$expanded"]; echo = false)
        run_dynare(expanded, [file; options]; echo = false)
        target = joinpath(folder, name, "latex")
        mkpath(target)
        source = joinpath(tmp, name, "latex")
        for f in readdir(source)
            endswith(f, ".tex") && cp(joinpath(source, f), joinpath(target, f); force = true)
        end
    end
    return nothing
end

# `echo`: whether the preprocessor's messages are printed (they are kept for the error message)
function run_dynare(modfilename::String, dynare_args::Vector{String}; echo::Bool = true)
    external = external_preprocessor()
    binary = preprocessor_description()
    if !echo
        # a further run of the same binary (write_latex_model_files)
    elseif external
        @info "Dynare preprocessor: $binary"
    else
        @info "Dynare preprocessor version: $(module_version(DynarePreprocessor_jll))"
    end
    # the jll's command carries the library path its binary needs
    cmd = external ? `$(preprocessor_path()) $dynare_args` : `$(dynare_preprocessor()) $dynare_args`
    directory = dirname(modfilename)
    isempty(directory) || (cmd = Cmd(cmd; dir = directory))
    # the preprocessor writes its messages, errors included, on its standard output: they are
    # shown as before and kept for the error message
    pipe = Pipe()
    proc = run(pipeline(ignorestatus(cmd), stdout = pipe, stderr = pipe); wait = false)
    close(pipe.in)
    output = IOBuffer()
    for line in eachline(pipe; keep = true)
        echo && print(stdout, line)
        print(output, line)
    end
    wait(proc)
    if !success(proc)
        status = proc.termsignal != 0 ? 128 + Int(proc.termsignal) : Int(proc.exitcode)
        throw(DynarePreprocessorError(modfilename, binary, external, status, String(take!(output))))
    end
    return nothing
end
