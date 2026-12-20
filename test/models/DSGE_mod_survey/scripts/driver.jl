# Survey driver: runs ONE .mod file of the DSGE_mod copy in Dynare.jl and prints one result line.
# Usage (from the model's folder): julia --project=<Dynare.jl checkout> driver.jl <relative id> <file.mod> <results dir>
# Everything it writes goes to the current folder (the temp copy) and to <results dir>.
ENV["GKSwstype"] = "nul"      # plots off (GR headless)
const ID, FILE, RESDIR = ARGS[1], ARGS[2], ARGS[3]
t_load = @elapsed using Dynare
using Dynare.JSON
println("SURVEY_LOADED seconds=", round(t_load, digits = 1), " threads=", Threads.nthreads())
flush(stdout)

# hard limit: 120 s after Dynare is loaded; kills only this process (the shell loop ends early
# when the process has finished, so it never kills a recycled pid)
const LIMIT = 120
let pid = getpid()
    script = "i=0; while [ \$i -lt $LIMIT ]; do kill -0 $pid 2>/dev/null || exit 0; sleep 1; i=\$((i+1)); done; kill -9 $pid"
    run(`sh -c $script`; wait = false)
end

clean(s) = replace(replace(string(s), '\t' => ' '), r"[\r\n]+" => " | ")
firstline(s) = clean(first(split(string(s), '\n')))

modname = replace(FILE, r"\.mod$" => "")
outcome = "ran to the end"
errtype = ""
errmsg = ""
handler = ""
t0 = time()
try
    ctx = Dynare.dynare(FILE, "stoponerror")
    if ctx isa AbstractVector
        global outcome = "preprocessor error"      # dynare() swallows the preprocessor failure and returns []
    end
catch e
    global outcome = "error"
    global errtype = string(typeof(e))
    global errmsg = firstline(sprint(showerror, e))
    # the statement handler that raised: the frame called by parse_statements!
    try
        st = stacktrace(catch_backtrace())
        names = [string(f.func) for f in st]
        i = findfirst(n -> occursin("parse_statements!", n), names)
        if i !== nothing && i > 1
            global handler = names[i - 1]
        elseif i === nothing
            global handler = "before statements: " * join(unique(names[1:min(end, 6)]), " < ")
        end
    catch
    end
end
secs = round(time() - t0, digits = 1)

# statements and option names of the model as the preprocessor saw them (also when Dynare.jl stopped early)
stm = String[]
try
    mj = JSON.parsefile(joinpath(modname, "model", "json", "modfile.json"); dicttype = Dict{String, Any})
    for s in get(mj, "statements", [])
        name = s["statementName"]
        opts = String[]
        for k in ("options", "options_list")
            haskey(s, k) && s[k] isa AbstractDict && append!(opts, collect(keys(s[k])))
        end
        extra = name == "native" ? clean(get(s, "string", "")) : ""
        push!(stm, name * "\t" * join(sort(unique(opts)), ",") * "\t" * extra)
    end
catch e
    push!(stm, "NO_JSON\t" * firstline(sprint(showerror, e)) * "\t")
end
mkpath(RESDIR)
write(joinpath(RESDIR, ID * ".stmts"), join(stm, "\n") * "\n")
println("SURVEY_RESULT\t", ID, "\t", outcome, "\t", handler, "\t", errtype, "\t", errmsg, "\t", secs)
flush(stdout)
