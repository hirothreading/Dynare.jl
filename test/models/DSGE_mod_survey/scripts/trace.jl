# prints the full stack trace of the first failing non-native statement of a model (statements run in order, continuing after failures)
ENV["GKSwstype"] = "nul"
const ID, FILE = ARGS[1], ARGS[2]
using Dynare
let pid = getpid()
    script = "i=0; while [ \$i -lt 120 ]; do kill -0 $pid 2>/dev/null || exit 0; sleep 1; i=\$((i+1)); done; kill -9 $pid"
    run(`sh -c $script`; wait = false)
end
modname = replace(FILE, r"\.mod$" => "")
Dynare.set_logging(modname)
Dynare.dynare_preprocess(FILE, Any["notmpterms"])
mj = Dynare.parseJSON(modname)
ctx = Dynare.make_context(mj, modname, Dynare.CommandLineOptions(true, true, false))
ctx.work.analytical_steadystate_variables = Dynare.DFunctions.load_model_functions(modname)
for s in mj["statements"]
    name = s["statementName"]
    try
        name == "native" ? Dynare.dynare_parse_eval(s["string"], ctx) : name == "verbatim" ? nothing : Dynare.parse_statements!(ctx, Any[s])
    catch e
        if name in ("stoch_simul", "calib_smoother")
            println("TRACE\t", ID, "\t", name)
            showerror(stdout, e, catch_backtrace()); println()
            break
        end
    end
end
