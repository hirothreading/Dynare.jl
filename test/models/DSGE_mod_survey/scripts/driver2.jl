# Survey pass 2: runs a model statement by statement and CONTINUES after a failing statement,
# to see every statement Dynare.jl cannot handle, not only the first. Same limits as driver.jl.
# Usage (from the model's folder): julia --project=<Dynare.jl checkout> driver2.jl <id> <file.mod> <results dir>
# Statement handlers are those of Dynare.parse_statements!; `native` statements are evaluated
# as Dynare.jl does (dynare_parse_eval); `verbatim` blocks are skipped as Dynare.jl skips them.
ENV["GKSwstype"] = "nul"
const ID, FILE, RESDIR = ARGS[1], ARGS[2], ARGS[3]
t_load = @elapsed begin
    using Dynare
    using Dynare.JSON
    path_loaded = try
        @eval using PATHSolver
        true
    catch
        false
    end
end
println("SURVEY_LOADED seconds=", round(t_load, digits = 1), " PATHSolver=", path_loaded)
flush(stdout)
const LIMIT = 120
let pid = getpid()
    script = "i=0; while [ \$i -lt $LIMIT ]; do kill -0 $pid 2>/dev/null || exit 0; sleep 1; i=\$((i+1)); done; kill -9 $pid"
    run(`sh -c $script`; wait = false)
end
clean(s) = replace(replace(string(s), '\t' => ' '), r"[\r\n]+" => " | ")
firstline(s) = clean(first(split(string(s), '\n')))
short(s, n = 200) = (t = clean(s); length(t) > n ? first(t, n) * "..." : t)

modname = replace(FILE, r"\.mod$" => "")
t00 = time()
local context
try
    Dynare.set_logging(modname)
    Dynare.dynare_preprocess(FILE, Any["notmpterms"])
    mj = Dynare.parseJSON(modname)
    context = Dynare.make_context(mj, modname, Dynare.CommandLineOptions(true, true, false))
    context.work.analytical_steadystate_variables = Dynare.DFunctions.load_model_functions(modname)
    stmts = get(mj, "statements", [])
    println("SURVEY2_MODEL\t", ID, "\tok\t", length(stmts), " statements")
    flush(stdout)
    nat_fail = 0; nat_ok = 0; nat_first = String[]
    for (i, s) in enumerate(stmts)
        name = s["statementName"]
        if name == "verbatim"
            println("SURVEY2_STMT\t", ID, "\t", i, "\tverbatim\tskipped (as Dynare.jl does)\t0.0\t")
            continue
        end
        if name != "native"
            println("SURVEY2_START\t", ID, "\t", i, "\t", name); flush(stdout)
        end
        t0 = time()
        status = "ok"; err = ""
        try
            if name == "native"
                Dynare.dynare_parse_eval(s["string"], context)
            else
                Dynare.parse_statements!(context, Any[s])
            end
        catch e
            status = "FAIL"
            err = short(first(split(sprint(showerror, e), '\n')))
        end
        dt = round(time() - t0, digits = 1)
        if name == "native"
            if status == "ok"
                nat_ok += 1
            else
                nat_fail += 1
                length(nat_first) < 3 && push!(nat_first, short(s["string"], 80) * " => " * err)
            end
        else
            println("SURVEY2_STMT\t", ID, "\t", i, "\t", name, "\t", status, "\t", dt, "\t", err)
            flush(stdout)
        end
    end
    println("SURVEY2_NATIVE\t", ID, "\tok=", nat_ok, "\tfail=", nat_fail, "\t", join(nat_first, " ;; "))
catch e
    println("SURVEY2_MODEL\t", ID, "\tFAIL\t", short(sprint(showerror, e)))
end
println("SURVEY2_DONE\t", ID, "\t", round(time() - t00, digits = 1))
flush(stdout)
