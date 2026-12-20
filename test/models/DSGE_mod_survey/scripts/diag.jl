# Diagnosis of "steady state computation returns nothing": runs the model's statements up to the first
# steady / stoch_simul / check / perfect_foresight statement (continuing after failed ones), then solves
# the static model by hand the way Dynare.solve_steady_state_! does, but shows the solver's return code.
ENV["GKSwstype"] = "nul"
const ID, FILE = ARGS[1], ARGS[2]
using Dynare, LinearAlgebra
using Dynare.JSON
using Dynare.NonlinearSolve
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
    name in ("steady", "stoch_simul", "check", "perfect_foresight_setup", "estimation", "calib_smoother", "ramsey_model") && break
    try
        name == "native" ? Dynare.dynare_parse_eval(s["string"], ctx) :
        name == "verbatim" ? nothing : Dynare.parse_statements!(ctx, Any[s])
    catch
    end
end
m = ctx.models[1]; w = ctx.work; tr = ctx.results.model_results[1].trends
println("DIAG\t", ID, "\thas_steady_state_model=", ctx.modfileinfo.has_steadystate_file,
        "\tanalytical_vars=", length(w.analytical_steadystate_variables), "\tendogenous_nbr=", m.endogenous_nbr,
        "\toriginal_endogenous_nbr=", m.original_endogenous_nbr, "\thas_initval=", ctx.modfileinfo.has_initval,
        "\tlinear=", get(mj["model_info"], "is_linear", "?") )
names = Dynare.get_endogenous(ctx.symboltable)
miss = setdiff(1:m.original_endogenous_nbr, w.analytical_steadystate_variables)
println("DIAG\t", ID, "\tparams NaN=", count(isnan, w.params), "\tstart vector length=", length(tr.endogenous_steady_state),
        "\tendogenous not set by steady_state_model: ", isempty(w.analytical_steadystate_variables) ? "(no steady_state_model)" : join(names[miss], ","))
ws = Dynare.StaticWs(ctx)
exo = zeros(m.exogenous_nbr)
x0 = !isempty(tr.endogenous_steady_state) ? Float64.(tr.endogenous_steady_state) : !isempty(w.initval_endogenous) ? vec(Float64.(w.initval_endogenous)) : zeros(m.endogenous_nbr)
f! = Dynare.make_static_residuals(ws.temporary_values, exo, w.params)
j! = Dynare.make_static_jacobian(ws.temporary_values, exo, w.params)
for (label, y0) in (("start=initval-or-zeros", x0), ("start=ones", ones(m.endogenous_nbr)))
    r = zeros(m.endogenous_nbr)
    f!(r, y0, w.params)
    fj = NonlinearFunction(f!, jac = j!, jac_prototype = ws.derivatives[1])
    prob = NonlinearProblem(fj, y0, w.params)
    try
        res = NonlinearSolve.solve(prob, Dynare.TrustRegion(), abstol = cbrt(eps()))
        println("DIAG\t", ID, "\t", label, "\tresidual at start: max=", maximum(abs, r), " nonfinite=", count(!isfinite, r),
                "\tretcode=", res.retcode, "\tfinal resid=", norm(res.resid, Inf))
    catch e
        println("DIAG\t", ID, "\t", label, "\tresidual nonfinite=", count(!isfinite, r), "\tsolver threw ", first(split(sprint(showerror, e), '\n')))
    end
end
