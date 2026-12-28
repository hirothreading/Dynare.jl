# Parity test: purely forward (fwd_*), purely backward (bwd_*) and static (static_*) models, and mixed ones as the control
# (mixed_*), through the commands, against MATLAB Dynare 7.2 (stock files). Cases: cases.txt; fixtures: fixtures.csv, info.csv,
# data_*.csv (make_fixtures.m, run by run_matlab.sh). Differences from MATLAB: README.md. The .mod files run through
# dynare() in a temporary folder.
using Dynare
using Dynare.Printf: @printf
using Test

const NL_DIR = @__DIR__
const NL_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

nl_lines(file) = [l for l in eachline(joinpath(NL_DIR, file)) if !startswith(l, "#") && !isempty(strip(l))]

const NL_CASES = [NamedTuple{(:name, :model, :defines, :commands)}(Tuple(String.(strip.(split(l, '|'))))) for l in nl_lines("cases.txt")]
# case => (object, name) => values
const NL_FX = let d = Dict{String, Dict{Tuple{String, String}, Vector{Float64}}}()
    for l in nl_lines("fixtures.csv")
        f = split(l, ',')
        get!(d, String(f[1]), Dict{Tuple{String, String}, Vector{Float64}}())[(String(f[2]), String(f[3]))] = parse.(Float64, f[4:end])
    end
    d
end
const NL_INFO = Dict((String(f[1]), String(f[2])) => String(f[3]) for f in (split(l, ','; limit = 3) for l in nl_lines("info.csv")))

# equal infinite values, and NaN on both sides, are a match
nl_gap(x::Real, y::Real) = isequal(x, y) || x == y ? 0.0 : (g = abs(x - y)/max(1.0, abs(y)); isnan(g) ? Inf : g)
nl_gap(x, y) = length(x) == length(y) ? maximum(nl_gap(a, b) for (a, b) in zip(x, y); init = 0.0) : Inf
# sorted moduli of eigenvalues, as ../steady_check compares them: those below 1e6 at the tolerance; the others (infinite, or huge
# from rounding: 9.4e16 in MATLAB on arm64 for the mixed model, another number on x86_64) are only counted
function nl_eigval_gap(x, y)
    length(x) == length(y) || return Inf
    finite(v) = filter(<(1e6), v)
    return length(finite(x)) == length(finite(y)) ? nl_gap(finite(x), finite(y)) : Inf
end

# runs a case in a temporary folder, then f(context) there; returns the exception, or [] when the preprocessor stops
function nl_run(f, case; commands = case.commands)
    return mktempdir() do tmp
        defines = join("@#define " * replace(d, "=" => " = ") * "\n" for d in split(case.defines))
        write(joinpath(tmp, case.name * ".mod"),
              defines * read(joinpath(NL_DIR, case.model * ".mod"), String) * "\n" * commands * "\n")
        data = "data_$(case.model).csv"
        isfile(joinpath(NL_DIR, data)) && cp(joinpath(NL_DIR, data), joinpath(tmp, data))
        cd(tmp) do
            context = try
                redirect_stdout(() -> dynare(case.name * ".mod", "stoponerror"), devnull)
            catch e
                e
            end
            f(context)
        end
    end
end

nl_shocks(T) = hcat([0.02*sin(1.7*t) for t in 1:T], [0.01*cos(2.3*t) for t in 1:T])   # make_fixtures.m

function nl_loglik(context, model)
    D = Dynare
    varobs = context.work.observed_variables
    observations = D.get_transposed_data!(context, "data_$model.csv", D.EstimationOptions().data, varobs,
                                          D.Undated(typemin(Int)), D.Undated(typemin(Int)), 0)
    ssws = D.SSWs(context, observations, varobs)
    D.set_riccati_tol!(context, -1)
    names = D.matlab_parameter_name.(D.get_parameter_names(context.work.estimated_parameters))
    return θ -> D.loglikelihood([θ[n] for n in names], context, observations, ssws)
end

# the value of Dynare.jl for a row of fixtures.csv
function nl_value(context, case, object, name)
    D = Dynare
    r = context.results.model_results[1]
    st = context.symboltable
    ss = r.stoch_simul
    mom = ss.theoretical_moments
    row(x) = x[parse(Int, name), :]
    if object == "steady_state"
        # oo_.steady_state is the terminal one after an endval block, and in logarithms after stoch_simul(loglinear)
        ys = context.modfileinfo.has_endval ? r.trends.endogenous_terminal_steady_state : r.trends.endogenous_steady_state
        y = ys[st[name].orderintype]
        return [occursin("loglinear", case.commands) ? log(y) : y]
    elseif object == "eigval"
        c = D.check_results(context)
        return sort(abs.(c === nothing ? r.linearrationalexpectations.eigenvalues : c.eigenvalues))
    elseif object in ("order_var", "ys")
        return getfield(ss.dr, Symbol(object))
    elseif startswith(object, "gh")
        return row(getfield(ss.dr, Symbol(object)))
    elseif object == "simult"
        y = D.simult_(ss.dr.ys, ss.dr, nl_shocks(8); order = ss.dr.order)
        # MATLAB returns no initial value for a model without lags
        return y[st[name].orderintype, (context.models[1].maximum_lag == 0 ? 2 : 1):end]
    elseif object == "mean"
        return row(mom.mean)
    elseif object in ("var", "contemporaneous_correlation", "variance_decomposition")
        return row(getfield(mom, Symbol(object)))
    elseif object in ("autocorr", "conditional_variance_decomposition")
        k, i = parse.(Int, split(name, ':'))
        return object == "autocorr" ? mom.autocorr[k][i, :] : mom.conditional_variance_decomposition[i, :, k]
    elseif object == "irf"
        v, e = rsplit(name, '_'; limit = 2)
        return collect(r.irfs[Symbol(e)][:, Symbol(v)])
    elseif object == "endo_simul"
        return D.deterministic_simulation(context).endo_simul[st[name].orderintype, :]
    elseif object == "forecast"
        f, v = split(name, ':')
        return getfield(D.forecast_results(context), Symbol(f))[v]
    elseif object == "smoothed"
        return r.estimation.smoother.smoothed_variables[:, st[name].orderintype]
    elseif object == "smoothed_shock"
        s = r.estimation.smoother
        return s.smoothed_shocks[:, findfirst(==(name), s.exogenous_names)]
    elseif object == "loglik"
        fx = NL_FX[case.name]
        return [nl_loglik(context, case.model)(Dict(k[2] => v[1] for (k, v) in fx if k[1] == "param"))]
    elseif object == "welfare"
        w = r.planner_objective_value
        for f in split(name, '.')
            w = getproperty(w, Symbol(f))
        end
        return [w]
    end
    error("no value for $object")
end

# the simulation of stoch_simul with MATLAB's shocks
function nl_replay!(context, case)
    fx = NL_FX[case.name]
    shocks = hcat([fx[("exo_simul", e)] for e in Dynare.get_exogenous(context.symboltable)]...)
    options = Dict{String, Any}("order" => 1, "periods" => 30, "drop" => 5, "irf" => 0, "nograph" => true)
    redirect_stdout(() -> Dynare.stoch_simul!(context, Dict{String, Any}("options" => options); exo_simul = shocks), devnull)
    return context.results.model_results[1].stoch_simul
end

# not compared here: the maximum residual (zero to the tolerance of the solver), the point of the likelihood, the optimum of osr
const NL_NOT_COMPARED = ("error", "param", "osr_param", "osr_objective")

function nl_check(case, context)
    @test context isa Dynare.Context
    context isa Dynare.Context || (println("  $(case.name): ", first(sprint(showerror, context), 300)); return)
    gaps = Dict{String, Float64}()
    for ((object, name), ref) in NL_FX[case.name]
        object in NL_NOT_COMPARED && continue
        gaps[object] = max(get(gaps, object, 0.0), (object == "eigval" ? nl_eigval_gap : nl_gap)(nl_value(context, case, object, name), ref))
    end
    if haskey(NL_INFO, (case.name, "status"))
        @test Dynare.deterministic_simulation(context).status == (NL_INFO[(case.name, "status")] == "1")
    end
    object = argmax(gaps)
    @printf("  %-22s %3d values, largest gap %.1e (%s)\n", case.name, sum(length, values(NL_FX[case.name])), gaps[object], object)
    for (object, gap) in sort!(collect(gaps))
        gap <= NL_TOL || println("    $object: gap $gap")
        @test gap <= NL_TOL
    end
end

# MATLAB stops, Dynare.jl too, with another message
const NL_MESSAGES = Dict(
    "Blanchard & Kahn conditions are not satisfied: indeterminacy." => "UndeterminateSystemException",
    "Blanchard & Kahn conditions are not satisfied: no stable equilibrium." => "UnstableSystemException",
    # the preprocessor of Dynare 7.2 itself
    "Dynare: preprocessing failed" => "Extended path is not supported for purely forward-looking models")
nl_text(s) = strip(replace(s, r"[\s,]+" => " "))

# compared apart, below (README.md, "Differences from MATLAB")
const NL_APART = ("fwd_fc", "static_fc", "fwd_pf_solve12", "static_pf_solve12", "bwd_pfwee", "static_pfwee", "bwd_ep",
                  "fwd_sim", "bwd_sim", "static_sim", "mixed_sim", "fwd_osr", "mixed_osr", "fwd_unit_est")
nl_case(name) = only(c for c in NL_CASES if c.name == name)
nl_path_gap(context, name) = maximum(nl_gap(nl_value(context, nl_case(name), k[1], k[2]), v) for (k, v) in NL_FX[name] if k[1] == "endo_simul")

@testset verbose = true "models without lags or leads (MATLAB Dynare 7.2)" begin
    @testset "$(case.name)" for case in NL_CASES
        case.name in NL_APART && continue
        nl_run(case) do context
            if NL_INFO[(case.name, "failed")] == "0"
                nl_check(case, context)
            elseif context isa Vector
                # Dynare 7.2's preprocessor (DYNARE_PREPROCESSOR) stops as in MATLAB
                @test NL_INFO[(case.name, "message")] == "Dynare: preprocessing failed"
            else
                @test context isa Exception
                message = NL_INFO[(case.name, "message")]
                context isa Exception && @test occursin(get(NL_MESSAGES, message, message), nl_text(sprint(showerror, context)))
            end
        end
    end
    @testset "simulation with MATLAB's shocks: $model" for model in ("fwd", "bwd", "static", "mixed")
        case = nl_case(model * "_sim")
        nl_run(case) do context
            @test context isa Dynare.Context
            ss = nl_replay!(context, case)
            st = context.symboltable
            # without lags MATLAB loses the first period (simult.m removes an initial value that simult_.m didn't return)
            first_period = model in ("fwd", "static") ? 2 : 1
            fx = NL_FX[case.name]
            @test size(ss.endo_simul, 2) == 30
            @test maximum(nl_gap(ss.endo_simul[st[k[2]].orderintype, first_period:end], v) for (k, v) in fx if k[1] == "stoch_simul") <= NL_TOL
            if first_period == 1
                n = length(ss.simulated_moments.mean)
                @test nl_gap(ss.simulated_moments.mean, [fx[("mean", "$i")][1] for i in 1:n]) <= NL_TOL
                @test nl_gap(ss.simulated_moments.var, vcat((fx[("var", "$i")]' for i in 1:n)...)) <= NL_TOL
            end
        end
    end
    @testset "forecast without state variables" for model in ("fwd", "static")
        # MATLAB stops on an empty matrix; the forecast is the steady state, its variance that of the variables
        @test NL_INFO[(model * "_fc", "failed")] == "1"
        nl_run(nl_case(model * "_fc")) do context
            @test context isa Dynare.Context
            f = Dynare.forecast_results(context)
            fx = NL_FX[model * "_o1"]
            for i in context.results.model_results[1].stoch_simul.dr.order_var
                v = Dynare.get_endogenous(context.symboltable)[i]
                ys = fx[("mean", "$i")][1]
                half = 1.6448536269514722*sqrt(fx[("var", "$i")][i])   # conf_sig = 0.9
                @test nl_gap(f.Mean[v][end-5:end], fill(ys, 6)) <= NL_TOL
                @test nl_gap(f.HPDinf[v][end-5:end], fill(ys - half, 6)) <= NL_TOL
                @test nl_gap(f.HPDsup[v][end-5:end], fill(ys + half, 6)) <= NL_TOL
            end
        end
    end
    @testset "solve_algo = 12" begin
        # purely forward: MATLAB calls a block to evaluate as one to solve, and stops ("Too many output arguments")
        @test NL_INFO[("fwd_pf_solve12", "failed")] == "1"
        # (the tolerance of the solver at 1e-13: with the default, 1e-5, two algorithms stop at different points)
        case = nl_case("fwd_pf_solve12")
        nl_run(case; commands = replace(case.commands, "solve_algo=12" => "solve_algo=12, tolf=1e-13, tolx=1e-13")) do context
            @test nl_path_gap(context, "fwd_pf_tight") <= NL_TOL
        end
        # static: MATLAB solves block by block, Dynare.jl the whole model: the paths agree to the tolerance of the solver
        # (tolf = 1e-5) only; static_pf_solve12_tight, above, has a smaller one
        nl_run(context -> @test_broken(nl_path_gap(context, "static_pf_solve12") <= NL_TOL), nl_case("static_pf_solve12"))
    end
    @testset "osr: $model" for model in ("fwd", "mixed")
        case = nl_case(model * "_osr")
        fx = NL_FX[case.name]
        nl_run(case) do context
            @test context isa Dynare.Context
            D = Dynare
            params = context.work.params
            indices = D.osr_state(context).parameters
            names = [only(k for (k, s) in context.symboltable if s.symboltype == D.Parameter && s.orderintype == i) for i in indices]
            optimum = [fx[("osr_param", p)][1] for p in names]
            found = params[indices]
            f = D.osr_objective(context, D.StochSimulOptions(order = 1, display = false))
            loss(x) = redirect_stdout(() -> f(x)[1], devnull)
            # the loss is flat at the optimum: the searches end at the same loss, at parameters that differ more
            @test nl_gap(loss(found), fx[("osr_objective", "")][1]) <= NL_TOL
            @test nl_gap(loss(optimum), fx[("osr_objective", "")][1]) <= NL_TOL
            # the other results, at MATLAB's optimum
            params[indices] = optimum
            options = Dict{String, Any}("order" => 1, "irf" => 0, "nograph" => true)
            redirect_stdout(() -> D.stoch_simul!(context, Dict{String, Any}("options" => options)), devnull)
            nl_check(case, context)
        end
    end
    @testset "expectation errors: $model" for model in ("bwd", "static")
        # without leads MATLAB replaces oo_.steady_state with the last period of the simulation; Dynare.jl keeps the steady state
        nl_run(nl_case(model * "_pfwee")) do context
            @test nl_path_gap(context, model * "_pfwee") <= NL_TOL
            for (k, v) in NL_FX[model * "_pf"]
                k[1] == "steady_state" && @test nl_gap(nl_value(context, nl_case(model * "_pf"), k...), v) <= NL_TOL
            end
        end
    end
    @testset "likelihood with the unit root of a forward-looking variable" begin
        # MATLAB counts the root 1 as unstable (qz_criterium = 1 - 1e-6 with lik_init = 1) and has a likelihood. The same choice in
        # Dynare.jl, blanchard_kahn_rcond (src/estimation/newrat.jl), read the wrong columns of the Jacobian without lags (fixed)
        @test NL_INFO[("fwd_unit_est", "failed")] == "0"
        case = nl_case("fwd_unit_est")
        nl_run(case) do context
            @test context isa Dynare.Context &&
                  nl_gap(nl_value(context, case, "loglik", ""), NL_FX[case.name][("loglik", "")]) <= NL_TOL
        end
    end
    @testset "extended_path of a purely backward model" begin
        @test NL_INFO[("bwd_ep", "failed")] == "0"
        nl_run(nl_case("bwd_ep")) do context
            @test context isa ErrorException && occursin("does not support purely backward-looking models yet", context.msg)
        end
    end
end
