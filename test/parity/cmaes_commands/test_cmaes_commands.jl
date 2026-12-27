# Parity test: CMA-ES in the commands, osr with opt_algo = 9 (and osr_params_bounds) and estimation with mode_compute = 9, against
# MATLAB Dynare 7.2 (stock files), with MATLAB's random draws, then with Dynare.jl's own. Fixtures: make_fixtures.m, run by run_matlab.sh;
# what is compared, the tolerances and the differences from MATLAB: README.md. The optimizer alone: ../cmaes.
using Dynare
using Dynare.Printf: @printf
using LinearAlgebra
using Dynare.Random
using Test
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # PP_72, pp_last_error_message
include(joinpath(@__DIR__, "..", "measured_noise.jl"))        # the criterion for ill-conditioned points

const CC_DIR = @__DIR__
const CC_TOL = 1e-9            # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)
# The searches stop when the values of the last generations are within 1e-7 of each other (TolFun, or the deviations below TolX = 1e-7).
# With other draws the value at the end is then MATLAB's within this (the same bound as in ../cmaes)
const CC_OWN_DRAWS = 1e-6

cc_lines(file) = [l for l in eachline(joinpath(CC_DIR, file)) if !startswith(l, "#") && !isempty(strip(l))]
cc_cases(file) = [String.(split(l, '|')) for l in cc_lines(file)]
cc_gap(x::Real, y::Real) = isequal(x, y) || x == y ? 0.0 : (g = abs(x - y)/max(1.0, abs(y)); isnan(g) ? Inf : g)
cc_gap(x, y) = length(x) == length(y) ? maximum(cc_gap(a, b) for (a, b) in zip(x, y); init = 0.0) : Inf
cc_quiet(f) = redirect_stdout(f, devnull)
function cc_printed(f)
    return mktemp() do file, io
        redirect_stdout(f, io)
        flush(io)
        read(file, String)
    end
end
# rows "case,object,name,values"
function cc_table(file)
    d = Dict{NTuple{3, String}, Vector{Float64}}()
    for l in cc_lines(file)
        f = split(l, ',')
        d[Tuple(String.(f[1:3]))] = parse.(Float64, f[4:end])
    end
    return d
end
# rows "case,run,number,values": (case, run) => the values in order
function cc_rows(file)
    d = Dict{Tuple{String, Int}, Vector{Vector{Float64}}}()
    for l in cc_lines(file)
        f = split(l, ',')
        rows = get!(d, (String(f[1]), parse(Int, f[2])), Vector{Float64}[])
        push!(rows, parse.(Float64, f[4:end]))
        @assert parse(Int, f[3]) == length(rows)
    end
    return d
end
cc_info(file) = Dict((String(f[1]), String(f[2])) => String(f[3]) for f in (split(l, ','; limit = 3) for l in cc_lines(file)))
cc_message(e) = e isa ErrorException ? e.msg : sprint(showerror, e)
cc_clean(s) = replace(s, r"[\s,]+" => " ")

# How far MATLAB's own searches move (make_noise.m): (case, object, name) => moves
const CC_NOISE_LINES = [split(l, ',') for l in vcat(cc_lines("osr_noise.csv"), cc_lines("est_noise.csv"))]
const CC_NOISE_STATUS = Dict(String(f[1]) => join(f[3:end], ',') for f in CC_NOISE_LINES if f[2] == "noise_status")
const CC_NOISE = Dict((String(f[1]), String(f[2]), String(f[3])) => parse.(Float64, f[4:end]) for f in CC_NOISE_LINES if !(f[2] in ("noise_status", "base_gap")))
# Ill conditioned, by cause (README.md):
# - several points of the last generations have the same value up to rounding, and the last bits decide their order: one_param (the case
#   osr_one_param of ../cmaes) and the complete searches of estimation, sw_four_all and sw_five_all, where the rounding error of a value
#   of 1000 is 1e-10 and the search stops at differences of 1e-7;
# - the weights of the bounds are proportional to the spread of the values of the first generations, which have points at the lower bound
#   of a standard deviation, with values of 1e4 to 1e5 and rounding errors of 1e-7 to 1e-5: sw_five_all, sw_four_trunc;
# - the piecewise Kalman filter's likelihood itself moves by 1e-7: nkm_iter.
# The test checks that no other case may be listed for its search.
const CC_ILL_CONDITIONED = ("one_param", "sw_four_all", "sw_five_all", "sw_four_trunc", "nkm_iter")

# MATLAB's draws, B*z in the fixtures: the z that gives them with Julia's eigenvectors (../cmaes/README.md)
mutable struct CCReplay
    draws::Vector{Vector{Float64}}
    used::Int
end
CCReplay(draws) = CCReplay(draws, 0)
function Dynare.cmaes_draw!(z::AbstractVector{Float64}, r::CCReplay, B::AbstractMatrix{Float64})
    r.used += 1
    r.used <= length(r.draws) || error("cmaes asks for more draws than MATLAB's")
    return mul!(z, B', r.draws[r.used])
end

# the generations of a search against MATLAB's: the trace for cmaes, and the gaps (sigma; values; mean and variances; weights of the bounds);
# rows: the generations of Julia, as in *_generations.csv
function cc_tracer(matlab, n; rows = Vector{Float64}[])
    gaps = zeros(length(matlab), 4)
    counts = falses(length(matlab))
    function trace(s)
        g = s.countiter
        push!(rows, [s.counteval; s.countevalNaN; s.sigma; s.raw; s.sel; s.best; s.xmean; s.diagC; s.weights])
        g <= length(matlab) || error("cmaes makes more generations than MATLAB's")
        m = matlab[g]
        counts[g] = s.counteval == m[1] && s.countevalNaN == m[2]
        gaps[g, :] .= (cc_gap(s.sigma, m[3]), cc_gap([s.raw, s.sel, s.best], m[4:6]), cc_gap([s.xmean; s.diagC], m[7:6+2n]), cc_gap(s.weights, m[7+2n:6+3n]))
    end
    return trace, gaps, counts
end

# runs a model in a temporary folder, then f(context, statements) there; returns the exception ([] when the preprocessor stops) if it stops
function cc_run(f, name, text, defines = String[]; files = ())
    return mktempdir() do tmp
        for file in files
            cp(file, joinpath(tmp, basename(file)))
        end
        if any(endswith("sw2007_common.inc"), files)
            common = read(joinpath(tmp, "sw2007_common.inc"), String)
            write(joinpath(tmp, "sw2007_model.inc"), split(common, r"^estimated_params;"m)[1])
        end
        write(joinpath(tmp, name * ".mod"), text)
        cd(tmp) do
            context = try
                cc_quiet(() -> dynare(name * ".mod", defines..., "stoponerror"))
            catch e
                e
            end
            return context isa Dynare.Context ? f(context, Dynare.parseJSON(name)["statements"]) : context
        end
    end
end
function cc_model(name, folder)
    file = joinpath(CC_DIR, name * ".mod")
    return read(isfile(file) ? file : joinpath(CC_DIR, "..", folder, name * ".mod"), String) * "\n"
end
cc_osr_run(f, case; edit = identity) = cc_run(f, case[1], edit(cc_model(case[2], "osr") * case[5] * "\n"), split(case[3]))

# the statements of the file again, each osr with a source of draws, draws(run)
function cc_again!(context, statements, draws)
    delete!(context.workspaces, :osr)     # what the commands of the first time left
    run = 0
    searches = NamedTuple[]
    for statement in statements
        if statement["statementName"] == "osr"
            run += 1
            r = Dynare.osr!(context, statement; cmaes_rng = draws(run))
            push!(searches, r.optimization_info)
        else
            Dynare.parse_statements!(context, Any[statement])
        end
    end
    return searches
end

# the state left by the commands, under the names of osr_fixtures.csv
function cc_osr_values(context)
    st = context.symboltable
    r = context.results.model_results[1]
    dr = r.stoch_simul.dr
    endo, exo = String.(Dynare.get_endogenous(st)), String.(Dynare.get_exogenous(st))
    v = Dict{Tuple{String, String}, Float64}()
    for (i, x) in enumerate(endo)
        k = dr.inv_order_var[i]
        v[("dr_ys", x)] = dr.ys[i]
        for (j, s) in enumerate(dr.state_var)
            v[("ghx", "$x:$(endo[s])")] = dr.ghx[k, j]
        end
        for (j, e) in enumerate(exo)
            v[("ghu", "$x:$e")] = dr.ghu[k, j]
        end
    end
    for (i, p) in enumerate(String.(Dynare.get_parameter(st)))
        v[("param", p)] = context.work.params[i]
    end
    m = r.stoch_simul.theoretical_moments
    for (i, x) in enumerate(m.var_list)
        v[("mean", x)] = m.mean[i]
        v[("variance", x)] = m.var[i, i]
    end
    v[("welfare", "unconditional")] = r.planner_objective_value.unconditional
    v[("welfare", "conditional")] = r.planner_objective_value.conditional
    for (p, x) in pairs(r.osr.optim_params)
        v[("optim_param", String(p))] = x
    end
    v[("osr", "objective_function")] = r.osr.objective_function
    v[("osr", "error_indicator")] = r.osr.error_indicator
    info = r.osr.optimization_info
    v[("osr", "iterations")], v[("osr", "funcCount")], v[("osr", "exitflag")] = info.iterations, info.funcCount, info.exitflag
    return v
end

# the objective of the last osr command of a context
function cc_osr_objective(context)
    order = context.results.model_results[1].stoch_simul.options_order
    options = Dynare.stoch_simul_options(context.workspaces[:stoch_simul_state].options; order = order)
    f = Dynare.osr_objective(context, options; order = order)
    return x -> cc_quiet(() -> f(x))
end

# quantiles: the bounds are quantiles of the priors (prior_trunc), computed by another library: equal up to rounding only
function cc_check_options(fx, options, bounds, n; quantiles = false)
    limits = bounds === nothing ? repeat([-Inf Inf], n) : bounds
    @test cc_gap(limits[:, 1], fx("LBounds")) <= (quantiles ? CC_TOL : 0.0) && cc_gap(limits[:, 2], fx("UBounds")) <= (quantiles ? CC_TOL : 0.0)
    @test cc_gap(Dynare.cmaes_initial_sigma(limits), fx("H0")) <= (quantiles ? CC_TOL : 1e-15)
    @test options.tolx == only(fx("TolX")) && options.tolfun == only(fx("TolFun")) && options.maxfunevals == only(fx("MaxFunEvals"))
    @test options.maxiter === nothing || options.maxiter == only(fx("MaxIter"))
end

# a limit in optim stops the search before the end
cc_complete(fixtures, name, message) = !occursin("max", message) && only(fixtures[(name, "run1", "TolFun")]) == 1e-7

@testset verbose = true "cmaes in osr and estimation (MATLAB Dynare 7.2)" begin
    D = Dynare
    @testset "osr" begin
        fixtures = cc_table("osr_fixtures.csv")
        generations = cc_rows("osr_generations.csv")
        draws = cc_rows("osr_draws.csv")
        info = cc_info("osr_info.csv")
        # the pinned preprocessor rejects osr with a planner_objective
        cases = [c for c in cc_cases("cases.txt") if PP_72 || !occursin('7', c[4])]
        last_run(name) = maximum(r for (c, r) in keys(draws) if c == name)
        @test measured_noise_machine(joinpath(CC_DIR, "osr_noise.csv")) == measured_noise_machine(joinpath(CC_DIR, "osr_fixtures.csv")) !== nothing
        @testset "$(case[1])" for case in filter(c -> info[(c[1], "failed")] == "0", cases)
            name = case[1]
            listed = name in CC_ILL_CONDITIONED
            @test CC_NOISE_STATUS[name] == "ok"
            @test listed == haskey(CC_NOISE, (name, "osr", "objective_function"))
            run = last_run(name)
            outcome = cc_osr_run(case) do context, statements
                # with the draws of Dynare.jl, as dynare() runs the file
                own = context.results.model_results[1].osr
                own_x = collect(own.optim_params)
                fx(q) = fixtures[(name, "run$run", q)]
                fval = only(fixtures[(name, "osr", "objective_function")])
                @test all(fx("LBounds") .<= own_x .<= fx("UBounds"))
                complete = cc_complete(fixtures, name, info[(name, "optim_message")]) && own.optimization_info.exitflag == 1
                complete && @test abs(own.objective_function - fval) <= CC_OWN_DRAWS
                # with MATLAB's: every search uses all the draws of MATLAB's and no other
                replays = [CCReplay(draws[(name, r)]) for r in 1:run]
                searches = cc_quiet(() -> cc_again!(context, statements, r -> replays[r]))
                @test [[s.iterations, s.funcCount] for s in searches] == [[length(generations[(name, r)]), generations[(name, r)][end][1] + 1] for r in 1:run]
                @test [r.used for r in replays] == [only(fixtures[(name, "run$r", "draws")]) for r in 1:run]
                values = cc_osr_values(context)
                gaps = Dict{String, Float64}()
                groups = Dict{String, NTuple{3, Vector{Float64}}}()
                for ((c, object, x), y) in fixtures
                    (c != name || startswith(object, "run")) && continue
                    # the pinned preprocessor doesn't add this parameter for osr with optim_weights
                    !PP_72 && x == "optimal_policy_discount_factor" && continue
                    @test haskey(values, (object, x))
                    listed && push!.(get!(() -> (Float64[], Float64[], Float64[]), groups, object),
                                     (get(values, (object, x), NaN), only(y), only(CC_NOISE[(name, object, x)])))
                    gaps[object] = max(get(gaps, object, 0.0), cc_gap(get(values, (object, x), NaN), only(y)))
                end
                o = context.results.model_results[1].osr.optimization_info
                @test [o.iterations, o.funcCount, o.exitflag] == [only(fixtures[(name, "osr", q)]) for q in ("iterations", "funcCount", "exitflag")]
                @test o.message == info[(name, "optim_message")]
                worst = argmax(gaps)
                # the last search again, generation by generation
                state = D.osr_state(context)
                options = D.osr_cmaes_options(state)
                n = length(state.parameters)
                cc_check_options(fx, options, state.bounds, n)
                @test options.verbose == (first(fx("display")) != 0)
                trace, path, counts = cc_tracer(generations[(name, run)], n)
                quiet = D.CmaesOptions(options.maxiter, options.maxfunevals, options.tolfun, options.tolx, false)
                Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
                    D.cmaes(cc_osr_objective(context), fx("x0"), state.bounds, quiet; rng = CCReplay(draws[(name, run)]), trace = trace)
                end
                @printf("  %-19s %3d generations, %4d evaluations, %-14s gaps: parameters %.1e, all %.1e (%s); path: sigma %.0e, values %.0e, mean and variances %.0e, weights %.0e; own draws: %s, %.0e\n",
                        name, o.iterations, o.funcCount, o.message, gaps["optim_param"], gaps[worst], worst, maximum(path[:, 1]), maximum(path[:, 2]),
                        maximum(path[:, 3]), maximum(path[:, 4]), own.optimization_info.message, own.objective_function - fval)
                @test all(counts)
                @test maximum(path) <= CC_TOL
                if listed
                    # entry by entry; an entry that doesn't move keeps the plain rule
                    for (object, g) in groups
                        @test measured_noise_check("$name $object", g...).ok
                    end
                else
                    @test gaps[worst] <= CC_TOL
                end
                return context
            end
            @test outcome isa D.Context
            outcome isa D.Context || println("  $name: ", outcome isa Exception ? first(sprint(showerror, outcome), 400) : pp_last_error_message())
        end
        @testset "Dynare.jl's own draws" begin
            quiet(f) = Base.CoreLogging.with_logger(() -> cc_quiet(f), Base.CoreLogging.NullLogger())
            result(context) = (o = context.results.model_results[1].osr; (collect(o.optim_params), o.objective_function, o.optimization_info.funcCount))
            for name in ("suite_param_bounds", "two_params", "binds", "taylor_no_solution", "planner_costpush")
                k = findfirst(c -> c[1] == name, cases)
                k === nothing && continue     # the pinned preprocessor
                case = cases[k]
                fval = only(fixtures[(name, "osr", "objective_function")])
                gaps = Float64[]
                first_run = cc_osr_run(case) do context, statements
                    r = result(context)
                    for seed in 1:5
                        quiet(() -> cc_again!(context, statements, run -> MersenneTwister(seed)))
                        o = context.results.model_results[1].osr
                        push!(gaps, o.objective_function - fval)
                        @test o.optimization_info.exitflag == 1 || o.optimization_info.message == "tolhistfun"
                    end
                    return r
                end
                @printf("  %-19s 5 seeds: objective - MATLAB's from %.0e to %.0e\n", name, extrema(gaps)...)
                @test all(g -> abs(g) <= CC_OWN_DRAWS, gaps)
                name in ("suite_param_bounds", "two_params") || continue
                # the same file twice: the same result; another seed: another search
                @test cc_osr_run((context, statements) -> result(context), case) == first_run
                seeded = cc_osr_run((context, statements) -> result(context), case; edit = s -> replace(s, r"\bosr\(" => "set_dynare_seed(7);\nosr("))
                @test seeded != first_run && abs(seeded[2] - fval) <= CC_OWN_DRAWS
            end
        end
        @testset "options" begin
            context = cc_osr_run((context, statements) -> context, only(c for c in cases if c[1] == "optim_unknown"))
            command(options...) = D.osr!(context, Dict{String, Any}("options" => Dict{String, Any}("order" => 1, "irf" => 0, "nograph" => true, options...)))
            @test_logs (:warn, "cmaes: Unknown option (NumgradEpsilon)!") match_mode = :any cc_quiet(() -> command())
            @test info[("optim_unknown", "lastwarn")] == "cmaes: Unknown option (NumgradEpsilon)!"
            @test_throws "osr: optim: the value of TolX must be a number" cc_quiet(() -> command("optim_opt" => "''TolX'',''small''"))
            @test_throws "osr: optim: 'CMAESResume' = 1" cc_quiet(() -> command("optim_opt" => "''CMAESResume'',1"))
            # the generations are printed by default, as in MATLAB
            printed(options...) = cc_printed(() -> command("optim_opt" => "''MaxIter'',3", options...))
            @test occursin("#Fevals", printed("silent_optimizer" => false))
            @test !occursin("#Fevals", printed("silent_optimizer" => true))
            @test !occursin("#Fevals", printed("silent_optimizer" => false, "optim_opt" => "''MaxIter'',3,''verbosity'',0"))
        end
        @testset "MATLAB stops: $(case[1])" for case in filter(c -> info[(c[1], "failed")] == "1", cases)
            name = case[1]
            e = cc_osr_run((context, statements) -> context, case)
            println("  ", rpad(name, 22), first(replace(cc_message(e), r"\s+" => " "), 160))
            if name == "start_no_solution"
                # all the points of the first generation have the value 1e8: the search ends there and stoch_simul stops
                @test e isa D.UnstableSystemException
                cc_osr_run(case; edit = s -> replace(s, r"\bosr\([^\n]*" => "")) do context, statements
                    options = Dict{String, Any}("order" => 1, "irf" => 0, "silent_optimizer" => true, "osr.opt_algo" => 9)
                    replay = CCReplay(draws[(name, 1)])
                    @test_throws D.UnstableSystemException cc_quiet(() -> D.osr!(context, Dict{String, Any}("options" => options); cmaes_rng = replay))
                    r = context.results.model_results[1].osr
                    last_g = generations[(name, 1)][end]
                    @test r.error_indicator == 1 && r.objective_function == last_g[6] == 1e8
                    @test r.optimization_info.iterations == length(generations[(name, 1)])
                    @test r.optimization_info.funcCount == last_g[1] + 1
                    @test r.optimization_info.message == "equalfunvals" && r.optimization_info.exitflag == -1
                    @test replay.used == length(replay.draws)
                    return context
                end
            elseif name == "inverted_bounds"
                @test e isa ErrorException && occursin("the lower bound of a parameter is greater than its upper bound", e.msg)
            else
                @test e isa ErrorException && cc_clean(cc_message(e)) == info[(name, "message")]
            end
        end
    end
    @testset "estimation" begin
        fixtures = cc_table("est_fixtures.csv")
        generations = cc_rows("est_generations.csv")
        draws = cc_rows("est_draws.csv")
        info = cc_info("est_info.csv")
        files = [joinpath(CC_DIR, "..", f...) for f in (("sw2007", "sw2007_common.inc"), ("sw2007", "usmodel_data.csv"),
                                                        ("occbin_nkm", "NKM_common.inc"), ("occbin_nkm", "nkm_data.csv"))]
        @testset "$name" for (name, model, options) in cc_cases("est_cases.txt")
            @test info[(name, "failed")] == "0"
            fx(q) = fixtures[(name, "run1", q)]
            mode_fx(q) = fixtures[(name, "mode", q)]
            command = "estimation($options, mh_replic=0, plot_priors=0, nograph);\n"
            outcome = cc_run(name, cc_model(model, "simplex") * command; files = files) do context, statements
                ep = context.work.estimated_parameters
                perm = D.matlab_parameter_order(ep)
                n = length(perm)
                @test join(D.matlab_parameter_name.(D.get_parameter_names(ep))[perm], ' ') == info[(name, "parameters")]
                r = context.results.model_results[1].estimation
                varobs = context.work.observed_variables
                u = D.Undated(typemin(Int))
                nobs = parse(Int, match(r"nobs=(\d+)", options)[1])
                Y = D.get_transposed_data!(context, String(match(r"datafile='([^']*)'", options)[1]), D.EstimationOptions().data, varobs, u, u, nobs)
                bounds = hcat(D.mode_search_bounds(context)...)[perm, :]
                fval = only(mode_fx("fval"))
                laplace = only(mode_fx("laplace"))
                # with the draws of Dynare.jl, as dynare() runs the file
                minus_log_posterior = D.bounded_minus_log_posterior(context, Y, varobs, D.mode_search_steady_state_start(context))
                @test all(bounds[:, 1] .<= r.posterior_mode[perm] .<= bounds[:, 2])
                own_gap = minus_log_posterior(r.posterior_mode) - fval
                complete = cc_complete(fixtures, name, info[(name, "optim_message")])
                complete && @test abs(own_gap) <= CC_OWN_DRAWS
                if name == "sw_four_all"
                    # other seeds
                    own = copy(r.posterior_mode)
                    gaps = Float64[]
                    for seed in 1:5
                        cc_quiet(() -> D.estimation!(context, only(filter(s -> s["statementName"] == "estimation", statements)); cmaes_rng = MersenneTwister(seed)))
                        push!(gaps, minus_log_posterior(r.posterior_mode) - fval)
                        @test r.posterior_mode != own
                    end
                    @printf("  %-14s 5 seeds: minus log posterior - MATLAB's from %.0e to %.0e\n", name, extrema(gaps)...)
                    @test all(g -> abs(g) <= CC_OWN_DRAWS, gaps)
                elseif name == "sw_four_iter"
                    # the same file twice: the same mode
                    own = copy(r.posterior_mode)
                    again = cc_quiet(() -> dynare(name * ".mod", "stoponerror"))
                    @test again.results.model_results[1].estimation.posterior_mode == own
                end
                # the command with MATLAB's draws
                estimation = only(filter(s -> s["statementName"] == "estimation", statements))
                replay = CCReplay(draws[(name, 1)])
                printed = cc_printed(() -> D.estimation!(context, estimation; cmaes_rng = replay))
                @test replay.used == length(replay.draws) == only(fx("draws"))
                line = only(filter(startswith("cmaes: "), split(printed, '\n')))
                m = match(r"^cmaes: (.*) \((\d+) iterations, (\d+) evaluations; minus log posterior (.*)\)$", line)
                @test m[1] == info[(name, "optim_message")]
                counts = [parse(Int, m[2]), parse(Int, m[3])]
                @test counts == [only(fixtures[(name, "info", q)]) for q in ("iterations", "funcCount")]
                gap_mode = cc_gap(r.posterior_mode[perm], mode_fx("x"))
                gap_value = cc_gap(parse(Float64, m[4]), fval)
                # what follows the search, with the tolerances of ../hessian and ../simplex: the Hessian at the mode, then the standard
                # deviations and the Laplace approximation where it is positive definite
                Hm = reshape(mode_fx("hh"), n, n)
                H = D.dynare_hessian(minus_log_posterior, copy(r.posterior_mode))[perm, perm]
                @test isfinite.(H) == isfinite.(Hm) && isnan.(H) == isnan.(Hm)
                scale = [isfinite(h) ? sqrt(abs(h)) : 1.0 for h in diag(Hm)]
                gap_hessian = maximum(isfinite(H[i]) && isfinite(Hm[i]) ? abs(H[i] - Hm[i])/(scale*scale')[i] : 0.0 for i in CartesianIndices(H))
                own_laplace = r.marginal_density["LaplaceApproximation"]
                # the search again, generation by generation
                optim = match(r"optim=\((.*)\)", options)
                search_options = D.estimation_cmaes_options(optim === nothing ? "" : replace(optim[1], "'" => "''"))
                cc_check_options(fx, search_options, bounds, n; quantiles = occursin("prior_trunc", options))
                rows = Vector{Float64}[]
                trace, path, same = cc_tracer(generations[(name, 1)], n; rows = rows)
                f = D.newrat_objective(context, Y, varobs)
                iperm = invperm(perm)
                failures = 0
                D.cmaes(fx("x0"), bounds, search_options; rng = CCReplay(draws[(name, 1)]), trace = trace) do x
                    out = f(x[iperm])
                    failures += out[2] != 0
                    return out
                end
                @printf("  %-14s %3d generations, %4d evaluations (%d without solution), %-12s gaps: mode %.1e, value %.1e, Hessian %.1e; Laplace %.6f (MATLAB %.6f); path: sigma %.0e, values %.0e, mean and variances %.0e, weights %.0e; own draws: %.0e\n",
                        name, counts..., failures, m[1], gap_mode, gap_value, gap_hessian, own_laplace, laplace, maximum(path[:, 1]), maximum(path[:, 2]),
                        maximum(path[:, 3]), maximum(path[:, 4]), own_gap)
                @test all(same)
                @test CC_NOISE_STATUS[name] == "ok"
                listed = name in CC_ILL_CONDITIONED
                move(object, x) = CC_NOISE[(name, object, x)]
                matlab = generations[(name, 1)]
                finite = findall(isfinite, vec(Hm))
                # entry by entry; an entry that doesn't move keeps the plain rule
                io = IOBuffer()
                checks = [measured_noise_check("$name generations", reduce(vcat, rows), reduce(vcat, matlab),
                                               reduce(vcat, [move("run1", "g$g") for g in eachindex(matlab)]); io = io),
                          measured_noise_check("$name mode", r.posterior_mode[perm], mode_fx("x"), move("mode", "x"); io = io),
                          measured_noise_check("$name value", parse(Float64, m[4]), fval, only(move("mode", "fval")); io = io)]
                @test listed == any(c -> c.listable, checks)
                # the Hessian after every search, by its cause (second differences of a value of about 1000 over the square of the
                # step): the criterion entry by entry, with the plain tolerance of ../hessian where MATLAB's own doesn't move
                hessian_check = measured_noise_check("$name Hessian", vec(H)[finite], vec(Hm)[finite], move("mode", "hh")[finite];
                                                     plain = vec(1e-6 .* scale*scale')[finite], io = io)
                print(String(take!(io)))
                @test hessian_check.ok
                if listed
                    @test all(c -> c.ok, checks)
                else
                    @test maximum(path) <= CC_TOL
                    @test gap_mode <= CC_TOL
                    @test gap_value <= CC_TOL
                end
                @test isnan(own_laplace) == isnan(laplace)
                if !isnan(laplace)
                    std = sqrt.(diag(reshape(mode_fx("Variance"), n, n)))
                    @test maximum(abs.(r.posterior_mode_std[perm] .- std) ./ std) <= 1e-5
                    @test abs(own_laplace - laplace) <= 1e-4
                end
                return context
            end
            @test outcome isa D.Context
            outcome isa D.Context || println("  $name: ", outcome isa Exception ? first(sprint(showerror, outcome), 400) : pp_last_error_message())
        end
    end
end
