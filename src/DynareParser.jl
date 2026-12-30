using CSV
using DataFrames
using ExtendedDates
using FastLapackInterface
using JSON
using Plots
using StatsFuns
using AxisArrayTables

@noinline function parseJSON(modfilename::String)
    # strict parse, then the repairs of the preprocessor's invalid JSON (src/preprocessor_json.jl)
    modeljson = read_preprocessor_json(modfilename * "/model/json/modfile.json")
    return modeljson
end

function get_symbol_table(modeljson::Dict{String,Any})
    symboltable = Dict{String,DynareSymbol}()

    endo_nbr = set_symbol_table!(symboltable, modeljson["endogenous"], Endogenous)
    exo_nbr = set_symbol_table!(symboltable, modeljson["exogenous"], Exogenous)
    exo_det_nbr = set_symbol_table!(
        symboltable,
        modeljson["exogenous_deterministic"],
        ExogenousDeterministic,
    )
    param_nbr = set_symbol_table!(symboltable, modeljson["parameters"], Parameter)
    orig_endo_nbr = modeljson["orig_endo_nbr"]::Int
    aux_vars = modeljson["aux_vars"]
    return (symboltable, endo_nbr, exo_nbr, exo_det_nbr, param_nbr, orig_endo_nbr, aux_vars)
end

function get_model(
    modfilename::String,
    modfileinfo::ModFileInfo,
    dynare_model_info::Dict{String,Any},
    commandlineoptions::CommandLineOptions,
    endo_nbr::Int,
    exo_nbr::Int,
    exo_det_nbr::Int,
    param_nbr::Int,
    orig_endo_nbr::Int,
    aux_vars::Vector{Any},
    dynamic_g1_sparse_rowval::Vector{Int},
    dynamic_g1_sparse_colval::Vector{Int},
    dynamic_g1_sparse_colptr::Vector{Int},
    dynamic_g2_sparse_indices::Vector{Vector{Int}},
    static_g1_sparse_rowval::Vector{Int},
    static_g1_sparse_colptr::Vector{Int},
    dynamic_tmp_nbr::Vector{Int},
    static_tmp_nbr::Vector{Int}
)
    model_info = get_model_info(dynare_model_info)
    NNZDerivatives = Vector{Int}(undef, length(model_info.NNZDerivatives))
    for (i, n) in enumerate(model_info.NNZDerivatives)
        NNZDerivatives[i] = n::Int
    end
    nlags = model_info.maximum_endo_lag + model_info.maximum_endo_lead + 1
    lead_lag_incidence = Vector{Vector{Int}}(undef, 0)
    for (i, vv) in enumerate(model_info.lead_lag_incidence)
        v = zeros(Int, nlags)
        for j = 1:nlags
            v[j] = vv[j]::Int
        end
        push!(lead_lag_incidence, v)
    end
    model = Model(
        modfilename,
        modfileinfo,
        endo_nbr,
        lead_lag_incidence,
        exo_nbr,
        Int(0),
        exo_det_nbr,
        param_nbr,
        orig_endo_nbr,
        aux_vars,
        model_info.maximum_endo_lag,
        model_info.maximum_endo_lead,
        model_info.maximum_exo_lag,
        model_info.maximum_exo_lead,
        model_info.maximum_exo_det_lag,
        model_info.maximum_exo_det_lead,
        model_info.maximum_lag,
        model_info.maximum_lead,
        model_info.orig_maximum_endo_lag,
        model_info.orig_maximum_endo_lead,
        model_info.orig_maximum_exo_lag,
        model_info.orig_maximum_exo_lead,
        model_info.orig_maximum_exo_det_lag,
        model_info.orig_maximum_exo_det_lead,
        model_info.orig_maximum_lag,
        model_info.orig_maximum_lead,
        NNZDerivatives,
        commandlineoptions.compilemodule,
        dynamic_g1_sparse_rowval,
        dynamic_g1_sparse_colval,
        dynamic_g1_sparse_colptr,
        dynamic_g2_sparse_indices,
        static_g1_sparse_rowval,
        static_g1_sparse_colptr,
        dynamic_tmp_nbr,
        static_tmp_nbr
    )
    return model
end

function get_varobs(modeljson::Dict{String,Any})
    varobs = Vector{String}()
    if haskey(modeljson, "varobs")
        varobs = vcat(varobs, Vector{String}(modeljson["varobs"]))
    end
    if haskey(modeljson, "varexobs")
        varobs = vcat(varobs, Vector{String}(modeljson["varexobs"]))
    end
    if haskey(modeljson, "varexdetobs")
        varobs = vcat(varobs, Vector{String}(modeljson["varexdetobs"]))
    end
    return varobs
end

function isfile_recent(filename, modfilename)
    pathname = joinpath(modfilename, "model/julia", filename)
    return isfile(pathname)
end 

function check_function_files!(modfileinfo::ModFileInfo, modfilename::String)
    dirname = modfilename * "/model/julia/"
    modfileinfo.has_dynamic_file = isfile_recent("SparseDynamicResid!.jl", modfilename)
    modfileinfo.has_static_file = isfile_recent("SparseStaticResid!.jl", modfilename)
    modfileinfo.has_steadystate_file = isfile_recent("SteadyState2.jl", modfilename)
    modfileinfo.has_auxiliary_variables = isfile_recent("DynamicSetAuxiliarySeries.jl", modfilename)
    if modfileinfo.has_auxiliary_variables && !isfile(dirname * "SetAuxiliaryVariables.jl")
        error(dirname * "SetAuxiliaryVariables.jl is missing")
    end
end

function make_containers(
    modelfileinfo::ModFileInfo,
    modfilename::String,
    endo_nbr::Int,
    exo_nbr::Int,
    exo_det_nbr::Int,
    param_nbr::Int,
    model::Model,
    symboltable::SymbolTable,
    varobs::Vector{String},
    commandlineoption,
)
    work = Work(model, varobs)
    modelresults = ModelResults(
        Dict{Symbol, AxisArrayTable}(),
        Trends(endo_nbr, exo_nbr, exo_det_nbr),
        Vector{Bool}(undef, endo_nbr),
        EstimationResults(),
        AxisArrayTable(Matrix{Float64}(undef, 0, 0), [], Symbol[]),
        [AxisArrayTable(Matrix{Float64}(undef, 0, 0), [], Symbol[])],
        AxisArrayTable(Matrix{Float64}(undef, 0, 0), [], Symbol[]),
        LinearRationalExpectationsResults(endo_nbr, exo_nbr, model.n_states),
        Vector{Simulation}(undef, 0),
        AxisArrayTable(Matrix{Float64}(undef, 0, 0), [], Symbol[]),
        Vector{Matrix{Float64}}(undef, 0),
        SparsegridsResults(),
        OccbinResults()
    )
    results = Results([modelresults])
    return Context(symboltable, [model], modelfileinfo, results, Dict(), work, Dict())
end

function make_context(modeljson, modfilename, commandlineoptions)
    @debug "$(now()): get symbol_table"
    (symboltable, endo_nbr, exo_nbr, exo_det_nbr, param_nbr, orig_endo_nbr, aux_vars) =
        get_symbol_table(modeljson)
    @debug "$(now()): get Modelfile"
    modfileinfo = ModFileInfo(modfilename)
    check_function_files!(modfileinfo, modfilename)
    modfileinfo.has_steadystate_file = modeljson["steady_state_model"]
    # a model with fewer equations than variables (src/discretionary_policy.jl)
    discretion = any(s -> s["statementName"] == "discretionary_policy", get(modeljson, "statements", []))
    @debug "$(now()): get model"
    dynamic_g2_sparse_indices = Vector{Vector{Int}}(get(modeljson,
                                                        "dynamic_g2_sparse_indices",
                                                        [])
                                                    )
    model = get_model(
        modfilename,
        modfileinfo,
        modeljson["model_info"],
        commandlineoptions,
        endo_nbr,
        exo_nbr,
        exo_det_nbr,
        param_nbr,
        orig_endo_nbr,
        aux_vars,
        Vector{Int}(modeljson["dynamic_g1_sparse_rowval"]),
        Vector{Int}(modeljson["dynamic_g1_sparse_colval"]),
        Vector{Int}(modeljson["dynamic_g1_sparse_colptr"]),
        dynamic_g2_sparse_indices,
        Vector{Int}(modeljson["static_g1_sparse_rowval"]),
        Vector{Int}(modeljson["static_g1_sparse_colptr"]),
        Vector{Int}(modeljson["dynamic_tmp_nbr"]),
        Vector{Int}(modeljson["static_tmp_nbr"])
    )
    varobs = get_varobs(modeljson)
    @debug "$(now()): make_container"
    global context = make_containers(
        modfileinfo,
        modfilename,
        endo_nbr,
        exo_nbr,
        exo_det_nbr,
        param_nbr,
        model,
        symboltable,
        varobs,
        commandlineoptions,
    )
    get_mcps!(context.models[1].mcps, modeljson["model"])
    discretion && (context.workspaces[:discretionary_policy] = DiscretionaryPolicyState(eq_nbr = length(modeljson["model"])))
    return context
end

function parser(modfilename::String, commandlineoptions::CommandLineOptions)
    @debug "$(now()): Start $(nameof(var"#self#"))"

    modeljson = parseJSON(modfilename)
    # nodisplay of an earlier model's estimation command holds for that run only
    GRAPH_DISPLAY[] = true
    context = make_context(modeljson, modfilename, commandlineoptions)
    context.work.analytical_steadystate_variables = DFunctions.load_model_functions(modfilename)
    # which generated functions are this model's (see ensure_model_functions!)
    context.workspaces[:model_functions] = DFunctions.ModelFunctionsKey(DFunctions.loaded_path[],
                                                                        DFunctions.loaded_fingerprint[])
    # every run starts from the default seed, before the statements of the .mod file, as MATLAB's
    # global_initialization.m (Dynare 7.2, line 143: set_dynare_seed_local_options([], false,
    # 'default')), so two runs of the same .mod file give the same draws. Functions called later on
    # the context don't reseed; set_dynare_seed('clock') in the .mod file gives other draws.
    set_dynare_seed_args!(context, "default")
    if haskey(modeljson, "statements")
        if commandlineoptions.stoponerror
            parse_statements!(context, modeljson["statements"])
        else    
            try
                parse_statements!(context, modeljson["statements"])
            catch e
                println(e)
            end
        end 
    end
    @info "$(now()): End $(nameof(var"#self#"))"
    return context
end

function parse_statements!(context::Context, statements::Vector{Any})
    @info "$(now()): Start $(nameof(var"#self#"))"
    modfileinfo = context.modfileinfo
    # MATLAB's driver sets options_.ramsey_policy before the first command (the instruments and the planner's discount
    # factor only at the statement): a steady command before ramsey_policy is about the planner's problem
    any(s -> s["statementName"] in ("ramsey_model", "ramsey_policy"), statements) && (modfileinfo.has_ramsey_model = true)
    # estimated_params without priors is accepted only with these commands (src/mom/irf_objective.jl)
    context.workspaces[:has_method_of_moments] = any(s -> s["statementName"] in ("method_of_moments", "identification", "sensitivity"), statements)
    for field in statements
        statementname = field["statementName"]
        is_discretionary_policy(context) && statementname in NOT_WITH_DISCRETIONARY_POLICY &&
            error_with_discretionary_policy(statementname)
        if statementname in ("bvar_density", "bvar_forecast", "bvar_irf")
            # with all the statements: the options of the commands before are in force, as in MATLAB (src/bvar.jl)
            bvar_command!(context, field, statements)
        elseif statementname == "calib_smoother"
            calib_smoother!(context, field)
            modfileinfo.has_calib_smoother = true
        elseif statementname == "check"
            dynare_check!(context, field)
            modfileinfo.has_check = true
        elseif statementname == "conditional_forecast"
            conditional_forecast!(context, field)
        elseif statementname == "conditional_forecast_paths"
            conditional_forecast_paths!(context, field)
        elseif statementname == "deterministic_trends"
            deterministic_trends!(context, field)
            modfileinfo.has_trends = true
        elseif statementname == "discretionary_policy"
            discretionary_policy!(context, field)
            modfileinfo.has_stoch_simul = true
        elseif statementname == "dsample"
            dsample!(context, field)
        elseif statementname == "estimation_data"
            # the command data(file = ...) (src/estimation/data.jl)
            data_command!(context, field)
        elseif statementname == "dynasave"
            dynasave!(context, field)
        elseif statementname == "dynatype"
            dynatype!(context, field)
        elseif statementname == "rplot"
            rplot!(context, field)
        elseif statementname == "endval" && haskey(field, "learnt_in")
            learnt_endval!(context, field)
        elseif statementname == "endval"
            @debug "$(now()): start endval"
            endval!(context, field)
            modfileinfo.has_endval = true
            modfileinfo.endval_is_reset = true
            @debug "$(now()): end endval"
        elseif statementname == "estimated_params"
            parse_estimated_parameters!(context, field)
        elseif statementname == "estimated_params_bounds"
            estimated_params_bounds!(context, field)
        elseif statementname == "estimated_params_init"
            parse_estimated_parameter_init!(context, field)
        elseif statementname == "estimated_params_remove"
            estimated_params_remove!(context, field)
        elseif statementname == "estimation"
            check_estimation_priors(context)
            no_endogenous_prior_restrictions(context, "estimation")
            estimation!(context, field)
            # sensitivity depends on it (src/gsa/sensitivity.jl)
            context.workspaces[:estimation_command] = Dict{String, Any}(get(field, "options", Dict{String, Any}()))
        elseif statementname == "evaluate_planner_objective"
            evaluate_planner_objective!(context, field)
        elseif statementname == "extended_path"
            extended_path!(context, field)
        elseif statementname == "forecast"
            forecast!(context, field)
        elseif statementname == "filter_initial_state"
            filter_initial_state!(context, field)
        elseif statementname == "heteroskedastic_shocks"
            heteroskedastic_shocks!(context, field)
        elseif statementname == "histval"
            histval!(context, field)
            modfileinfo.has_histval = true
        elseif statementname == "histval_file"
            histval_file!(context, field)
            modfileinfo.has_histval = true
        elseif statementname == "homotopy"
            homotopy_setup!(context, field)
        elseif statementname == "identification"
            identification!(context, field)
        elseif statementname == "init2shocks"
            init2shocks!(context, field)
        elseif statementname == "initial_condition_decomposition"
            initial_condition_decomposition!(context, field)
        elseif statementname == "initval"
            @debug "$(now()): start initval"
            initval!(context, field)
            modfileinfo.has_initval = true
            modfileinfo.initval_is_reset = true
            @debug "$(now()): end initval"
        elseif statementname == "initval_file"
            @debug "$(now()): start initval_file"
            initval_file!(context, field)
            modfileinfo.has_initval_file = true
            @debug "$(now()): end initval"
        elseif statementname == "irf_calibration"
            irf_calibration!(context, field)
        elseif statementname == "moment_calibration"
            moment_calibration!(context, field)
        elseif statementname == "matched_irfs"
            matched_irfs!(context, field)
        elseif statementname == "matched_irfs_weights"
            matched_irfs_weights!(context, field)
        elseif statementname == "matched_moments"
            matched_moments!(context, field)
        elseif statementname == "method_of_moments"
            method_of_moments!(context, field, statements)
        elseif statementname == "model_comparison"
            model_comparison!(context, field)
        elseif statementname == "mshocks"
            mshocks!(context, field)
            modfileinfo.has_shocks = true
        elseif statementname == "model_diagnostics"
            model_diagnostics!(context, field)
        elseif statementname == "model_info"
            model_info!(context, field)
        elseif statementname == "load_params_and_steady_state"
            load_params_and_steady_state(context, field)
        elseif statementname in LATEX_MODEL_STATEMENTS
            # the preprocessor writes these files (write_latex_model_files, DynarePreprocessor.jl)
            nothing
        elseif statementname == "native"
            if startswith(lstrip(field["string"]), "set_dynare_seed")
                # the preprocessor passes set_dynare_seed(...) through as a native statement
                set_dynare_seed!(context, field["string"])
            elseif startswith(lstrip(field["string"]), "options_.riccati_tol")
                # MATLAB's `options_.riccati_tol = <value>;` (the switch to the steady-state
                # Kalman filter), passed through as a native statement
                set_riccati_tol!(context, field["string"])
            elseif is_matlab_command_line(field["string"])
                # MATLAB commands (dynare_version, set_param_value, ...) and options_.rplottype
                # (src/small_commands.jl)
                matlab_command_line!(context, field["string"])
            elseif startswith(lstrip(field["string"]), "options_.noprint")
                # MATLAB's `options_.noprint = <value>;` (src/small_commands.jl)
                set_noprint!(context, field["string"])
            elseif occursin(SOLVER_OPTION_LINE, field["string"])
                # MATLAB's `options_.stack_solve_algo = <value>;` and `options_.solve_algo = <value>;`
                # (src/perfectforesight/lmmcp.jl)
                set_solver_option!(context, field["string"])
            elseif is_latex_native_statement(field["string"])
                # write_latex_definitions, write_latex_parameter_table, write_latex_prior_table and
                # collect_latex_files (src/latex_write.jl)
                latex_native_statement!(context, field["string"])
            elseif is_graph_native_statement(field["string"])
                # trace_plot, mh_autocorrelation_function, generate_trace_plots and their options
                # (src/estimation/posterior_graphs.jl)
                graph_native_statement!(context, field["string"])
            elseif startswith(lstrip(field["string"]), "options_.occbin.smoother.plot")
                # MATLAB's switch of the OccBin smoother's plots (src/occbin/smoother_plots.jl)
                set_occbin_smoother_plot!(context, field["string"])
            elseif startswith(lstrip(field["string"]), "options_.occbin.likelihood.trap")
                # Dynare.jl's switch of the rejection of implausible OccBin PKF likelihoods
                # (set_occbin_likelihood_trap!), passed through as a native statement
                set_occbin_likelihood_trap!(context, field["string"])
            elseif is_shock_paths_native_statement(field["string"])
                # the block shock_paths and the command database, unknown to the pinned preprocessor: an error
                # (src/perfectforesight/shock_paths.jl)
                shock_paths_native_statement(field["string"])
            elseif is_bvar_option_line(field, statements)
                # MATLAB's `options_.irf = <value>;`, ... before BVAR commands: read by the next one (src/bvar.jl)
                nothing
            else
                try
                    dynare_parse_eval(field["string"], context)
                catch e
                    # the line is evaluated as Julia code: it is either not Julia (inline MATLAB)
                    # or Julia that fails; the cause is kept in the message
                    error("""Unrecognized statement $(statementname) $(field["string"])""" *
                          "\n  (evaluated as Julia code, it raised: " * first(sprint(showerror, e), 600) * ")")
                end
            end
        elseif statementname == "observation_trends"
            observation_trends!(context, field)
        elseif statementname == "optim_weights"
            optim_weights!(context, field)
        elseif statementname == "osr"
            osr!(context, field)
            modfileinfo.has_stoch_simul = true
        elseif statementname == "osr_params"
            osr_params!(context, field)
        elseif statementname == "osr_params_bounds"
            osr_params_bounds!(context, field)
        elseif statementname == "param_init"
            # implicit parameter initialization in the *.mod file
            param_init!(context, field)
        elseif statementname == "perfect_foresight_setup"
            @debug "$(now()): start perfect_foresight_setup"
            perfect_foresight_setup!(context, field)
            modfileinfo.has_perfect_foresight_setup = true
            @debug "$(now()): end perfect_foresight_setup"
        elseif statementname == "perfect_foresight_solver"
            @debug "$(now()): start perfect_foresight_solver"
            perfect_foresight_solver!(context, field)
            modfileinfo.has_perfect_foresight_solver = true
            @debug "$(now()): end perfect_foresight_solver"
        elseif statementname == "perfect_foresight_controlled_paths"
            controlled_paths!(context, field)
        elseif statementname == "perfect_foresight_with_expectation_errors_setup"
            perfect_foresight_with_expectation_errors_setup!(context, field)
        elseif statementname == "perfect_foresight_with_expectation_errors_solver"
            perfect_foresight_with_expectation_errors_solver!(context, field)
        elseif statementname == "plot_conditional_forecast"
            plot_conditional_forecast!(context, field)
        elseif statementname == "plot_shock_decomposition"
            plot_shock_decomposition!(context, field)
        elseif statementname == "planner_objective"
            planner_objective!(context, field)
            modfileinfo.has_planner_objective = true
        elseif statementname == "realtime_shock_decomposition"
            realtime_shock_decomposition!(context, field)
        elseif statementname == "resid"
            resid!(context, field)
        elseif statementname == "ramsey_model"
            ramsey_model!(context, field)
        elseif statementname == "ramsey_policy"
            ramsey_policy!(context, field)
            modfileinfo.has_stoch_simul = true
        elseif statementname == "save_params_and_steady_state"
            save_params_and_steady_state(context, field)
        elseif statementname == "occbin_constraints"
            occbin_constraints!(context, field)
        elseif statementname == "occbin_setup"
            occbin_setup!(context, field)
        elseif statementname == "occbin_graph"
            occbin_graph!(context, field)
        elseif statementname == "sensitivity"
            sensitivity!(context, field)
        elseif statementname == "smoother_2_histval"
            smoother2histval!(context, field)
        elseif statementname == "occbin_write_regimes_xls"
            occbin_write_regimes!(context, field)
        elseif statementname == "occbin_solver"
            occbin_solver!(context, field)
        elseif statementname == "shock_decomposition"
            shock_decomposition!(context, field)
        elseif statementname == "shock_groups"
            shock_groups!(context, field)
        elseif statementname == "shock_paths"
            shock_paths!(context, field)
        elseif statementname == "shocks" && get(field, "surprise", false)
            surprise_shocks!(context, field)
        elseif statementname == "shocks"
            shocks!(context, field)
            modfileinfo.has_shocks = true
        elseif statementname == "simul"
            simul!(context, field)
            modfileinfo.has_perfect_foresight_setup = true
            modfileinfo.has_perfect_foresight_solver = true
        elseif statementname == "squeeze_shock_decomposition"
            squeeze_shock_decomposition!(context, field)
        elseif statementname == "steady"
            @debug "$(now()): start steady"
            steady_!(context, field)
            @debug "$(now()): end steady"
        elseif statementname == "stoch_simul"
            @debug "$(now()): start stoch_simul"
            stoch_simul!(context, field)
            modfileinfo.has_stoch_simul = true
            @debug "$(now()): end stoch_simul"
        elseif statementname == "verbatim"
            Nothing
        else
            error("""Unrecognized statement $(statementname)""")
        end
        # MATLAB's oo_.endo_simul and oo_.exo_simul after this statement (src/small_commands.jl)
        record_oo_simul!(context, statementname)
    end
    last_steps(context)
    @info "$(now()): End $(nameof(var"#self#"))"
end

function dynare_parse_eval(
    s::String,
    context::Context;
    xs = SymbolType[],
    xw = Vector{Float64}[],
)
    e = Meta.parse(s)
    e = dynare_eval(e, context, xs, xw)
    try
        return (eval(e))
    catch
        rethrow()
    end
end

function dynare_eval(expr::Expr, context::Context, xs, xw)
    for (i, a) in enumerate(expr.args)
        expr.args[i] = dynare_eval(a, context, xs, xw)
    end
    return expr
end

function dynare_eval(s::Symbol, context::Context, xs, xw)::Union{Symbol,Float64}
    symboltable = context.symboltable
    work = context.work
    params = work.params
    ss = string(s)
    let v::Union{Symbol,Float64}
        try
            st = symboltable[ss]
            k = st.orderintype
            if st.symboltype == Parameter
                v = params[k]
            else
                for (xss, xww) in zip(xs, xw)
                    if st.symboltype == xss
                        v = xww[k]
                    end
                end
            end
        catch
            v = s
        end
        return v
    end 
end

function dynare_eval(x::Real, context::Context, xs, xw)
    return x
end

function dynare_eval(s::String, context::Context, xs, xw)
    return s
end

function dynare_eval(q::QuoteNode, context::Context, xs, xw)
    return q
end

function set_symbol_table!(
    table::Dict{String,DynareSymbol},
    modelfile::Vector{Any},
    symboltype::SymbolType,
)::Int
    count = 0
    for entry in modelfile
        count += 1
        symbol = DynareSymbol(
            entry["longName"]::String,
            entry["texName"]::String,
            symboltype,
            count,
        )
        table[entry["name"]::String] = symbol

    end
    return count
end

function get_lead_lag_incidence(ll::Vector{Any})
    n = length(ll)
    m = length(ll[1])
    llm = zeros(Int, m, n)
    k = 1
    for v::Vector{Int} in ll
        copyto!(llm, k, v, 1, m)
        k += m
    end
    return llm
end

get_model_info(field::Dict{String,Any}) = ModelInfo(
    field["lead_lag_incidence"]::Vector{Any},
    field["nstatic"]::Int,
    field["nfwrd"]::Int,
    field["npred"]::Int,
    field["nboth"]::Int,
    field["nsfwrd"]::Int,
    field["nspred"]::Int,
    field["ndynamic"]::Int,
    field["maximum_endo_lag"]::Int,
    field["maximum_endo_lead"]::Int,
    field["maximum_exo_lag"]::Int,
    field["maximum_exo_lead"]::Int,
    field["maximum_exo_det_lag"]::Int,
    field["maximum_exo_det_lead"]::Int,
    field["maximum_lag"]::Int,
    field["maximum_lead"]::Int,
    field["orig_maximum_endo_lag"]::Int,
    field["orig_maximum_endo_lead"]::Int,
    field["orig_maximum_exo_lag"]::Int,
    field["orig_maximum_exo_lead"]::Int,
    field["orig_maximum_exo_det_lag"]::Int,
    field["orig_maximum_exo_det_lead"]::Int,
    max(
        field["orig_maximum_lag"]::Int,
        field["orig_maximum_lag_with_diffs_expanded"]::Int,
    ),
    field["orig_maximum_lead"]::Int,
    # not written by the preprocessor of Dynare 7.2 (DYNARE_PREPROCESSOR); stored, never read
    get(field, "NNZDerivatives", Any[])::Vector{Any},
)

function verbatim(field::Dict{String,Any})
    #    println("VERBATIM: $field")
end

function get_smoothed_values(variable_name::String; context::Context = context)
    k = context.symboltable[variable_name].orderintype
    return context.results.model_results[1].smoother["alphah"][k, :]
end

function display_graphs(filepath::String)
    graphs = joinpath(filepath, "graphs")
    if Sys.islinux()
        if ENV["DESKTOP_SESSION"] == "gnome"
            run(`/usr/bin/eog $graphs`, wait = false)
        elseif ENV["DESKTOP_SESSION"] == "kde"
            run(`/usr/bin/Gwenview $graphs`, wait = false)
        end
    elseif Sys.iswindows()
        for (i, f) in enumerate(readdir(graphs))
            i > 30 && break
            filename = joinpath(graphs, f)
            run(`cmd /k start $filename`, wait = false)
        end
    elseif Sys.isapple()
        for (i, f) in enumerate(readdir(graphs))
            i > 30 && break
            filename = joinpath(graphs, f)
            run(`open $filename`, wait = false)
        end
    end
end

struct SavedContext
    symboltable::SymbolTable
    models::Vector{Model}
    modfileinfo::ModFileInfo
    results::Results
    work::Work
    workspaces::Dict
end

function save_context(context::Context, filepath::String)
    filename = split(filepath, "/")[end]
    outputpath = mkpath(joinpath(filepath, "output"))
    serialize(joinpath(outputpath, "$(filename).jls"), context)
    return nothing
end

function last_steps(context::Context)
    filepath = context.modfileinfo.modfilepath
    # display graphs
    if isinteractive() &&
       (get(ENV, "TERM_PROGRAM", "") != "vscode") &&
       ("graphs" in readdir(filepath))
        display_graphs(filepath)
    end
    # save context
    save_context(context, filepath)
    return context
end

function mcp_parse(s)
    for op in ["<=", ">=","<", ">"]
        k = split(s, op)
        length(k) == 2 && return (strip(k[1]), op, strip(k[2]))
    end
end


function get_mcps!(mcps::Vector{Tuple{Int,Int,String,String}},
                   model::Vector{Any})
    for (i, eq) in enumerate(model)
        tags = get(eq, "tags", "")
        # the 7.x preprocessor also writes the obsolete `mcp` tag as a complementarity_condition:
        # read the tag only when there is none
        cc = get(eq, "complementarity_condition", nothing)
        if !isempty(tags) && !(cc isa AbstractDict)
            tag = get(eq["tags"], "mcp", "")
            if !isempty(tag)
                p1, p2, p3 = mcp_parse(tag)
                iv = context.symboltable[p1].orderintype
                push!(mcps, (i, iv, p2, p3))
            end
        end
        # Dynare 7 syntax `equation _|_ x > a` (JSON field complementarity_condition); with two
        # bounds the second entry uses a neutral (variable, variable) pair, because the pair
        # also permutes the residuals
        if cc isa AbstractDict
            iv = context.symboltable[cc["variable"]].orderintype
            haskey(cc, "lower_bound") && push!(mcps, (i, iv, ">", string(cc["lower_bound"])))
            haskey(cc, "upper_bound") &&
                push!(mcps, (haskey(cc, "lower_bound") ? iv : i, iv, "<", string(cc["upper_bound"])))
        end
    end
end

# redefinition normcdf, normpdf
normcdf(x; μ = 0, σ = 1) = cdf(Normal(μ, σ), x)
normpdf(x; μ = 0, σ = 1) = pdf(Normal(μ, σ), x)
