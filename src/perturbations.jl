"""
    StochSimulOptions

Options of `stoch_simul` (MATLAB Dynare 7.2 manual, `stoch_simul`; defaults from
matlab/default_option_values.m). Built from the JSON options of the preprocessor
(`StochSimulOptions(::Dict)`): every option of the 7.2 manual is either supported or raises an
error; unknown keys raise an error too. The code default of `order` is 1 for the internal callers
that build options from an empty `Dict`; the preprocessor always writes `order` (2 for a bare
`stoch_simul;`, MATLAB's default).
"""
Base.@kwdef struct StochSimulOptions
    display::Bool = true                 # noprint = false
    dr_algo::String = "GS"
    first_period::Int64 = 1
    irf::Int64 = 40
    # MATLAB's dr_cycle_reduction_tol default (1e-7, default_option_values.m); LRE's own is 1e-8
    LRE_options::LinearRationalExpectationsOptions = LinearRationalExpectationsOptions(
        cyclic_reduction = LRE.CyclicReductionOptions(tol = 1e-7))
    nar::Int64 = 5                       # MATLAB's option ar
    nonstationary::Bool = false
    order::Int64 = 1
    periods::Int64 = 0
    drop::Int64 = 100
    replic::Int64 = 50
    pruning::Bool = false
    k_order_solver::Bool = false
    irf_shocks::Vector{String} = String[]
    relative_irf::Bool = false
    irf_plot_threshold::Float64 = 1e-10
    contemporaneous_correlation::Bool = false
    conditional_variance_decomposition::Vector{Int} = Int[]
    nocorr::Bool = false
    nodecomposition::Bool = false
    nofunctions::Bool = false
    nomoments::Bool = false
    nomodelsummary::Bool = false
    nograph::Bool = false
    nodisplay::Bool = false
    graph_format::Vector{String} = ["eps"]
    dr_display_tol::Float64 = 1e-6
    hp_filter::Float64 = 0.0
    one_sided_hp_filter::Float64 = 0.0
    bandpass_filter::Bool = false
    bandpass_passband::Vector{Float64} = [6.0, 32.0]
    filtered_theoretical_moments_grid::Int64 = 512
    spectral_density::Bool = false
    loglinear::Bool = false
    var_list::Vector{String} = String[]  # the variables after the command (symbol_list)
end

# the positional constructor of the original 9 fields (localapproximation!)
StochSimulOptions(display::Bool, dr_algo::String, first_period::Integer, irf::Integer,
                  LRE_options::LinearRationalExpectationsOptions, nar::Integer, nonstationary::Bool,
                  order::Integer, periods::Integer) =
    StochSimulOptions(; display, dr_algo, first_period, irf, LRE_options, nar, nonstationary,
                      order, periods)

stoch_simul_option_error(k, why = "is not supported yet") =
    error("stoch_simul: option $k $why")

function StochSimulOptions(options::AbstractDict{String}; symbol_list = String[])
    kw = Dict{Symbol, Any}()
    cr_maxiter = 100
    cr_tol = 1e-7   # MATLAB's dr_cycle_reduction_tol (default_option_values.m)
    qz_criterium = 1.0 + 1e-6
    for (k, v) in pairs(options)
        if k == "noprint"
            kw[:display] = !(v::Bool)
        elseif k == "dr_cycle_reduction"
            v::Bool && (kw[:dr_algo] = "CR")
        elseif k == "dr_logarithmic_reduction"
            v::Bool && stoch_simul_option_error("dr = logarithmic_reduction")
        elseif k == "aim_solver"
            v::Bool && stoch_simul_option_error("dr = aim", "is not available in Dynare.jl (AIM is a MATLAB solver)")
        elseif k == "dr_cycle_reduction_tol"
            cr_tol = Float64(v)
        elseif k == "dr_cycle_reduction_maxiter"
            cr_maxiter = Int(v)
        elseif k in ("dr_logarithmic_reduction_tol", "dr_logarithmic_reduction_maxiter")
            # MATLAB uses them only with dr = logarithmic_reduction, which raises an error above
            nothing
        elseif k == "qz_criterium"
            qz_criterium = Float64(v)
        elseif k == "first_period"
            kw[:first_period] = Int(v)
        elseif k == "irf"
            kw[:irf] = Int(v)
        elseif k == "ar"
            kw[:nar] = Int(v)
        elseif k == "nonstationary"
            kw[:nonstationary] = v::Bool
        elseif k == "order"
            kw[:order] = Int(v)
        elseif k == "periods"
            kw[:periods] = Int(v)
        elseif k == "drop"
            kw[:drop] = Int(v)
        elseif k == "replic"
            kw[:replic] = Int(v)
        elseif k == "simul_replic"
            Int(v) == 1 || stoch_simul_option_error("simul_replic > 1")
        elseif k == "pruning"
            kw[:pruning] = v::Bool
        elseif k == "k_order_solver"
            kw[:k_order_solver] = v::Bool
        elseif k == "irf_shocks"
            kw[:irf_shocks] = String.(v["symbol_list"])
        elseif k == "relative_irf"
            kw[:relative_irf] = v::Bool
        elseif k == "impulse_responses.plot_threshold"
            kw[:irf_plot_threshold] = Float64(v)
        elseif k == "contemporaneous_correlation"
            kw[:contemporaneous_correlation] = v::Bool
        elseif k == "conditional_variance_decomposition"
            kw[:conditional_variance_decomposition] = Int.(v isa AbstractVector ? v : [v])
        elseif k in ("nocorr", "nodecomposition", "nofunctions", "nomoments", "nomodelsummary",
                     "nograph", "nodisplay")
            kw[Symbol(k)] = v::Bool
        elseif k == "graph_format"
            kw[:graph_format] = String.(v["symbol_list"])
        elseif k == "dr_display_tol"
            kw[:dr_display_tol] = Float64(v)
        elseif k == "hp_filter"
            kw[:hp_filter] = Float64(v)
        elseif k == "one_sided_hp_filter"
            kw[:one_sided_hp_filter] = Float64(v)
        elseif k == "bandpass.indicator"
            kw[:bandpass_filter] = v::Bool
        elseif k == "bandpass.passband"
            kw[:bandpass_passband] = Float64.(v)
        elseif k == "filtered_theoretical_moments_grid"
            kw[:filtered_theoretical_moments_grid] = Int(v)
        elseif k == "SpectralDensity.trigger"
            kw[:spectral_density] = v::Bool
        elseif k == "loglinear"
            kw[:loglinear] = v::Bool
        elseif k == "TeX"
            v::Bool && stoch_simul_option_error("tex", "is not supported: Dynare.jl writes no LaTeX output")
        elseif k == "partial_information"
            v::Bool && stoch_simul_option_error("partial_information")
        elseif k == "qz_zero_threshold"
            stoch_simul_option_error("qz_zero_threshold")
        elseif k == "solve_algo"
            stoch_simul_option_error("solve_algo", "is not supported: use the steady command's options")
        else
            stoch_simul_option_error(k, "is unknown")
        end
    end
    kw[:LRE_options] = LinearRationalExpectationsOptions(
        cyclic_reduction = LRE.CyclicReductionOptions(maxiter = cr_maxiter, tol = cr_tol),
        generalized_schur = LRE.GeneralizedSchurOptions(criterium = qz_criterium))
    kw[:var_list] = String.(symbol_list)
    return StochSimulOptions(; kw...)
end

function display_stoch_simul(context::Context, options::StochSimulOptions)
    m = context.models[1]
    endogenous_names = get_endogenous_longname(context.symboltable)
    exogenous_names = get_exogenous_longname(context.symboltable)
    results = context.results.model_results[1]
    LRE_results = results.linearrationalexpectations
    stationary_variables = LRE_results.stationary_variables
    display_solution_function(LRE_results.g1, endogenous_names, exogenous_names, m)
    display_mean_sd_variance(
        results.trends.endogenous_steady_state,
        diag(LRE_results.endogenous_variance),
        endogenous_names,
        m,
    )
    display_variance_decomposition(
        LRE_results,
        endogenous_names,
        exogenous_names,
        m,
        options,
    )
    display_correlation(LRE_results, endogenous_names, m)
    display_autocorrelation(LRE_results, endogenous_names, m, options)
end

function display_stoch_simul2(context::Context, options::StochSimulOptions)
    m = context.models[1]
    endogenous_names = get_endogenous_longname(context.symboltable)
    exogenous_names = get_exogenous_longname(context.symboltable)
    results = context.results.model_results[1]
    LRE_results = results.linearrationalexpectations
    stationary_variables = LRE_results.stationary_variables
    display_solution_function2(results.solution_derivatives, endogenous_names, exogenous_names, m)
end

function display_solution_function(
    g1::AbstractMatrix{Float64},
    endogenous_names::AbstractVector{String},
    exogenous_names::AbstractVector{String},
    m::Model,
)
    title = "Coefficients of approximate solution function (reduced form)"
    data = Matrix{Any}(undef, m.n_states + m.exogenous_nbr + 1, m.endogenous_nbr + 1)
    data[1, 1] = ""
    # row headers
    for i = 1:m.n_states
        data[i+1, 1] = "ϕ($(endogenous_names[m.i_bkwrd_b[i]]))"
    end
    offset = m.n_states + 1
    for i = 1:m.exogenous_nbr
        data[i+offset, 1] = "$(exogenous_names[i])_t"
    end
    # columns
    for j = 1:m.endogenous_nbr
        # header
        data[1, j+1] = "$(endogenous_names[j])_t"
        # data
        for i = 1:m.n_states+m.exogenous_nbr
            data[i+1, j+1] = g1[j, i]
        end
    end
    # Note: ϕ(x) = x_{t-1} - \bar x
    #    note = string("Note: ϕ(x) = x\U0209C\U0208B\U02081 - ", "\U00305", "x")
    note = string("Note: ϕ(x) = x_{t-1} - steady_state(x)")
    println("\n")
    dynare_table(data, title, note = note)
end

function display_solution_function2(
    G::Vector{Matrix{Float64}},
    endogenous_names::AbstractVector{String},
    exogenous_names::AbstractVector{String},
    m::Model,
)
    title = "Coefficients of approximate solution function (reduced form, order 2)"
    n1 = m.n_states + m.exogenous_nbr
    n11 = n1 + 1
    nrows = 2 + n1 + Int(n1*(n1 + 1)/2)
    data = Matrix{Any}(undef, nrows, m.endogenous_nbr + 1)
    data[1, 1] = ""
    data[2, 1] = "Δσ"
    row = 3
    # row headers
    for i = 1:m.n_states
        data[row, 1] = "ϕ($(endogenous_names[m.i_bkwrd_b[i]]))"
        row += 1
    end
    offset = m.n_states + 2
    for i = 1:m.exogenous_nbr
        data[row, 1] = "$(exogenous_names[i])_t"
        row += 1
    end
    offset += m.exogenous_nbr
    for i = 1:m.n_states
        for j = i:m.n_states
            data[row, 1] = "ϕ($(endogenous_names[m.i_bkwrd_b[i]]))*ϕ($(endogenous_names[m.i_bkwrd_b[j]]))"
            row += 1
        end
        for j = 1:m.exogenous_nbr
            data[row, 1] = "ϕ($(endogenous_names[m.i_bkwrd_b[i]]))*$(exogenous_names[j])_t"
            row += 1
        end
    end
    offset += m.n_states*n1
    for i = 1:m.exogenous_nbr
        for j = i:m.exogenous_nbr
            data[row, 1] = "$(exogenous_names[i])_t*$(exogenous_names[j])_t"
            row += 1
        end
    end
    
    # columns
    for j = 1:m.endogenous_nbr
        # header
        data[1, j + 1] = "$(endogenous_names[j])_t"
        data[2, j + 1] = 0.5*G[2][j, n11*n11]
        row = 3
        # data
        for i = 1:n1
            data[row, j + 1] = G[1][j, i]
            row += 1
        end
        for i = 1:m.n_states
            for r = i:n1
                k = (i-1)*n11 + r
                    s = i == r ? 0.5 : 1  
                data[row, j + 1] = s*G[2][j, k]
                row += 1
            end
        end
        for i = 1:m.exogenous_nbr
            for r = i:m.exogenous_nbr
                k = (m.n_states + i-1)*n11 + m.n_states + r
                    s = i == r ? 0.5 : 1  
                data[row, j + 1] = s*G[2][j, k]
                row += 1
            end
        end
        
    end

    # Note: ϕ(x) = x_{t-1} - \bar x
    #    note = string("Note: ϕ(x) = x\U0209C\U0208B\U02081 - ", "\U00305", "x")
    note = string("Note: ϕ(x) = x_{t-1} - steady_state(x)")
    println("\n")
    dynare_table(data, title, note = note)
end

robustsqrt(x) = sqrt(x + eps())

function display_mean_sd_variance(
    steadystate::AbstractVector{Float64},
    variance::AbstractVector{Float64},
    endogenous_names::AbstractVector{String},
    m::Model,
)
    title = "THEORETICAL MOMENTS"

    std = robustsqrt.(variance)
    data = Matrix{Any}(undef, m.original_endogenous_nbr + 1, 4)
    data[1, 1] = "VARIABLE"
    # row headers
    for i = 1:m.original_endogenous_nbr
        data[i+1, 1] = "$(endogenous_names[i])"
    end
    # column headers
    data[1, 2] = "MEAN"
    data[1, 3] = "STD. DEV."
    data[1, 4] = "VARIANCE"
    # data
    for i = 1:m.original_endogenous_nbr
        data[i+1, 2] = isnan(std[i]) ? NaN : steadystate[i]
        data[i+1, 3] = std[i]
        data[i+1, 4] = variance[i]
    end
    println("\n")
    dynare_table(data, title)
end

function display_variance_decomposition(
    LREresults::LinearRationalExpectationsResults,
    endogenous_names::AbstractVector{String},
    exogenous_names::AbstractVector{String},
    model::Model,
    options::StochSimulOptions,
)
    n = model.original_endogenous_nbr
    LREws = LinearRationalExpectations.LinearRationalExpectationsWs(
        options.dr_algo,
        model.exogenous_nbr,
        model.i_fwrd_b,
        model.i_current,
        model.i_bkwrd_b,
        model.i_static,
    )
    VD = variance_decomposition(
        LREresults,
        LREws,
        model.Sigma_e,
        model.endogenous_nbr,
        model.exogenous_nbr,
        model.n_bkwrd + model.n_both,
    )
    title = "VARIANCE DECOMPOSITION (in percent)"
    stationary_variables = LREresults.stationary_variables
    stationary_nbr = count(stationary_variables[1:model.original_endogenous_nbr])
    data = Matrix{Any}(undef, stationary_nbr + 1, model.exogenous_nbr + 1)
    data[1, 1] = "VARIABLE"
    # row headers
    k = 2
    for i = 1:model.original_endogenous_nbr
        if stationary_variables[i]
            data[k, 1] = "$(endogenous_names[i])"
            k += 1
        end
    end
    # columns
    for j = 1:model.exogenous_nbr
        # header
        data[1, j+1] = "$(exogenous_names[j])"
        # data
        k = 1
        for i = 1:model.original_endogenous_nbr
            if stationary_variables[i]
                data[k+1, j+1] = 100 * VD[i, j]   # variance_decomposition returns shares
                k += 1
            end
        end
    end
    println("\n")
    dynare_table(data, title)
end

function display_correlation(
    LREresults::LinearRationalExpectationsResults,
    endogenous_names::Vector{String},
    model::Model,
)
    title = "CORRELATION MATRIX"
    corr = correlation(LREresults.endogenous_variance)
    n = model.original_endogenous_nbr
    stationary_variables = LREresults.stationary_variables
    stationary_nbr = count(stationary_variables[1:n])
    data = Matrix{Any}(undef, stationary_nbr + 1, stationary_nbr + 1)
    data[1, 1] = ""
    # row headers
    k = 2
    for i = 1:n
        if stationary_variables[i]
            data[k, 1] = "$(endogenous_names[i])"
            k += 1
        end
    end
    # columns
    k1 = 2
    for j = 1:n
        if stationary_variables[j]
            # header
            data[1, k1] = "$(endogenous_names[j])"
            # data
            k2 = 2
            for i = 1:n
                if stationary_variables[i]
                    data[k2, k1] = corr[i, j]
                    k2 += 1
                end
            end
            k1 += 1
        end
    end
    println("\n")
    dynare_table(data, title)
end

function display_autocorrelation(
    LREresults::LinearRationalExpectationsResults,
    endogenous_names::AbstractVector{String},
    model::Model,
    options::StochSimulOptions,
)
    title = "AUTOCORRELATION COEFFICIENTS"
    stationary_variables = LREresults.stationary_variables
    endogenous_nbr = model.endogenous_nbr
    n1 = count(stationary_variables)
    ar = [zeros(n1) for i = 1:options.nar]
    S1a = zeros(n1, endogenous_nbr)
    S1b = similar(S1a)
    S2 = zeros(endogenous_nbr - model.n_bkwrd - model.n_both, endogenous_nbr)
    ar = autocorrelation!(
        ar,
        LREresults,
        S1a,
        S1b,
        S2,
        model.i_bkwrd_b,
        stationary_variables,
    )
    n = model.original_endogenous_nbr
    stationary_nbr = count(stationary_variables[1:n])
    data = Matrix{Any}(undef, stationary_nbr + 1, options.nar + 1)
    data[1, 1] = ""
    # row headers
    k = 2
    for i = 1:n
        if stationary_variables[i]
            data[k, 1] = "$(endogenous_names[i])"
            k += 1
        end
    end
    # columns
    for j = 1:options.nar
        # header
        data[1, j+1] = j
        # data
        k = 1
        for i = 1:n
            if stationary_variables[i]
                data[k+1, j+1] = ar[j][k]
                k += 1
            end
        end
    end
    println("\n")
    dynare_table(data, title)
end

function make_A_B!(
    A::Matrix{Float64},
    B::Matrix{Float64},
    model::Model,
    results::ModelResults,
)
    vA = view(A, :, model.i_bkwrd_b)
    vA .= results.linearrationalexpectations.g1_1
    B .= results.linearrationalexpectations.g1_2
end

struct StochSimulWs
    compressed_jacobian::Matrix{Float64}
    dynamic_variables::Vector{Float64}
    dynamicws::DynamicWs
    function StochSimulWs(context, order)
        m = context.models[1]
        ncol = m.n_bkwrd + m.n_current + m.n_fwrd + 2 * m.n_both + m.exogenous_nbr
        tmp_nbr = m.dynamic_tmp_nbr
        compressed_jacobian = zeros(m.endogenous_nbr, ncol)
        dynamic_variables = Vector{Float64}(undef, 3*m.endogenous_nbr)
        # the higher-order derivatives are evaluated by korder_model_derivatives (stoch_simul.jl)
        dynamicws = DynamicWs(context, order = 1)
        new(compressed_jacobian, dynamic_variables, dynamicws)
    end
end

"""
    stoch_simul!(context, field; exo_simul = nothing, irf_draws = nothing)

The `stoch_simul` statement of the preprocessor's JSON (`field`: its `options` and `symbol_list`).
See `stoch_simul_core!` for the keywords.
"""
function stoch_simul!(context::Context, field::AbstractDict{String}; kwargs...)
    options = StochSimulOptions(persistent_noprint!(context, field["options"]); symbol_list = get(field, "symbol_list", String[]))
    # MATLAB's options_.nograph, nodisplay, graph_format persist for later commands (posterior_graphs2.jl)
    record_graph_options!(context, field["options"])
    ws = StochSimulWs(context, options.order)
    stoch_simul_core!(context, ws.dynamicws, options; kwargs...)
end

"""
    localapproximation!(; context::Context=context, display = true,
                        dr_algo::String = "GS", irf::Int = 40,
                        LRE_options = StochSimulOptions().LRE_options,
                        nar::Int = 5, nonstationary::Bool = false,
                        order::Int = 1, periods::Int = 0 )
computes a local approximation of a model contained in `context`

# Keyword arguments
 - `context::Context=context`: context in which the simulation is computed
 - `display::Bool=true`: whether to display the results
 - `dr_algo::String`: solution algorithm, either "GS" for generalized Schur decomposition (default)
                      or "CR" for cyclic reduction
 - `irf::Int = 40`: number of periods for IRFs. Use 0 for no IRF computation
 - `LRE_options::LinearRationalExpectationsOptions`: options passed to the LinearRationalExpectation package
   (default: its defaults, with MATLAB's cycle reduction tolerance `dr_cycle_reduction_tol = 1e-7`)
 - `nar::Int = 5`: numnber of periods for autocorrelations. Use 0 for no autocorrelation computation
 - `nonstationary::Bool = false`: to specify a nonstationary model
 - `periods::Int = 0`: number of periods for an optional Monte Carlo simulation of the model
"""
function localapproximation!(; context::Context = context,
                             display = true,
                             dr_algo = "GS",
                             first_period = 1,
                             irf = 40,
                             LRE_options = StochSimulOptions().LRE_options,
                             nar = 5,
                             nonstationary = false,
                             order = 1,
                             periods = 0,
                             )
    options = StochSimulOptions(display, dr_algo, first_period, irf, LRE_options, nar, 
        nonstationary, order, periods)
    ws = StochSimulWs(context, options.order)
    stoch_simul_core!(context, ws.dynamicws, options)
end

struct ComputeStochSimulWs
    endogenous3::Vector{Float64}
    compressed_jacobian::Matrix{Float64}
    function ComputeStochSimulWs(context)
        m = context.models[1]
        n = m.endogenous_nbr
        n_dyn = m.n_bkwrd + 2*m.n_both + m.n_fwrd + m.n_current + m.exogenous_nbr
        endogenous3 = Vector{Float64}(undef, 3*n)
        compressed_jacobian = Matrix{Float64}(undef, n, n_dyn)
        new(endogenous3, compressed_jacobian)
    end
end

function set_endogenous3!(endogenous3, endogenous)
    n = length(endogenous)
    copyto!(endogenous3, endogenous)
    copyto!(endogenous3, n+1, endogenous, 1, n)
    copyto!(endogenous3, 2*n+1, endogenous, 1, n)
end 

function compute_stoch_simul!(
    context::Context,
    ws::DynamicWs,
    css_ws::ComputeStochSimulWs,
    params::Vector{Float64},
    options::StochSimulOptions;
    kwargs...
        )
    ensure_model_functions!(context)
    model = context.models[1]
    order = options.order
    results = context.results.model_results[1]
    # stochastic_solvers.m (Dynare 7.2): before anything is solved, for static models too; not when the Hessian is
    # structurally zero (order 1 is used then)
    if order >= 2 && model.maximum_endo_lag == 0 && !hessian_eq_zero(model)
        println("\nSTOCHASTIC_SOLVER: Dynare does not solve purely forward models at higher order.")
        println("STOCHASTIC_SOLVER: To circumvent this restriction, you can add a backward-looking dummy equation of the form:")
        println("STOCHASTIC_SOLVER: junk=0.9*junk(-1);")
        error("2nd and 3rd order approximation not implemented for purely forward models")
    end
    # the steady state and the derivatives are evaluated at the exogenous steady state set by
    # initval/endval/steady (MATLAB's oo_.exo_steady_state: resol.m, evaluate_steady_state call, and
    # stochastic_solvers.m, exo_ss), not at zero; don't check the steady state if the model is
    # nonstationary
    trends = results.trends
    if context.modfileinfo.has_endval && !isempty(trends.exogenous_terminal_steady_state)
        # after an endval block MATLAB's oo_.steady_state and oo_.exo_steady_state are the endval
        # (terminal) side, and stoch_simul (resol.m) solves there; perfect foresight, which needs the
        # initial side too, can't be in the same .mod file (a preprocessor error)
        trends.endogenous_steady_state = copy(trends.endogenous_terminal_steady_state)
        trends.exogenous_steady_state = copy(trends.exogenous_terminal_steady_state)
    end
    compute_steady_state!(context, nocheck = options.nonstationary)
    endogenous = results.trends.endogenous_steady_state
    endogenous3 = css_ws.endogenous3
    set_endogenous3!(css_ws.endogenous3, endogenous)
    # with varexo_det, the Jacobian is evaluated at [exo_steady_state; exo_det_steady_state]
    # (stochastic_solvers.m) and has the columns of the deterministic exogenous variables last
    exogenous = exogenous_with_det(context, results.trends.exogenous_steady_state)
    compute_first_order_solution!(
        context,
        endogenous3,
        exogenous,
        endogenous,
        params,
        model,
        ws,
        css_ws,
        options; kwargs...
            )
    if order >= 2
        korder_check_order(order)
        # [g1] alone when the Hessian of the model is zero (MATLAB: M_.hessian_eq_zero)
        G = korder_solution(context, ws.derivatives[1], order)
        empty!(results.solution_derivatives)
        append!(results.solution_derivatives, G)
    end
end

# columns `source_col:source_col+nc-1` of `source` to `dest` from the linear index `k`; for a sparse matrix without
# a search for each element
copy_columns!(dest, k, source, source_col, nc) =
    copyto!(dest, k, source, (source_col - 1)*size(source, 1) + 1, nc*size(source, 1))
function copy_columns!(dest::Matrix{Float64}, k, source::SparseMatrixCSC{Float64, Int}, source_col, nc)
    n = size(source, 1)
    rows = rowvals(source)
    vals = nonzeros(source)
    checkbounds(dest, k:k+nc*n-1)
    @inbounds for c in source_col:source_col+nc-1
        for i in k:k+n-1
            dest[i] = 0.0
        end
        for p in nzrange(source, c)
            dest[k-1+rows[p]] = vals[p]
        end
        k += n
    end
    return dest
end

function set_compressed_jacobian!(compressed_jacobian, jacobian, context)
    model = context.models[1]
    n = model.endogenous_nbr
    nx = model.exogenous_nbr
    lli = model.lead_lag_incidence
    # without lags the first row of the lead-lag incidence is the current period, the second block of the Jacobian
    offset = (1 - model.maximum_endo_lag)*n
    k = 1
    for i in axes(lli, 1)
        for j = 1:n
            if lli[i, j] > 0
                copy_columns!(compressed_jacobian, k, jacobian, offset + (i - 1)*n + j, 1)
                k += n
            end
        end
    end
    # jacobian has 3*n + nx columns
    copy_columns!(compressed_jacobian, k, jacobian, 3*n + 1, nx)
    return nothing
end

"""
    backward_first_order!(results, jacobian, model, qz_criterium)

The first-order solution of a model without leads (purely backward, or static: then no state variable and no
eigenvalue): `ghx = -b \\ a`, `ghu = -b \\ c` with `a`, `b`, `c` the derivatives with respect to the lagged and the current
variables and to the shocks; the eigenvalues are those of the transition matrix of the states, and one of modulus above
`qz_criterium` is MATLAB's error 3 (`UnstableSystemException`, as in LinearRationalExpectations). `jacobian`
is the dynamic Jacobian (`n x (3n + nx)`, more columns are ignored).
Ported from matlab/stochastic_solver/stochastic_solvers.m (Dynare 7.2, "backward models").
"""
function backward_first_order!(results::LRE.LinearRationalExpectationsResults, jacobian::AbstractMatrix{Float64},
                               model::Model, qz_criterium::Float64)
    n = model.endogenous_nbr
    # MATLAB warns (check_model.m) and fails
    model.n_current == n ||
        error("Problem in the model specification: some variables don't appear as current. " *
              "A purely backward or static model can't be solved then")
    b = lu!(Matrix{Float64}(jacobian[:, n+1:2n]); check = false)
    issuccess(b) || error("The Jacobian of the model with respect to the current variables is singular")
    results.g1_1 .= jacobian[:, model.i_bkwrd_b]
    results.g1_2 .= jacobian[:, 3n+1:3n+model.exogenous_nbr]
    ldiv!(b, results.g1_1)
    ldiv!(b, results.g1_2)
    results.g1_1 .*= -1
    results.g1_2 .*= -1
    ids = model.ids
    results.gs1 .= view(results.g1_1, ids.backward, :)
    results.hs1 .= view(results.g1_2, ids.backward, :)
    results.gns1 .= view(results.g1_1, ids.non_backward, :)
    results.hns1 .= view(results.g1_2, ids.non_backward, :)
    results.eigenvalues = all(isfinite, results.gs1) ? ComplexF64.(eigvals(results.gs1)) : fill(complex(NaN), model.n_states)
    any(x -> abs(x) > qz_criterium, results.eigenvalues) && throw(UnstableSystemException())
    return results
end

"""
    RankConditionException(rcond)

MATLAB's error 5 (matlab/stochastic_solver/dyn_first_order_solver.m, Dynare 7.2): the number of explosive eigenvalues is that of the
forward-looking variables, but the rank condition fails (`rcond`, the reciprocal condition number of `Z22`, is below 1e-9): the
model has no stable solution, or several. See [`check_rank_condition`](@ref).
"""
struct RankConditionException <: Exception
    rcond::Float64
end
Base.showerror(io::IO, ::RankConditionException) = print(io, estimation_error_message(5))

"""
    schur_rcond(ws::LRE.LinearRationalExpectationsWs) -> rc

The reciprocal condition number, in the 1-norm, of MATLAB's `Z22` (matlab/stochastic_solver/dyn_first_order_solver.m, Dynare 7.2: the
`rc` of `linsolve(Z22, Z21)`), the block of the Schur vectors for the explosive eigenvalues and the forward-looking variables, after
`LRE.first_order_solver!` has solved the whole pencil in `ws` with the right number of explosive eigenvalues. The solver
(PolynomialMatrixEquations' `gs_solver!`) factorizes that block in place: `schurws.vsr` holds there the LU factors of `Z22'`, not
the Schur vectors.
"""
function schur_rcond(ws::LRE.LinearRationalExpectationsWs)
    gs = ws.solver_ws.solver_ws
    k = LRE.n_backward(ws.ids)+1:size(gs.schurws.vsr, 1)
    factors = gs.schurws.vsr[k, k]
    all(isfinite, factors) || return NaN
    any(iszero, view(factors, diagind(factors))) && return 0.0
    # norm(Z22, 1) = norm(Z22', Inf) = norm(L*U, Inf): the row exchanges don't change it
    Z22_norm = opnorm(UnitLowerTriangular(factors)*UpperTriangular(factors), Inf)
    return LinearAlgebra.LAPACK.gecon!('I', factors, Z22_norm)
end

"""
    check_rank_condition(ws::LRE.LinearRationalExpectationsWs)

Throws a [`RankConditionException`](@ref) if the solution that `LRE.first_order_solver!` has left in `ws` fails MATLAB's rank condition
(matlab/stochastic_solver/dyn_first_order_solver.m, Dynare 7.2: `rcond(Z22) < 1e-9`), which the solver doesn't test: it returns NaN, or a huge
solution. The solver's `g2 = -Z22 \\ Z21` bounds the condition number: the inverse of the block `Z22` of an orthogonal matrix has the norm
`sqrt(1 + opnorm(g2)^2)`, so `rcond(Z22) >= 1/(n sqrt(1 + norm(g2)^2))` with `n` forward-looking variables, and the exact test
([`schur_rcond`](@ref)) is only needed where that bound is below 1e-8. A solution from the deflated pencil has `norm(g2) <= 200`
(LinearRationalExpectations, deflation.jl): the condition holds.
"""
function check_rank_condition(ws::LRE.LinearRationalExpectationsWs)
    gs = ws.solver_ws
    (LRE.n_forward(ws.ids) == 0 || gs.deflated.active) && return nothing
    g2 = gs.solver_ws.g2
    size(g2, 1)*sqrt(1 + sum(abs2, g2)) < 1e8 && return nothing
    rc = schur_rcond(ws)
    rc < 1e-9 && throw(RankConditionException(rc))
    return nothing
end

function compute_first_order_solution!(
    context::Context,
    endogenous::AbstractVector{Float64},
    exogenous::AbstractVector{Float64},
    steadystate::AbstractVector{Float64},
    params::AbstractVector{Float64},
    model::Model,
    ws::DynamicWs,
    css_ws::ComputeStochSimulWs, 
    options::StochSimulOptions;
    variance_decomposition::Bool = true,
)
    is_discretionary_policy(context) && error_with_discretionary_policy("The first-order solution of the model")
    ensure_model_functions!(context)

    results = context.results.model_results[1]
    LRE_results = results.linearrationalexpectations
    jacobian = get_dynamic_jacobian!(
        ws,
        params,
        endogenous,
        exogenous,
        steadystate,
        model,
        2,
    )
    set_compressed_jacobian!(css_ws.compressed_jacobian, jacobian, context)

    lre_ws = workspace(LRE.LinearRationalExpectationsWs, context, algo=options.dr_algo)
    if model.maximum_endo_lead == 0
        # whatever the algorithm asked for, as MATLAB
        criterium = options.LRE_options.generalized_schur.criterium
        backward_first_order!(LRE_results, jacobian, model, criterium)
        options.k_order_solver && dynarepp_first_order!(LRE_results, jacobian, model, criterium)
    elseif options.dr_algo == "CR"
        cycle_reduction_first_order!(LRE_results, css_ws.compressed_jacobian, options.LRE_options,
                                     lre_ws, model)
    else
        try
            LRE.first_order_solver!(LRE_results, css_ws.compressed_jacobian, options.LRE_options, lre_ws)
        catch e
            # a solution with infinite or NaN elements can stop the solver after the decomposition
            e isa LinearAlgebra.SingularException && check_rank_condition(lre_ws)
            rethrow()
        end
        check_rank_condition(lre_ws)
        # MATLAB's k-order solver (order >= 3, or the k_order_solver option) solves the first order
        # with its own algorithm (k_order_pert.m, the k_order_perturbation MEX): korder_first_order.jl
        if options.k_order_solver || options.order >= 3
            dynarepp_first_order!(LRE_results, jacobian, model, options.LRE_options.generalized_schur.criterium)
        end
    end
    if variance_decomposition
        compute_variance!(LRE_results, model.Sigma_e, workspace(LRE.VarianceWs, context, algo=options.dr_algo))
    end
end

"""
    cycle_reduction_first_order!(results, jacobian, options, ws, model)

`dr = cycle_reduction` as `dyn_first_order_solver.m` runs it with the `cycle_reduction` MEX
(Dynare 7.2): an error when a dynamic variable doesn't appear at the current period; the
quadratic matrix equation `A0 + A1 X + A2 X^2 = 0` (rows of the dynamic equations after the
elimination of the static variables) solved by PolynomialMatrixEquations' cycle reduction with
`dr_cycle_reduction_tol`; then the residual check of the MEX: `norm(A0 + A1 X + A2 X^2, 1) >
dr_cycle_reduction_tol` is MATLAB's error 403.

The MEX's iteration limit, as measured (make_fixtures_cr.m, README of test/parity/stoch_simul):
with `dr_cycle_reduction_maxiter = k` it makes up to `k + 1` reduction steps (as the `.m` version
in matlab/missing/mex/cycle_reduction/, whose counter starts at 0), so the Julia kernel, which makes
up to `k` steps, is given `k + 1`. When the limit is reached the MEX computes `X` from the last
step and reports error 403 if its residual is above the tolerance, else error 401 ("reached the
iteration limit"); the Julia kernel throws there, and Dynare.jl computes the same `X`
(`-Ahat1 \\ A0`) and the same residual to choose between the two messages.
Ported from matlab/stochastic_solver/dyn_first_order_solver.m (Dynare 7.2); the MEX's source is not
installed: its behaviour was established by running it.
"""
function cycle_reduction_first_order!(results, jacobian, options::LinearRationalExpectationsOptions,
                                      ws::LRE.LinearRationalExpectationsWs, model::Model)
    model.n_current < model.endogenous_nbr &&
        error("The cycle reduction algorithm can't be used when the coefficient matrix for current variables isn't invertible")
    cr = ws.solver_ws
    tol = options.cyclic_reduction.tol
    maxiter = options.cyclic_reduction.maxiter
    kernel_options = LinearRationalExpectationsOptions(
        cyclic_reduction = LRE.CyclicReductionOptions(maxiter = maxiter + 1, tol = tol),
        generalized_schur = options.generalized_schur)
    msg403 = "Cycle reduction converged to a solution that does not solve the matrix equation."
    residual(x) = opnorm(cr.c .+ cr.b * x .+ cr.a * (x * x), 1)
    fmt(v) = @sprintf("%.2e", v)
    try
        LRE.first_order_solver!(results, jacobian, kernel_options, ws)
    catch e
        (e isa LRE.UnstableSystemException || e isa LRE.UndeterminateSystemException) || rethrow()
        # the kernel throws either on NaN/Inf (MATLAB's error 402) or at the iteration limit
        k = cr.solver_ws
        all(isfinite, k.m) || error("Cycle reduction terminated with NaN/Inf. (MATLAB Dynare error 402)")
        # the MEX's X at the iteration limit
        x = -(lu(k.ahat1; check = false) \ cr.c)
        res = all(isfinite, x) ? residual(x) : Inf
        res > tol &&
            error("$msg403 (MATLAB Dynare error 403 at the iteration limit dr_cycle_reduction_maxiter = $maxiter: the norm of the residual is $(fmt(res)), whereas the tolerance criterion is $(fmt(tol)))")
        error("Cycle reduction reached the iteration limit. Try increasing maxit. (MATLAB Dynare error 401: dr_cycle_reduction_maxiter = $maxiter)")
    end
    LRE.n_forward(ws.ids) == 0 && return results
    res = residual(cr.x)
    res > tol &&
        error("$msg403 (MATLAB Dynare error 403: the norm of the residual is $(fmt(res)), whereas the tolerance criterion is $(fmt(tol)))")
    return results
end

"""
    irfs!(context, periods)

First-order IRFs of every shock and every non-auxiliary endogenous variable, `periods` periods,
in `results.irfs`: the response to column `i` of the lower Cholesky factor of `Sigma_e` (MATLAB's
orthogonalised shocks, stoch_simul.m); shocks with `cs[i, i] <= 5e-7` are skipped, as MATLAB.
"""
function irfs!(context, periods)
    model = context.models[1]
    results = context.results.model_results[1]
    dr = StochSimulDecisionRule(model, [results.linearrationalexpectations.g1], 1,
                                copy(results.trends.endogenous_steady_state))
    options = StochSimulOptions(irf = periods, order = 1, display = false)
    compute_irfs!(context, dr, collect(1:model.original_endogenous_nbr), options)
end

include("stoch_simul.jl")
