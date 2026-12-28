# The block `shock_paths`: temporary and permanent shocks and controlled paths for perfect foresight simulations, in one block whose
# expressions can refer to other values of the paths. Ported from the branches for `M_.shock_paths` of
# matlab/perfect-foresight-models/make_ex_.m, perfect_foresight_setup.m, perfect_foresight_solver.m and
# perfect_foresight_with_expectation_errors_setup.m (Dynare 7.2), Copyright (C) Dynare Team, GPL-3, and from what the preprocessor of
# Dynare 7.2 writes for the block in MATLAB's driver.m and +<model>/shock_paths_<i>.m. The controlled paths of the block go to
# controlled_paths.jl.

import SpecialFunctions

"""
    ShockPathEntry

One period or range of periods of a `var` stanza of a `shock_paths` block: the exogenous variable `exo_id` takes the value of
`expression` (the parsed `text`) from `first` to `last`, which are integers, dates or `:end` (the terminal condition).
"""
struct ShockPathEntry
    exo_id::Int
    first::Any
    last::Any
    expression::Any
    text::String
end

"""
    ShockPathBlock

A `shock_paths` block (MATLAB's `M_.shock_paths(i)` with its evaluation function): `learnt_in`, an integer or a date (1 without the
option); the entries of the `var` stanzas, in the order of the block; whether a date appears in the block; whether a period is `end`.
"""
struct ShockPathBlock
    learnt_in::Any
    entries::Vector{ShockPathEntry}
    contains_date::Bool
    contains_endval::Bool
end

shock_path_blocks(context::Context) = get(context.workspaces, :shock_paths, ShockPathBlock[])::Vector{ShockPathBlock}

isdate_period(p) = !(p isa Integer || p === :end)

# a scoped variable in an expression as the preprocessor writes it in the JSON file
const SHOCK_PATHS_DATE = raw"dates\('[^']*'\)(?:\+\d+)*"
const SHOCK_PATHS_JSON_VARIABLE = Regex("\\b(self|prev|learnt_in\\((?:\\d+|$SHOCK_PATHS_DATE)\\))\\.([A-Za-z_]\\w*)")
# the same in the evaluation function that it writes for MATLAB
const SHOCK_PATHS_MATLAB_VARIABLE =
    Regex("exo_paths\\((\\d+),p\\+(-?\\d+),(info_period-1|info_period|\\d+|$SHOCK_PATHS_DATE-first_simulation_period\\+1)\\)")

"""
    shock_paths!(context, field)

`shock_paths` block, with its options `learnt_in` and `overwrite`: kept as declared for `perfect_foresight_setup` and
`perfect_foresight_with_expectation_errors_setup`, which evaluate the values of the exogenous variables. The values of the
controlled paths (`exogenize`) are evaluated here, as in MATLAB's driver. Several blocks add up; `overwrite` cancels the earlier ones
with the same `learnt_in` (an integer and a date are never the same). An error for a value taken from a `database`
(`DATABASE_NAME.VARIABLE_NAME`): the MATLAB objects (`table`, `dseries`) of the command `database` have no counterpart in Dynare.jl.
"""
function shock_paths!(context::Context, field::Dict{String,Any})
    # the number of the block in the .mod file (that of MATLAB's evaluation function)
    number = get(context.workspaces, :shock_paths_number, 0)::Int + 1
    context.workspaces[:shock_paths_number] = number
    learnt_in = learnt_in_value(field["learnt_in"])
    texts = [String(string(v["value"])) for path in field["exo_paths"] for v in path["values"]]
    foreach(t -> check_no_database(t), texts)
    if any(t -> occursin(r"\b(prev\.|learnt_in\()", t), texts)
        texts = restore_shock_paths_lags(context, number, texts)
    end
    entries = ShockPathEntry[]
    contains_date = isdate_period(learnt_in)
    period(p) = p == "end" ? :end : simulation_date(p)
    k = 0
    for path in field["exo_paths"]
        exo_id = context.symboltable[path["var"]].orderintype
        for v in path["values"]
            k += 1
            first, last = period(v["period1"]), period(v["period2"])
            contains_date |= isdate_period(first) || isdate_period(last) || occursin("dates(", texts[k])
            push!(entries, ShockPathEntry(exo_id, first, last, parse_shock_paths_expression(texts[k]), texts[k]))
        end
    end
    controlled = ControlledPath[]
    for path in field["controlled_paths"]
        exogenize = context.symboltable[path["exogenize"]].orderintype
        endogenize = context.symboltable[path["endogenize"]].orderintype
        for v in path["values"]
            first, last = simulation_date(v["period1"]), simulation_date(v["period2"])
            contains_date |= isdate_period(first)
            text = String(string(v["value"]))
            check_no_database(text)
            value = evaluate_shock_paths_expression(parse_shock_paths_expression(text), text, context, no_path_value)
            push!(controlled, ControlledPath(exogenize, endogenize, shock_period_list(first, last), value, learnt_in))
        end
    end
    blocks = get!(() -> ShockPathBlock[], context.workspaces, :shock_paths)::Vector{ShockPathBlock}
    controlled_blocks = get!(() -> ControlledPath[], context.workspaces, :controlled_paths)::Vector{ControlledPath}
    if get(field, "overwrite", false) == true
        same(b) = isdate_period(b.learnt_in) == isdate_period(learnt_in) && b.learnt_in == learnt_in
        filter!(!same, blocks)
        filter!(!same, controlled_blocks)
    end
    contains_endval = any(e -> e.last === :end, entries)
    push!(blocks, ShockPathBlock(learnt_in, entries, contains_date, contains_endval))
    append!(controlled_blocks, controlled)
    return nothing
end

no_path_value(scope, name, lag) = error("shock_paths: $scope.$name can't be used in the values of an exogenize stanza")

# the native lines into which the preprocessor of DynarePreprocessor_jll, which doesn't know them, puts the block and the command
is_shock_paths_native_statement(s::AbstractString) = occursin(r"^\s*(shock_paths\s*(\(|;|$)|database\s+[A-Za-z_])", s)

function shock_paths_native_statement(s::AbstractString)
    command = occursin(r"^\s*shock_paths", s) ? "the block shock_paths" : "the command database (of the block shock_paths)"
    error("$command is not known to the preprocessor in use ($(preprocessor_description())): it needs the preprocessor of Dynare 7.2 " *
          "(set the environment variable $PREPROCESSOR_ENV to its path)")
end

function check_no_database(text::AbstractString)
    for m in eachmatch(r"(?<![\w.])([A-Za-z_]\w*)\.([A-Za-z_]\w*)", text)
        m.captures[1] in ("self", "initval", "prev") && continue
        error("shock_paths: $(m.match): values taken from a database (DATABASE_NAME.VARIABLE_NAME, with the command database) are not " *
              "supported by Dynare.jl: a database is a table or dseries object of MATLAB's workspace")
    end
    return nothing
end

#
# The lags of prev.x(...) and learnt_in(...).x(...), which the preprocessor's JSON leaves out
#

"""
    restore_shock_paths_lags(context, number, texts) -> Vector{String}

The expressions `texts` of the `number`-th `shock_paths` block of the `.mod` file with the leads and lags of the variables in the
scopes `prev` and `learnt_in(...)`. The preprocessor of Dynare 7.2 leaves them out of its JSON output (it writes `prev.x` for
`prev.x(-1)`; those of `self` are there), not out of the functions that it writes for MATLAB, from which they are read
(`shock_paths_matlab_expressions`); the two must agree on the variables.
"""
function restore_shock_paths_lags(context::Context, number::Int, texts::Vector{String})
    functions = get!(context.workspaces, :shock_paths_matlab_expressions) do
        shock_paths_matlab_expressions(context.modfileinfo.modfilepath)
    end::Vector{Vector{String}}
    disagree() = error("shock_paths: the preprocessor's MATLAB output doesn't agree with its JSON output, so the lags of prev.VARIABLE and " *
                       "learnt_in(PERIOD).VARIABLE can't be read (did the .mod file change since it was preprocessed?)")
    number <= length(functions) && length(functions[number]) == length(texts) || disagree()
    return map(texts, functions[number]) do text, matlab
        found = collect(eachmatch(SHOCK_PATHS_MATLAB_VARIABLE, matlab))
        length(found) == length(collect(eachmatch(SHOCK_PATHS_JSON_VARIABLE, text))) || disagree()
        k = 0
        replace(text, SHOCK_PATHS_JSON_VARIABLE => function (s)
            k += 1
            scope, name = match(SHOCK_PATHS_JSON_VARIABLE, s).captures
            id, lag, info = found[k].captures
            expected = scope == "self" ? "info_period" : scope == "prev" ? "info_period-1" :
                       (p = scope[11:end-1]; startswith(p, "dates") ? p * "-first_simulation_period+1" : p)
            (context.symboltable[name].orderintype == parse(Int, id) && info == expected) || disagree()
            scope == "self" ? s : "$s($lag)"
        end)
    end
end

"""
    shock_paths_matlab_expressions(modfilepath) -> Vector{Vector{String}}

For each `shock_paths` block of `<modfilepath>.mod`, the right-hand sides of the evaluation function that the preprocessor writes for
MATLAB (`+<model>/shock_paths_<i>.m`). The preprocessor runs a second time, in MATLAB mode and in a temporary folder, with the `-D` and
`-I` arguments of the `dynare` call that preprocessed the file. If they are not known (`nopreprocessing`), a file that tests
whether a macro variable is defined is refused: it could read another branch.
"""
function shock_paths_matlab_expressions(modfilepath::AbstractString)
    modfile = abspath(modfilepath * ".mod")
    what = "shock_paths: the lags of prev.VARIABLE and learnt_in(PERIOD).VARIABLE are missing in the preprocessor's JSON output and are " *
           "read from its MATLAB output"
    isfile(modfile) || error("$what, but $modfile doesn't exist")
    known = LAST_PREPROCESSOR_ARGUMENTS[][1] == modfile
    # (a relative -I folder is relative to the folder of the .mod file, where the preprocessor ran)
    extra = known ? [startswith(a, "-I") ? "-I" * joinpath(dirname(modfile), a[3:end]) : a for a in LAST_PREPROCESSOR_ARGUMENTS[][2]] : String[]
    !known && bvar_tests_macro_definitions(modfile) &&
        error("$what, but $modfile (or a file it includes) tests whether a macro variable is defined and the arguments of dynare (-D) are " *
              "not known (nopreprocessing)")
    return mktempdir() do folder
        name = basename(modfile)
        copy = joinpath(folder, name)
        cp(modfile, copy)
        chmod(copy, 0o644)
        try
            run_dynare(copy, String[name, "notmpterms", "-I" * dirname(modfile), extra...]; echo = false)
        catch e
            e isa DynarePreprocessorError || rethrow()
            error("$what, but this second run of the preprocessor failed.\n" * sprint(showerror, e))
        end
        functions = Vector{String}[]
        file(i) = joinpath(folder, "+" * splitext(name)[1], "shock_paths_$i.m")
        while isfile(file(length(functions) + 1))
            lines = (match(r"^exo_paths\(\d+,p,info_period\) = (.*);$", l) for l in eachline(file(length(functions) + 1)))
            push!(functions, [String(m.captures[1]) for m in lines if m !== nothing])
        end
        functions
    end
end

#
# The expressions
#

"""
    parse_shock_paths_expression(text)

An expression of the block as a Julia expression, to be evaluated by `evaluate_shock_paths_expression`. The numbers that Julia
reads in another way (`2.^x`, `1.5d3`) are rewritten first, and the dates of `learnt_in(...)` made strings.
"""
function parse_shock_paths_expression(text::AbstractString)
    s = replace(text, r"dates\('([^']*)'\)" => s"dates(\"\1\")")
    s = replace(s, r"(?<![\w.])(\d+\.?\d*|\.\d+)[dD]([-+]?\d+)" => s"\1e\2")
    s = replace(s, r"(?<![\w.])(\d+)\.(?![\w])" => s"\1.0")
    e = Meta.parse(s; raise = false)
    e isa Expr && e.head in (:error, :incomplete) && error("shock_paths: can't read the expression $text")
    return e
end

max_omitting_nan(a, b) = isnan(a) ? b : isnan(b) ? a : max(a, b)
min_omitting_nan(a, b) = isnan(a) ? b : isnan(b) ? a : min(a, b)
const SHOCK_PATHS_FUNCTIONS = Dict{Symbol,Function}(
    :+ => +, :- => -, :* => *, :/ => /, :^ => ^,
    :< => (a, b) -> Float64(a < b), :> => (a, b) -> Float64(a > b), :<= => (a, b) -> Float64(a <= b), :>= => (a, b) -> Float64(a >= b),
    :(==) => (a, b) -> Float64(a == b), :!= => (a, b) -> Float64(a != b),
    :exp => exp, :log => log, :ln => log, :log10 => log10, :sin => sin, :cos => cos, :tan => tan, :asin => asin, :acos => acos,
    :atan => atan, :sinh => sinh, :cosh => cosh, :tanh => tanh, :asinh => asinh, :acosh => acosh, :atanh => atanh, :sqrt => sqrt,
    :cbrt => cbrt, :abs => abs, :sign => sign, :max => max_omitting_nan, :min => min_omitting_nan,
    :normcdf => (x, μ, σ) -> cdf(Normal(μ, σ), x), :normpdf => (x, μ, σ) -> pdf(Normal(μ, σ), x),
    :erf => SpecialFunctions.erf, :erfc => SpecialFunctions.erfc)

"""
    evaluate_shock_paths_expression(expression, text, context, path_value) -> Float64

The value of an expression of the block: parameters at their current value, `initval.x` the current steady state (MATLAB's
`oo_.steady_state` and `oo_.exo_steady_state`), and `path_value(scope, name, lag)` for the other scopes, `scope` being `:self`,
`:prev` or the period of `learnt_in(...)`. An error where MATLAB would get a complex number.
"""
function evaluate_shock_paths_expression(expression, text::AbstractString, context::Context, path_value)
    unsupported(e) = error("shock_paths: $e can't be used in the expression $text")
    lag(e) = e isa Integer ? Int(e) : Meta.isexpr(e, :call, 2) && e.args[1] in (:-, :+) && e.args[2] isa Integer ?
             (e.args[1] == :- ? -Int(e.args[2]) : Int(e.args[2])) : unsupported(e)
    learnt(e) = e isa Integer ? Int(e) : Meta.isexpr(e, :call) && e.args[1] == :+ ?
                foldl(shift_date, e.args[3:end]; init = learnt(e.args[2])) :
                Meta.isexpr(e, :call, 2) && e.args[1] == :dates ? simulation_date(e.args[2]) : unsupported(e)
    function scoped(e::Expr, l::Int)
        scope, name = e.args[1], string(e.args[2].value)
        if scope == :initval
            symbol = context.symboltable[name]
            ss, xss = current_steady_state(context)
            return symbol.symboltype == Endogenous ? ss[symbol.orderintype] : xss[symbol.orderintype]
        elseif scope in (:self, :prev)
            return path_value(scope, name, l)
        elseif Meta.isexpr(scope, :call, 2) && scope.args[1] == :learnt_in
            return path_value(learnt(scope.args[2]), name, l)
        end
        return unsupported(e)
    end
    value(x::Real) = Float64(x)
    function value(s::Symbol)
        symbol = get(context.symboltable, string(s), nothing)
        !isnothing(symbol) && symbol.symboltype == Parameter && return context.work.params[symbol.orderintype]
        return s == :Inf ? Inf : s == :NaN ? NaN : unsupported(s)
    end
    function value(e::Expr)
        if e.head == :.
            return scoped(e, 0)
        elseif e.head == :comparison    # a < b < c: from left to right, as MATLAB
            return foldl((a, k) -> SHOCK_PATHS_FUNCTIONS[e.args[k]](a, value(e.args[k+1])), 2:2:length(e.args); init = value(e.args[1]))
        elseif e.head == :call
            f = e.args[1]
            Meta.isexpr(f, :.) && return length(e.args) == 2 ? scoped(f, lag(e.args[2])) : unsupported(e)
            f isa Symbol && haskey(SHOCK_PATHS_FUNCTIONS, f) ||
                error("shock_paths: the function $f, in the expression $text, is not supported by Dynare.jl (external functions can't be used in this block)")
            args = Float64[value(a) for a in e.args[2:end]]
            return f in (:+, :*) && length(args) > 2 ? foldl(SHOCK_PATHS_FUNCTIONS[f], args) : Float64(SHOCK_PATHS_FUNCTIONS[f](args...))
        end
        return unsupported(e)
    end
    value(e) = unsupported(e)
    try
        return value(expression)
    catch e
        e isa DomainError || rethrow()
        error("shock_paths: the value of the expression $text is not a real number")
    end
end

#
# The paths
#

"""
    evaluate_shock_paths!(paths, block, info, periods, first_period, context)

The entries of `block` in `paths` (exogenous variables x periods, the terminal condition last, x informational periods), as known in the
informational period `info`: from the period `info` on, period by period and in the order of the block, which is that of MATLAB's
evaluation function. The entries outside these periods are not used, as in MATLAB, with a warning here.
"""
function evaluate_shock_paths!(paths::Array{Float64,3}, block::ShockPathBlock, info::Int, periods::Int, first_period, context::Context)
    names = get_exogenous(context.symboltable)
    stop = periods + block.contains_endval
    index(p) = p === :end ? periods + 1 : pfwee_index(p, first_period)
    ranges = [index(e.first):index(e.last) for e in block.entries]
    for (e, r) in zip(block.entries, ranges)
        (first(r) < info || last(r) > stop) &&
            @warn "shock_paths: the value $(e.text) of $(names[e.exo_id]) is for periods $(first(r)) to $(last(r)) of the simulation: those outside $info to $periods are ignored, as in MATLAB Dynare"
    end
    for p in info:stop, (e, r) in zip(block.entries, ranges)
        p in r || continue
        function path_value(scope, name, lag)
            source = scope == :self ? info : scope == :prev ? info - 1 : pfwee_index(scope, first_period)
            1 <= source <= info ||
                error("shock_paths: the expression $(e.text) of $(names[e.exo_id]) refers to the information of period $source, which " *
                      (source < 1 ? "is before the first period" : "is not known in period $info"))
            1 <= p + lag <= periods + 1 ||
                error("shock_paths: the expression $(e.text) of $(names[e.exo_id]) refers in period $p to the value of $name in period $(p + lag), outside the simulation")
            return paths[context.symboltable[name].orderintype, p + lag, source]
        end
        paths[e.exo_id, p, info] = evaluate_shock_paths_expression(e.expression, e.text, context, path_value)
    end
    return paths
end

"""
    shock_paths_exo_simul!(exo_simul, context, periods, first_period) -> terminal values or nothing

The `shock_paths` blocks in `exo_simul` ((maximum_lag + periods + maximum_lead) x exogenous variables), for `perfect_foresight_setup`
(the end of make_ex_.m). With a period `end`, a permanent shock, the terminal condition too, which is returned (MATLAB's new
`oo_.exo_steady_state`).
"""
function shock_paths_exo_simul!(exo_simul::Matrix{Float64}, context::Context, periods::Int, first_period)
    blocks = shock_path_blocks(context)
    isempty(blocks) && return nothing
    m = context.models[1]
    ml, mlead = m.maximum_lag, m.maximum_lead
    all(b -> isequal(b.learnt_in, 1), blocks) ||
        error("perfect_foresight_setup: a shock_paths block with the option learnt_in can only be used with perfect_foresight_with_expectation_errors_setup")
    permanent = any(b -> b.contains_endval, blocks)
    permanent && mlead == 0 &&
        error("perfect_foresight_setup: the period end of the shock_paths block can't be used in a purely backward or static model, which has no terminal condition")
    paths = fill(NaN, m.exogenous_nbr, periods + 1, 1)
    paths[:, 1:periods, 1] .= transpose(exo_simul[ml .+ (1:periods), :])
    permanent && (paths[:, periods+1, 1] .= exo_simul[ml+periods+1, :])
    foreach(b -> evaluate_shock_paths!(paths, b, 1, periods, first_period, context), blocks)
    exo_simul[ml .+ (1:periods), :] .= transpose(paths[:, 1:periods, 1])
    permanent || return nothing
    terminal = paths[:, periods+1, 1]
    exo_simul[ml + periods .+ (1:mlead), :] .= transpose(terminal)
    return terminal
end

"""
    shock_paths_information(context, periods, first_period, exo_steady_state) -> (shocks_info, terminal_info)

`oo_.pfwee.shocks_info` and `terminal_info` from the `shock_paths` blocks, for `perfect_foresight_with_expectation_errors_setup`: in each
informational period, what was known in the one before, changed by the blocks learnt then (those with an integer `learnt_in`
first). MATLAB stops when both an integer and a date refer to the same informational period.
"""
function shock_paths_information(context::Context, periods::Int, first_period, exo_steady_state::Vector{Float64})
    blocks = shock_path_blocks(context)
    learnt = [pfwee_index(b.learnt_in, first_period) for b in blocks]
    any(l -> !(1 <= l <= periods), learnt) &&
        @warn "shock_paths: the blocks learnt outside the simulation (learnt_in = $(join(filter(l -> !(1 <= l <= periods), learnt), ", "))) are ignored, as in MATLAB Dynare"
    paths = fill(NaN, length(exo_steady_state), periods + 1, periods)
    for info in 1:periods
        paths[:, :, info] .= info == 1 ? exo_steady_state : view(paths, :, :, info - 1)
        for dates in (false, true), (b, l) in zip(blocks, learnt)
            l == info && isdate_period(b.learnt_in) == dates &&
                evaluate_shock_paths!(paths, b, info, periods, first_period, context)
        end
    end
    return paths[:, 1:periods, :], paths[:, periods+1, :]
end
