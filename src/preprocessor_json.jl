# Reading the JSON files of the Dynare preprocessor.
#
# The preprocessor (DynarePreprocessor_jll, and the 7.2 binary of MATLAB Dynare as well) writes
# invalid JSON in some cases. `read_preprocessor_json` parses a file strictly first; only when
# that fails, it applies the repairs below, each named after the case it fixes (the numbers are
# those of DYNARE_BUGS.md of pydynare, https://github.com/harry-jackson/pydynare, where these
# preprocessor bugs are catalogued), and parses again. If the repaired text still doesn't parse,
# the original error is raised, with the file name.
#
# The repairs act outside JSON strings only, except the one for backslashes (#303), which acts
# inside strings only. They are:
# - `json_inf` (#231): a bare `Inf` or `-Inf` value (`"mode_check.neighbourhood_size": Inf`,
#   `"dsge_var": Inf`), which MATLAB's driver reads as Inf: read as ±Inf (Float64).
# - `json_number` (#620): a number written as it was typed in the .mod file (`"mh_jscale": .3`,
#   `1.`, `01`): read as that number (an integer if it has neither a point nor an exponent).
# - `json_bound_expression` (#863): an `estimated_params_bounds` bound that is an expression,
#   written unquoted (`"lower_bound": (-0.5)`): read as the string of the expression, which
#   `estimated_params_bounds!` evaluates as for the bounds that the preprocessor writes quoted.
# - `json_bare_name` (#304): an option value that is the name of a MATLAB variable, written
#   unquoted (`"plot_shock_decomp.colormap": jet`): read as a string.
# - `json_backslash` (#303): a backslash in an equation tag written unescaped (`"name": "$\Delta c$"`):
#   in a string with a backslash that starts no JSON escape, every backslash is read as a
#   backslash (`\beta` too), except one before a quote. A tag whose only backslashes look like
#   JSON escapes (`"$\beta$"`) is valid JSON and is read as JSON says (a backspace): not repaired.
# - `json_planner_options` (#626): the options of `evaluate_planner_objective`, written before its statement instead of
#   in it (`, "options": {"ramsey.periods": 100}{"statementName": "evaluate_planner_objective"}`): moved into it.
# - `json_model_comparison` (#625): the models of `model_comparison`, written as repeated keys of one object without a
#   comma between a name and its prior (`{"name": "m1""prior": "0.5", "name": "m2""prior": "0.5"}`): read as a list of
#   objects, with the backslashes of a name taken as typed.
# - `json_matched_irfs` (#450): in `matched_irfs`, the closing brace of an element written before its last period
#   (`{"period1": 1, "period2": }4, "value": ...`), and in `matched_irfs_weights` the names of the shocks without their opening
#   quote (`"exo1": e", "endo2": ...`): the brace dropped, the quote added.
# - `json_shock_paths` (#409): in `shock_paths`, a quote after the last period of every value (`{"period1" :1, "period2" :2", "value": ...`,
#   `"period2" :"end"", "value": ...`): dropped. (The JSON of this block also lacks the lags of `prev.x(-1)` and `learnt_in(2).x(-1)`,
#   which no repair of the text can give: src/perfectforesight/shock_paths.jl, restore_shock_paths_lags.)
# Not repaired (the statements are not supported by Dynare.jl):
# `subsamples` (#621), `markov_switching` (#940); the parameter
# derivative files (#100, #104) and `dynamic.json`/`static.json` (#250) are not read by Dynare.jl.

# the strings that stand for ±Inf between the repair and the walk that restores them
const JSON_INF_SENTINEL = "\u0001Dynare.jl:Inf\u0001"
const JSON_MINUS_INF_SENTINEL = "\u0001Dynare.jl:-Inf\u0001"

const JSON_VALID_NUMBER = r"^-?(0|[1-9][0-9]*)(\.[0-9]+)?([eE][-+]?[0-9]+)?$"
const JSON_TYPED_NUMBER = r"^-?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][-+]?[0-9]+)?$"
# (the quotes of a key inside a JSON string are escaped, so this can't match there)
const JSON_PLANNER_OPTIONS =
    r",(\s*)\"options\"\s*:\s*(\{[^{}]*\})\s*\{\s*\"statementName\"\s*:\s*\"evaluate_planner_objective\"\s*\}"
const JSON_MODEL_COMPARISON = r"\"filename_list\"\s*:\s*\{((?:[\s,]*\"name\"\s*:\s*\"[^\"]*\"\s*\"prior\"\s*:\s*\"[^\"]*\")+)\s*\}"
const JSON_MODEL_AND_PRIOR = r"\"name\"\s*:\s*\"([^\"]*)\"\s*\"prior\"\s*:\s*\"([^\"]*)\""
const JSON_MATCHED_IRFS_PERIOD = r"(\"period1\"\s*:\s*-?[0-9]+\s*,\s*\"period2\"\s*:\s*)\}\s*(-?[0-9]+)"
const JSON_MATCHED_IRFS_SHOCK = r"(\"exo[12]\"\s*:\s*)([A-Za-z_][A-Za-z_0-9]*)\"(\s*,\s*\"(?:endo2|weight)\"\s*:)"
const JSON_SHOCK_PATHS_PERIOD = r"(\"period2\"\s*:\s*(?:-?[0-9]+|\"[^\"]*\"))\"(\s*,\s*\"value\"\s*:)"
const JSON_BARE_NAME = r"^[A-Za-z_][A-Za-z_0-9]*$"

"""
    read_preprocessor_json(file) -> Dict{String, Any}

The content of a JSON file written by the Dynare preprocessor (`<model>/model/json/modfile.json`).
Strict parse first; if it fails, the documented repairs of the preprocessor's invalid JSON
(`src/preprocessor_json.jl`), then a second parse; if that fails too, the first error.
"""
function read_preprocessor_json(file::AbstractString)
    text = read(file, String)
    return parse_preprocessor_json(text; file = file)
end

function parse_preprocessor_json(text::AbstractString; file::AbstractString = "")
    first_error = try
        return JSON.parse(text, dicttype = Dict{String, Any})
    catch e
        e
    end
    repaired, repairs = try
        repair_preprocessor_json(String(text))
    catch
        (nothing, String[])
    end
    if repaired !== nothing && !isempty(repairs)
        value = try
            JSON.parse(repaired, dicttype = Dict{String, Any})
        catch
            nothing
        end
        if value !== nothing
            @debug "$(file): the preprocessor's JSON was repaired ($(join(unique(repairs), ", ")))"
            return restore_json_inf(value)
        end
    end
    msg = "the Dynare preprocessor wrote invalid JSON" * (isempty(file) ? "" : " in $file") *
          " that Dynare.jl can't repair (the statements subsamples " *
          "and markov_switching are " *
          "known to cause it): " * first(sprint(showerror, first_error), 600)
    error(msg)
end

"""
    repair_preprocessor_json(text) -> (repaired_text, repairs)

Applies the repairs listed in `src/preprocessor_json.jl` to the text of a preprocessor JSON
file; `repairs` names the repairs that changed something (empty: nothing to repair).
"""
function repair_preprocessor_json(text::String)
    repairs = String[]
    if occursin(JSON_PLANNER_OPTIONS, text)
        text = replace(text, JSON_PLANNER_OPTIONS =>
                             s"\1{\"statementName\": \"evaluate_planner_objective\", \"options\": \2}")
        push!(repairs, "json_planner_options (#626)")
    end
    if occursin(JSON_MODEL_COMPARISON, text)
        text = replace(text, JSON_MODEL_COMPARISON => json_model_list)
        push!(repairs, "json_model_comparison (#625)")
    end
    if occursin(JSON_MATCHED_IRFS_PERIOD, text) || occursin(JSON_MATCHED_IRFS_SHOCK, text)
        text = replace(text, JSON_MATCHED_IRFS_PERIOD => s"\1\2")
        text = replace(text, JSON_MATCHED_IRFS_SHOCK => s"\1\"\2\"\3")
        push!(repairs, "json_matched_irfs (#450)")
    end
    if occursin(JSON_SHOCK_PATHS_PERIOD, text)
        text = replace(text, JSON_SHOCK_PATHS_PERIOD => s"\1\2")
        push!(repairs, "json_shock_paths (#409)")
    end
    bytes = codeunits(text)
    n = length(bytes)
    out = IOBuffer()
    last_key = ""          # the last string seen outside a value: the key of the next value
    i = 1
    while i <= n
        b = bytes[i]
        if b == UInt8('"')
            # a string. One with a backslash that starts no JSON escape (#303: `\D` in
            # "$\Delta c$") was written without escaping: all its backslashes are taken literally
            # (also those of `\b`, `\n`, `\t`, ...: `\beta`), except before a quote
            j = i + 1
            raw = false
            while j <= n && bytes[j] != UInt8('"')
                if bytes[j] == UInt8('\\')
                    (j < n && bytes[j+1] in codeunits("\"\\/bfnrtu")) || (raw = true)
                    j += 2
                    continue
                end
                j += 1
            end
            stop = min(j, n + 1)
            write(out, b)
            start = i + 1
            k = start
            while k < stop
                if raw && bytes[k] == UInt8('\\') && !(k + 1 <= n && bytes[k+1] == UInt8('"'))
                    write(out, UInt8('\\'), UInt8('\\'))
                    k += 1
                elseif bytes[k] == UInt8('\\') && k + 1 <= n
                    write(out, bytes[k], bytes[k+1])
                    k += 2
                else
                    write(out, bytes[k])
                    k += 1
                end
            end
            raw && push!(repairs, "json_backslash (#303)")
            j = stop
            j <= n && write(out, bytes[j])
            last_key = String(bytes[start:min(j - 1, n)])
            i = j + 1
        elseif b == UInt8(':') || b == UInt8('[') || b == UInt8(',')
            write(out, b)
            i += 1
            # leading blanks of the value
            while i <= n && bytes[i] in (UInt8(' '), UInt8('\t'), UInt8('\n'), UInt8('\r'))
                write(out, bytes[i])
                i += 1
            end
            i > n && break
            c = bytes[i]
            (c == UInt8('"') || c == UInt8('{') || c == UInt8('[') || c == UInt8(']') || c == UInt8('}')) && continue
            # a bare value: up to a comma, '}' or ']' outside parentheses
            j = i
            depth = 0
            while j <= n
                d = bytes[j]
                d == UInt8('"') && break
                if d == UInt8('(')
                    depth += 1
                elseif d == UInt8(')')
                    depth -= 1
                elseif depth <= 0 && (d == UInt8(',') || d == UInt8('}') || d == UInt8(']'))
                    break
                end
                j += 1
            end
            raw = String(bytes[i:j-1])
            value = rstrip(raw)
            trailing = raw[ncodeunits(value)+1:end]
            repaired, repair = repair_json_value(value, b == UInt8(':') ? last_key : "")
            repair === nothing || push!(repairs, repair)
            print(out, repaired, trailing)
            i = j
        else
            write(out, b)
            i += 1
        end
    end
    return String(take!(out)), repairs
end

# the "filename_list" of a model_comparison statement as a list of {"name": ..., "prior": ...}
json_model_list(object::AbstractString) =
    "\"filename_list\": [" * join(("{\"name\": $(json_quote(m[1])), \"prior\": $(json_quote(m[2]))}"
                                   for m in eachmatch(JSON_MODEL_AND_PRIOR, object)), ", ") * "]"

# a bare value (outside strings) and the key it belongs to -> (text to write, repair or nothing)
function repair_json_value(value::AbstractString, key::AbstractString)
    (isempty(value) || value in ("true", "false", "null") || occursin(JSON_VALID_NUMBER, value)) &&
        return value, nothing
    value == "Inf" && return "\"\\u0001Dynare.jl:Inf\\u0001\"", "json_inf (#231)"
    value == "-Inf" && return "\"\\u0001Dynare.jl:-Inf\\u0001\"", "json_inf (#231)"
    if occursin(JSON_TYPED_NUMBER, value)
        if occursin(r"[.eE]", value)
            return string(parse(Float64, value)), "json_number (#620)"
        else
            return string(parse(Int, value)), "json_number (#620)"
        end
    end
    if key in ("lower_bound", "upper_bound")
        return json_quote(value), "json_bound_expression (#863)"
    end
    occursin(JSON_BARE_NAME, value) && return json_quote(value), "json_bare_name (#304)"
    return value, nothing
end

json_quote(s::AbstractString) = "\"" * replace(s, "\\" => "\\\\", "\"" => "\\\"") * "\""

restore_json_inf(x) = x
restore_json_inf(x::AbstractString) =
    x == JSON_INF_SENTINEL ? Inf : x == JSON_MINUS_INF_SENTINEL ? -Inf : x
function restore_json_inf(x::AbstractDict)
    for (k, v) in x
        x[k] = restore_json_inf(v)
    end
    return x
end
function restore_json_inf(x::AbstractVector)
    if any(v -> v isa AbstractString && (v == JSON_INF_SENTINEL || v == JSON_MINUS_INF_SENTINEL), x)
        x = Any[x...]
    end
    for k in eachindex(x)
        x[k] = restore_json_inf(x[k])
    end
    return x
end
