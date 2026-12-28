# The commands `model_info` and `model_diagnostics`. Ported from matlab/model_info.m, matlab/model_diagnostics.m,
# matlab/display_problematic_vars_Jacobian.m, matlab/subst_auxvar.m, matlab/get_equation_name_by_number.m,
# matlab/test_for_deep_parameters_calibration.m, matlab/utilities/general/compute_nullspace.m and the messages in debug mode of
# matlab/evaluate_steady_state.m and matlab/optimization/dynare_solve.m (Dynare 7.2), Copyright (C) Dynare Team, GPL-3.
# Parity test: test/parity/model_info.

#############################################################################################
# The block decomposition of the preprocessor
#############################################################################################

"""
    ModelBlock

A block of the preprocessor's block decomposition (MATLAB's `M_.block_structure.block(b)` and
`M_.block_structure_stat.block(b)`): `type` (`Simulation_Type`, 1 to 8), `equations` and `variables`, in the order in which they
are solved; the first `recursive` ones are evaluated, the others are solved for.
"""
struct ModelBlock
    type::Int
    equations::Vector{Int}
    variables::Vector{Int}
    recursive::Int
end

# the texts of model_info.m (Sym_type), with their trailing blanks; 1 to 8 are CommonEnums.hh's BlockSimulationType
const BLOCK_TYPE_NAMES = ("EVALUATE FORWARD            ", "EVALUATE BACKWARD            ", "SOLVE FORWARD SIMPLE        ",
                          "SOLVE BACKWARD SIMPLE        ", "SOLVE TWO BOUNDARIES SIMPLE  ", "SOLVE FORWARD COMPLETE      ",
                          "SOLVE BACKWARD COMPLETE      ", "SOLVE TWO BOUNDARIES COMPLETE")

"""
    read_block_bytecode(file) -> Vector{ModelBlock}

The block decomposition in a file `<model>/model/bytecode/block/{static,dynamic}.cod`. With `language=julia` the preprocessor
writes the decomposition neither in `modfile.json` nor in the Julia files (in MATLAB mode it is in the driver), but it writes the
bytecode of the block-decomposed model, whose instructions name the equations and the variables of each block. The format is
that of the preprocessor's `src/Bytecode.hh` and of `ModelTree::writeBlockBytecodeHelper` (`src/ModelTree.hh`), the same in the
pinned build and in Dynare 7.2:

- `FBEGINBLOCK` gives the type of the block and its first variables and equations, as many as it solves for (all of them when none
  is recursive);
- each equation of the block starts with `FNUMEXPR` (`ModelEquation`, number of the equation), in the order of the block; an
  evaluated one ends with the store of its variable (`FSTPV`, `FSTPSV`);
- the derivatives (`FNUMEXPR`, `FirstEndoDerivative`, equation, variable, lag) are sorted by equation, then by the position of
  the variable in the block, and their column (`FSTPG2`) increases with that position at a given lag: this orders the variables
  solved for in a block that has recursive ones (which appear in the derivatives with a lag or a lead), after those that
  `FBEGINBLOCK` gives.

A file that doesn't have this form raises an error.
"""
function read_block_bytecode(file::AbstractString)
    data = read(file)
    unreadable(why) = error("model_info: the block decomposition can't be read from $file ($why): the preprocessor that wrote it " *
                            "has another bytecode format than the one of Dynare 7.2")
    pos = 0
    int(offset) = (pos + offset + 4 <= length(data) || unreadable("truncated file");
                   Int(ltoh(reinterpret(Int32, data[pos+offset+1:pos+offset+4])[1])))
    blocks = ModelBlock[]
    type = nsolved = 0
    head_equations, head_variables = Int[], Int[]    # of FBEGINBLOCK
    equations, stored = Int[], Int[]                 # of the ModelEquation instructions; the variable an equation stores, or 0
    derivatives = Tuple{Int,Int,Int,Int}[]           # equation, variable, lag, column
    current = (0, 0, 0)
    in_equation = finished = false
    while !finished
        tag = int(0)
        0 <= tag < length(BYTECODE_SIZES) || unreadable("unknown instruction $tag")
        size = BYTECODE_SIZES[tag+1]
        if tag == 26          # FBEGINBLOCK
            nsolved, type = int(4), int(8)
            (1 <= type <= 8 && nsolved >= 0) || unreadable("block of type $type")
            head_variables = [int(12 + 8k) + 1 for k in 0:nsolved-1]
            head_equations = [int(16 + 8k) + 1 for k in 0:nsolved-1]
            size = 12 + 8nsolved + (type in (5, 6, 7, 8) ? 5 : 0)
            size += 12 + 4*(int(size + 4) + int(size + 8))
            equations, stored, derivatives = Int[], Int[], Tuple{Int,Int,Int,Int}[]
            in_equation = false
        elseif tag == 30      # FNUMEXPR
            in_equation = int(4) == 1
            if in_equation
                push!(equations, int(8) + 1)
                push!(stored, 0)
            elseif int(4) == 2
                current = (int(8) + 1, int(12) + 1, int(16))
            end
        elseif tag in (15, 16) && in_equation && int(4) == 0   # FSTPV, FSTPSV of an endogenous variable
            stored[end] = int(8) + 1
        elseif tag == 20      # FSTPG2
            push!(derivatives, (current..., int(8)))
        elseif tag == 28      # FENDEQU
            in_equation = false
        elseif tag == 27      # FENDBLOCK
            recursive = count(!=(0), stored)
            all(!=(0), view(stored, 1:recursive)) || unreadable("evaluated equations after solved ones")
            variables = recursive == length(equations) ? stored :
                recursive == 0 ? head_variables :
                vcat(stored[1:recursive], order_block_variables(filter(d -> !(d[2] in stored), derivatives), filter(!in(stored), head_variables), unreadable))
            length(variables) == length(equations) || unreadable("$(length(equations)) equations and $(length(variables)) variables in a block")
            recursive == 0 && head_equations != equations && unreadable("the equations of a block differ")
            push!(blocks, ModelBlock(type, equations, variables, recursive))
        elseif tag == 31      # FCALL: 8 integers, two strings with their length and a final zero
            size = 32
            for _ in 1:2
                size += 4 + int(size) + 1
            end
        elseif tag == 29      # FEND
            finished = true
        end
        pos += size
    end
    pos == length(data) || unreadable("data after the end")
    for x in (reduce(vcat, (b.equations for b in blocks); init = Int[]), reduce(vcat, (b.variables for b in blocks); init = Int[]))
        sort(x) == 1:length(x) || unreadable("an equation or a variable is missing or in two blocks")
    end
    return blocks
end

# sizes in bytes of the instructions of Bytecode.hh, in the order of its enumeration Tag (0: FBEGINBLOCK, FCALL)
const BYTECODE_SIZES = (4, 16, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 16, 12, 12, 16, 12, 8, 8, 4, 12, 8, 8, 8, 8, 8, 0, 4, 4, 4, 20, 0,
                        8, 8, 12, 12, 16, 16)

# the variables that a block solves for, in the order of the block, from its derivatives and from the first ones, which FBEGINBLOCK
# gives (see read_block_bytecode)
function order_block_variables(derivatives, first_variables, unreadable)
    variables = unique(vcat(first_variables, [d[2] for d in derivatives]))
    after = Dict(v => Set{Int}() for v in variables)
    # chains of variables whose positions increase: the variables of an equation as they are written, those of a lag by column
    chains = [unique(d[2] for d in derivatives if d[1] == eq) for eq in unique(d[1] for d in derivatives)]
    for lag in unique(d[3] for d in derivatives)
        push!(chains, unique(d[2] for d in sort!([d for d in derivatives if d[3] == lag], by = d -> d[4])))
    end
    push!(chains, first_variables)
    isempty(first_variables) || append!(chains, [[first_variables[end], v] for v in variables if !(v in first_variables)])
    for chain in chains, k in 2:length(chain)
        push!(after[chain[k]], chain[k-1])
    end
    ordered = Int[]
    while length(ordered) < length(variables)
        next = [v for v in variables if !(v in ordered) && all(in(ordered), after[v])]
        length(next) == 1 || unreadable("the order of the variables in a block is not determined")
        push!(ordered, next[1])
    end
    return ordered
end

"""
    model_blocks(context, which) -> Vector{ModelBlock} or nothing

The preprocessor's block decomposition of the `:static` or `:dynamic` model (MATLAB's `M_.block_structure_stat` and
`M_.block_structure`), as the binary that preprocessed the `.mod` file made it; `nothing` when there is none (the model has no
normalization, or the option `no_static`). See [`read_block_bytecode`](@ref).
"""
function model_blocks(context::Context, which::Symbol)
    which in (:static, :dynamic) || error("model_blocks: the second argument is :static or :dynamic")
    m = context.models[1]
    n = m.endogenous_nbr
    # no_static, and discretionary_policy (fewer equations than variables: never decomposed)
    which === :static && length(m.static_g1_sparse_colptr) != n + 1 && return nothing
    equation_nbr(context) == n || return nothing
    folder = joinpath(context.modfileinfo.modfilepath, "model", "bytecode")
    whole, file = joinpath(folder, "$which.cod"), joinpath(folder, "block", "$which.cod")
    isfile(whole) ||
        error("model_info: the block decomposition of the $which model is not available: the preprocessor's bytecode file $whole, " *
              "written with the model's other files, is missing (run the .mod file again)")
    # the file of the whole model is written just before the one of the blocks: an older file is that of an earlier run
    (isfile(file) && mtime(file) >= mtime(whole)) || return nothing
    blocks = read_block_bytecode(file)
    sum(length(b.equations) for b in blocks; init = 0) == n ||
        error("model_info: $file is not that of this model: run the .mod file again")
    return blocks
end

#############################################################################################
# model_info
#############################################################################################

"""
    ModelInfoResults

What the last `model_info` command found (MATLAB stores nothing): `states` (variables with a lag), `forward` (with a lead) and
`purely_static`, by index, for `model_info` without option; `which` (`:static`, `:dynamic`, or `:none`) and `blocks` with
`block_static` or `block_dynamic` (`nothing` when the preprocessor made no decomposition); `text`, what the command printed.
"""
struct ModelInfoResults
    states::Vector{Int}
    forward::Vector{Int}
    purely_static::Vector{Int}
    which::Symbol
    blocks::Union{Nothing,Vector{ModelBlock}}
    text::String
end

"""
    model_info!(context, field)

`model_info` command (matlab/model_info.m, Dynare 7.2). Without option: the variables that appear with a lag, with a lead, and with
neither. `block_static`, `block_dynamic`: the block decomposition of the static or dynamic model and the equations in which each
variable appears; with `incidence`, also the incidence matrix, in the order of the model and in that of the blocks. As in MATLAB,
`incidence` needs one of the other two options, which exclude each other. The result is in `context.workspaces[:model_info]`
([`ModelInfoResults`](@ref)).

The blocks are those of the preprocessor binary in use (see [`model_blocks`](@ref)), which are not always those of another build.

Names of auxiliary variables: where `subst_auxvar.m` stops with an error or prints something else than the variable, Dynare.jl
prints the variable (see [`auxiliary_variable_name`](@ref)).
"""
function model_info!(context::Context, field::Dict{String,Any} = Dict{String,Any}())
    options = Dict("block_dynamic" => false, "block_static" => false, "incidence" => false)
    for (k, v) in pairs(get(field, "options", Dict{String,Any}()))
        haskey(options, k) || error("model_info: option $k is not supported by Dynare.jl")
        options[k] = v == true
    end
    dynamic, static, incidence = options["block_dynamic"], options["block_static"], options["incidence"]
    dynamic && static && error("model_info: block_dynamic and block_static cannot be used simultaneously.")
    incidence && !(dynamic || static) &&
        error("model_info: the incidence option requires either block_dynamic or block_static to be specified.")
    io = IOBuffer()
    title = "\nInformation about $(basename(context.modfileinfo.modfilepath)) ($(static ? "static" : "dynamic") model)\n"
    print(io, title)
    states = forward = purely_static = Int[]
    blocks = nothing
    if dynamic || static
        blocks = model_blocks(context, static ? :static : :dynamic)
        if blocks === nothing
            print(io, "\nmodel_info: block information not present; skipping display.\n")
        else
            println(io, "="^length(title))
            display_blocks(io, context, blocks, static)
            incidence && display_incidence(io, context, blocks, static)
        end
    else
        (; states, forward, purely_static) = lead_lag_classes(context)
        display_lead_lag_classes(io, context, states, forward, purely_static)
    end
    text = String(take!(io))
    print(text)
    res = ModelInfoResults(states, forward, purely_static, static ? :static : dynamic ? :dynamic : :none, blocks, text)
    context.workspaces[:model_info] = res
    return res
end

# the variables with a lag and with a lead (rows of M_.lead_lag_incidence), and the others
function lead_lag_classes(context::Context)
    n = context.models[1].endogenous_nbr
    (; lli, nlag, nlead) = preprocessor_facts(context)
    states = nlag == 0 ? Int[] : findall(v -> v[1] != 0, lli)
    forward = nlead == 0 ? Int[] : findall(v -> v[nlag+2] != 0, lli)
    return (states = states, forward = forward, purely_static = setdiff(1:n, states, forward), current = findall(v -> v[nlag+1] != 0, lli))
end

# what the two commands read in the preprocessor's JSON file, once for a context: the tags `name` of the equations (an empty string
# without one, as get_equation_name_by_number.m), M_.lead_lag_incidence (by variable), M_.maximum_endo_lag, M_.maximum_endo_lead
function preprocessor_facts(context::Context)
    return get!(context.workspaces, :preprocessor_facts) do
        json = parseJSON(context.modfileinfo.modfilepath)
        info = json["model_info"]
        names = map(json["model"]) do equation
            tags = get(equation, "tags", nothing)
            tags isa AbstractDict ? string(get(tags, "name", "")) : ""
        end
        (equation_names = Vector{String}(names), lli = [Vector{Int}(v) for v in info["lead_lag_incidence"]],
         nlag = Int(info["maximum_endo_lag"]), nlead = Int(info["maximum_endo_lead"]))
    end::@NamedTuple{equation_names::Vector{String}, lli::Vector{Vector{Int}}, nlag::Int, nlead::Int}
end

function display_lead_lag_classes(io::IO, context::Context, states, forward, purely_static)
    m = context.models[1]
    names = get_endogenous(context.symboltable)
    function print_line(i, lead_lag)
        if i <= m.original_endogenous_nbr
            println(io, names[i], lead_lag == 0 ? "" : "($lead_lag)")
        else
            aux = auxiliary_variable(m, i)
            expression = get(aux, "orig_expr", "")
            println(io, auxiliary_variable_name(context, aux, lead_lag),
                    isempty(expression) ? "" : " (original expression $expression) ")
        end
    end
    (; nlag, nlead) = preprocessor_facts(context)
    if nlag != 0
        println(io, "\nThe following variables appear with a lag and are therefore states:")
        foreach(i -> print_line(i, -1), states)
    end
    if nlead != 0
        println(io, "\nThe following variables appear with a lead and are therefore forward-looking variables:")
        foreach(i -> print_line(i, 1), forward)
    end
    if !isempty(purely_static)
        println(io, "\nThe following variables do not appear with a lead or lag and are therefore purely static variables:")
        foreach(i -> print_line(i, 0), purely_static)
    end
    println(io)
end

function auxiliary_variable(m::Model, i::Int)
    k = findfirst(a -> a["endo_index"] == i, m.auxiliary_variables)
    k === nothing && error("Could not find aux var: number $i")
    return m.auxiliary_variables[k]
end

"""
    auxiliary_variable_name(context, aux, lead_lag)

How an auxiliary variable (an entry of the preprocessor's table) at a lead or lag of `lead_lag` periods is shown to the user (port
of matlab/subst_auxvar.m, Dynare 7.2; `lead_lag = 0`: its empty argument, which prints `()`). Differences from MATLAB, which
prints a wrong name or stops there:

- a lagged shock (type 3): the auxiliary variable of `e(-k)` with a lag is `e(-k-1)`. MATLAB takes one lag too many for the first
  one (its `orig_lead_lag` is 0: `e(-1)` in the model is shown as `e(-2)`);
- the lag or the lead of a `diff` (types 9 and 11): MATLAB takes the number of a variable (`orig_index`) for a position in the table of
  the auxiliary variables, so it prints characters that are not a name, or stops (for a lead, on an undefined variable too);
- the `diff` of an expression (type 8 without `orig_index`): the expression; MATLAB prints `diff(`;
- a type that MATLAB refuses (`diff` of `log`, `exp`, ..., type 10; PAC): the original expression.
"""
function auxiliary_variable_name(context::Context, aux::AbstractDict, lead_lag::Int)
    names = get_endogenous(context.symboltable)
    type = aux["type"]::Int
    name = names[aux["endo_index"]::Int]
    expression = string(get(aux, "orig_expr", name))
    at(k) = lead_lag == 0 ? "()" : "($(k + lead_lag))"
    if type == 0                # lead of an endogenous variable
        return name * at(0)
    elseif type == 1            # lag of an endogenous variable
        return names[aux["orig_index"]] * at(aux["orig_lead_lag"]::Int)
    elseif type == 2            # lead of a shock
        return expression * "(+1)"
    elseif type == 3            # lag of a shock
        return get_exogenous(context.symboltable)[aux["orig_index"]] * at(aux["orig_lead_lag"]::Int)
    elseif type == 4            # expectation
        return expression
    elseif type in (5, 6)       # differentiate_forward_vars, Lagrange multipliers
        return lead_lag == 0 ? name : name * at(0)
    elseif type == 7            # log of a variable
        return "log($(names[aux["orig_index"]])$(at(0)))"
    elseif type == 8            # diff
        return haskey(aux, "orig_index") ? "diff($(names[aux["orig_index"]]))" : expression
    elseif type in (9, 11)      # lag or lead of a diff: the chain of auxiliary variables back to the diff
        periods, root = 0, aux
        while root["type"] == type
            periods += 1
            root = auxiliary_variable(context.models[1], root["orig_index"]::Int)
        end
        haskey(root, "orig_index") || return expression
        return "diff($(names[root["orig_index"]])($(type == 9 ? -periods : periods)))"
    else
        return expression
    end
end

function equation_name(context::Context, i::Int)
    names = preprocessor_facts(context).equation_names
    return i <= length(names) ? names[i] : ""
end

# the nonzero elements (equation, variable) of the static Jacobian, or of the dynamic one at each lag: M_.block_structure_stat.incidence,
# M_.block_structure.incidence (sorted by variable, then by equation, as the tables show them)
function incidence_lists(context::Context, static::Bool)
    m = context.models[1]
    n = m.endogenous_nbr
    elements(colptr, rowval, first_column) =
        [(rowval[k], j) for j in 1:n for k in colptr[first_column+j]:colptr[first_column+j+1]-1]
    static && return [0 => elements(m.static_g1_sparse_colptr, m.static_g1_sparse_rowval, 0)]
    (; nlag, nlead) = preprocessor_facts(context)
    return [lag => elements(m.dynamic_g1_sparse_colptr, m.dynamic_g1_sparse_rowval, (lag + 1)*n)
            for lag in -nlag:nlead]
end

function display_blocks(io::IO, context::Context, blocks::Vector{ModelBlock}, static::Bool)
    names = get_endogenous(context.symboltable)
    line = "="^128
    println(io, "The model has $(length(names)) equations and is decomposed into $(length(blocks)) blocks as follows:")
    println(io, line)
    @printf(io, "| %10s | %10s | %30s | %31s | %31s |\n", "Block no", "Size", "Block Type", "Equation", "Dependent variable")
    println(io, "|============|============|================================|=================================|=================================|")
    for (b, block) in enumerate(blocks)
        b > 1 && println(io, "|------------|------------|--------------------------------|---------------------------------|---------------------------------|")
        for (k, (i, j)) in enumerate(zip(block.equations, block.variables))
            head = k == 1 ? (string(b), string(length(block.equations)), BLOCK_TYPE_NAMES[block.type]) : ("", "", "")
            @printf(io, "| %10s | %10s | %30s | %-6d %24s | %-6d %24s |\n", head..., i, equation_name(context, i), j, names[j])
        end
    end
    println(io, line)
    println(io)
    for (lag, elements) in incidence_lists(context, static)
        if static
            print(io, rpad("The variable", 30), " is used contemporaneously in the following equations:")
        elseif lag == 0
            print(io, rpad("The variable", 30), " is used in the following equations contemporaneously")
        elseif lag < 0
            print(io, rpad("The variable", 30), " is used in the following equations with lag  ", -lag)
        else
            print(io, rpad("The variable", 30), " is used in equations with lead  ", lag)
        end
        last = 0
        for (i, j) in elements
            j != last && print(io, "\n", rpad(names[j], 30))
            print(io, " ", lpad(i, 5))
            last = j
        end
        print(io, "\n\n")
    end
end

# the gross and the reordered incidence matrices of model_info.m
function display_incidence(io::IO, context::Context, blocks::Vector{ModelBlock}, static::Bool)
    names = get_endogenous(context.symboltable)
    n = length(names)
    states = Set(lead_lag_classes(context).states)
    height = maximum(length, names)
    margin = " "^(n == 1 ? 0 : ceil(Int, log10(n)))
    elements = [e for (_, list) in incidence_lists(context, static) for e in list]
    function display_matrix(equations, variables, bars)
        row_of, column_of = invperm(equations), invperm(variables)
        cells = fill(' ', n, 3(n - 1) + 1)
        for (i, j) in elements
            cells[row_of[i], 3(column_of[j] - 1) + 1] = j in states ? 'X' : '1'
        end
        # a bar before the first variable of a block, down to its first equation
        for k in bars
            cells[1:k-1, 3(k - 1) - 1] .= '|'
        end
        for h in 1:height
            print(io, margin)
            for (k, j) in enumerate(variables)
                print(io, k in bars ? '|' : ' ', ' ', h <= length(names[j]) ? names[j][nextind(names[j], 0, h)] : ' ')
            end
            println(io)
        end
        println(io)
        width = maximum(ndigits, equations)
        for i in 1:n
            println(io, lpad(equations[i], width), "  ", String(cells[i, :]))
        end
    end
    legend() = println(io, "\n1: non-null element, X: non-null element related to a state variable")
    println(io, "\nGross incidence matrix\n=======================")
    display_matrix(collect(1:n), collect(1:n), Int[])
    legend()
    println(io, "\nReordered incidence matrix\n==========================")
    display_matrix(reduce(vcat, (b.equations for b in blocks)), reduce(vcat, (b.variables for b in blocks)),
                   cumsum([length(b.variables) for b in blocks])[1:end-1] .+ 1)
    legend()
end

#############################################################################################
# model_diagnostics
#############################################################################################

"""
    SingularityReport

A singular Jacobian found by `model_diagnostics`: its `rank`, the number of collinear relationships (`deficiency`), and the variables
(names) and equations (numbers) of each relation, from a basis of the null space of the matrix and of its transpose
(`variables` is empty for the whole dynamic Jacobian, where only the equations are looked at).
"""
struct SingularityReport
    rank::Int
    deficiency::Int
    variables::Vector{Vector{String}}
    equations::Vector{Vector{Int}}
end

"""
    ModelDiagnosticsResults

What the last `model_diagnostics` command found (MATLAB stores nothing): `problem`, whether it found one; `info`, 0 or MATLAB's code
of the failure of the steady state; `steady_state`; `absent`, the variables that don't appear in the current period; `static`,
`dynamic` and `contemporaneous`, the singular Jacobians ([`SingularityReport`](@ref), one per block for the static model with
`block = true`); `unit_root`, whether the static singularity comes with an eigenvalue of modulus 1; `not_finite` and `complex`, the
elements (equation, column) of the `static` and `dynamic` Jacobians that are Inf or NaN, or complex; `hessian`, whether the
Hessian has an Inf or NaN; `text`, what the command printed.
"""
Base.@kwdef mutable struct ModelDiagnosticsResults
    problem::Bool = false
    info::Int = 0
    steady_state::Vector{Float64} = Float64[]
    absent::Vector{String} = String[]
    static::Vector{SingularityReport} = SingularityReport[]
    dynamic::Vector{SingularityReport} = SingularityReport[]
    contemporaneous::Vector{SingularityReport} = SingularityReport[]
    unit_root::Bool = false
    not_finite::Dict{Symbol,Vector{Tuple{Int,Int}}} = Dict{Symbol,Vector{Tuple{Int,Int}}}()
    complex::Dict{Symbol,Vector{Tuple{Int,Int}}} = Dict{Symbol,Vector{Tuple{Int,Int}}}()
    hessian::Bool = false
    text::String = ""
end

const DIAGNOSTICS_LINE = "="^80

"""
    model_diagnostics!(context, field = Dict(); block = false)

`model_diagnostics` command (matlab/model_diagnostics.m, Dynare 7.2): looks for common problems of the model at the steady state (computed
again from its current value, as `check` does): variables that never appear in the current period, parameters without a value,
instruments of `ramsey_model`, a steady state that can't be computed, Inf, NaN or imaginary parts in the Jacobians of the
static and dynamic models and in the Hessian, and singular Jacobians, with the variables and the equations of each collinear
relation. Prints as MATLAB; the result is in `context.workspaces[:model_diagnostics]` ([`ModelDiagnosticsResults`](@ref)).

`block = true` checks the static Jacobian block by block, as MATLAB does after `model(block)`. The preprocessor's Julia output
doesn't tell whether the model block has that option, so the command itself always checks the whole Jacobian: the same
singularities, shown with all their variables and equations.
"""
function model_diagnostics!(context::Context, field::Dict{String,Any} = Dict{String,Any}(); block::Bool = false)
    for k in keys(get(field, "options", Dict{String,Any}()))
        error("model_diagnostics: option $k is not supported by Dynare.jl")
    end
    steadystate_flag(context) == 1 && external_steadystate_file_error(context)
    length(context.models[1].static_g1_sparse_colptr) == context.models[1].endogenous_nbr + 1 ||
        error("model_diagnostics: the model has no static model (option no_static of the model block)")
    ensure_model_functions!(context)
    io = IOBuffer()
    res = ModelDiagnosticsResults()
    try
        diagnose_model!(res, io, context, block)
        res.problem || println(io, "MODEL_DIAGNOSTICS:  No obvious problems with this mod-file were detected.")
    finally
        # what was found before an error is printed too
        res.text = String(take!(io))
        print(res.text)
    end
    context.workspaces[:model_diagnostics] = res
    return res
end

function diagnose_model!(res::ModelDiagnosticsResults, io::IO, context::Context, block::Bool)
    m = context.models[1]
    n = m.endogenous_nbr
    names = get_endogenous(context.symboltable)
    context.modfileinfo.has_ramsey_model && diagnose_instruments(io, context)
    # variables missing in the current period
    absent = setdiff(1:n, lead_lag_classes(context).current)
    if !isempty(absent)
        res.problem = true
        res.absent = names[absent]
        println(io, "MODEL_DIAGNOSTICS: The following endogenous variables aren't present at the current period in the model:")
        foreach(v -> println(io, v), res.absent)
    end
    # parameters without a value
    params = copy(context.work.params)
    undefined = get_parameter(context.symboltable)[findall(isnan, params)]
    if !isempty(undefined)
        res.problem = true
        println(io, "Warning: Some of the parameters have no value (", join(undefined, ", "), ") when using model_diagnostics. ",
                "If these parameters are not initialized in a steadystate file or a steady_state_model-block, Dynare may not be able to ",
                "solve the model. Note that simul, perfect_foresight_setup, and perfect_foresight_solver do not automatically call ",
                "the steady state file.")
        "optimal_policy_discount_factor" in undefined &&
            println(io, "Warning: Either you have not correctly initialized planner_discount or you are calling a command like ",
                    "steady or stoch_simul that is not allowed in the context of ramsey_policy")
    end
    # the steady state
    ys0, xs = current_steady_state(context)
    x = exogenous_with_det(context, xs)
    ys, res.info = diagnosed_steady_state!(io, context, ys0, x, params)
    res.steady_state = ys
    if !isempty(context.work.occbin.constraints) && any(!iszero, xs)
        res.problem = true
        println(io, "MODEL_DIAGNOSTICS: OccBin was detected in conjunction with a non-zero steady state of the exogenous variables. That will usually create issues.")
    end
    if res.info != 0
        res.problem = true
        println(io, "MODEL_DIAGNOSTICS: The steady state cannot be computed")
        any(isnan, ys) && println(io, "MODEL_DIAGNOSTICS: Steady state contains NaNs")
        any(isinf, ys) && println(io, "MODEL_DIAGNOSTICS: Steady state contains Inf")
        return res
    end
    # the static model
    J = static_jacobian_values(context, ys, x, params)
    if block
        blocks = model_blocks(context, :static)
        blocks === nothing && error("model_diagnostics: the preprocessor made no block decomposition of the static model")
        any(b -> !(b.type in (1, 2)) && b.recursive > 0, blocks) &&
            error("model_diagnostics: block = true is not available with the option static_mfs of the model block")
        # the blocks that are evaluated have no Jacobian
        parts = [(b.equations, b.variables) for b in blocks if !(b.type in (1, 2))]
    else
        parts = [(collect(1:size(J, 1)), collect(1:n))]
    end
    for (equations, variables) in parts
        Jb = J[equations, variables]
        diagnose_elements!(res, io, context, Jb, ys, :static)
        report = singularity(Jb, size(Jb, 1), names[variables], equations)
        report === nothing && continue
        push!(res.static, report)
        display_singularity(io, context, report, "Static Jacobian", "Singularity in Static Jacobian",
                            "The Jacobian of the static model is singular.\nThere are $(report.deficiency) collinear relationship(s) between the variables and the equations.")
    end
    if !isempty(res.static)
        res.problem = true
        saved = copy(context.work.params)
        try
            # with the parameters that a steady_state_model block sets; a failure of the solution is not reported here
            copyto!(context.work.params, params)
            res.unit_root = any(λ -> abs(abs(λ) - 1) < 1e-6, check_eigenvalues(context, ys, x).eigenvalues)
        catch e
            e isa InterruptException && rethrow()
        finally
            copyto!(context.work.params, saved)
        end
        res.unit_root && print(io, """
            MODEL_DIAGNOSTICS:  The singularity seems to be (partly) caused by the presence of a unit root
            MODEL_DIAGNOSTICS:  as the absolute value of one eigenvalue is in the range of +-1e-6 to 1.
            MODEL_DIAGNOSTICS:  If the model is actually supposed to feature unit root behavior, such a warning is expected,
            MODEL_DIAGNOSTICS:  but you should nevertheless check whether there is an additional singularity problem.
            """)
        print(io, """
            MODEL_DIAGNOSTICS:  The presence of a singularity problem typically indicates that there is one
            MODEL_DIAGNOSTICS:  redundant equation entered in the model block, while another non-redundant equation
            MODEL_DIAGNOSTICS:  is missing. The problem often derives from Walras Law.
            """)
    end
    # the dynamic model
    g1 = dynamic_jacobian_values(context, ys, x, params)
    diagnose_elements!(res, io, context, g1, ys, :dynamic)
    report = singularity(g1, n, String[], collect(1:size(g1, 1)))
    if report !== nothing
        res.problem = true
        push!(res.dynamic, report)
        display_singularity(io, context, report, "Dynamic Jacobian", "Singularity in Dynamic Jacobian",
                            "The Jacobian of the dynamic model is singular.\nThere are $(report.deficiency) redundant equation(s) in the model.")
    end
    report = singularity(g1[:, n+1:2n], n, names, collect(1:size(g1, 1)))
    if report !== nothing
        res.problem = true
        push!(res.contemporaneous, report)
        display_singularity(io, context, report, "Contemporaneous Dynamic Jacobian", "Singularity in Contemporaneous Dynamic Jacobian",
                            "The contemporaneous part of the Jacobian of the dynamic model is singular.\nThere are $(report.deficiency) collinear relationship(s) between the variables and the equations.")
    end
    if !hessian_is_finite(context, ys, x, params)
        res.problem = true
        res.hessian = true
        println(io, "\nMODEL_DIAGNOSTICS: The Hessian of the dynamic model contains Inf or NaN.")
    end
    return res
end

# the number of instruments of ramsey_model against the number of equations left out
function diagnose_instruments(io::IO, context::Context)
    instruments = length(context.modfileinfo.ramsey_instruments)
    foc_nbr, eq_nbr = ramsey_sizes(context)
    if instruments != 0
        implied = foc_nbr - eq_nbr
        instruments == implied && return
        println(io, "Warning: You have specified ", instruments > implied ? "more" : "fewer", " steady state instruments than there are ",
                "omitted equations. While there are use cases for this setup, it is rather unusual. Check whether this is desired.")
    elseif steadystate_flag(context) == 2
        println(io, "Warning: You have specified a steady state file, but not provided steady state instruments. In this case, you ",
                "typically need to make sure to provide all steady state values, including the ones for the planner's instrument(s).")
    end
end

# M_.ramsey_orig_endo_nbr (the variables before the multipliers: the number of first-order conditions, which come first in the
# model) and M_.ramsey_orig_eq_nbr; 0, 0 without ramsey_model
function ramsey_sizes(context::Context)
    multipliers = [a["endo_index"]::Int for a in context.models[1].auxiliary_variables if a["type"] == 6]
    isempty(multipliers) && return 0, 0
    return minimum(multipliers) - 1, length(multipliers)
end

# values of a model function at the steady state: real, or complex where MATLAB's are (narrowed); NaN if it can't be evaluated
function values_or_complex(real_version, complex_version, len::Int)
    v = real_or_complex(real_version, () -> narrow_array(complex_version()))
    return v === nothing ? fill(NaN, len) : v
end

function static_jacobian_values(context::Context, ys::Vector{Float64}, x::Vector{Float64}, params::Vector{Float64})
    ws = StaticWs(context)
    A = ws.derivatives[1]
    nz = values_or_complex(() -> (DFunctions.static_derivatives!(ws.temporary_values, A, ys, x, params); copy(nonzeros(A))),
                           () -> (z = zeros(ComplexF64, nnz(A));
                                  DFunctions.complex_static_derivatives!(zeros(ComplexF64, length(ws.temporary_values)), z, ys, x, params); z),
                           nnz(A))
    return Matrix(SparseMatrixCSC(size(A, 1), size(A, 2), copy(A.colptr), copy(rowvals(A)), nz))
end

function dynamic_jacobian_values(context::Context, ys::Vector{Float64}, x::Vector{Float64}, params::Vector{Float64})
    m = context.models[1]
    colptr, rowval = m.dynamic_g1_sparse_colptr, m.dynamic_g1_sparse_rowval
    y3 = repeat(ys, 3)
    T = zeros(sum(m.dynamic_tmp_nbr[1:2]))
    nz = values_or_complex(() -> (z = zeros(length(rowval)); DFunctions.dynamic_derivatives!(T, z, y3, x, params, ys); z),
                           () -> (z = zeros(ComplexF64, length(rowval));
                                  DFunctions.complex_dynamic_derivatives!(zeros(ComplexF64, length(T)), z, y3, x, params, ys); z),
                           length(rowval))
    return Matrix(SparseMatrixCSC(equation_nbr(context), length(colptr) - 1, copy(colptr), copy(rowval), nz))
end

# MATLAB checks the Hessian if options_.order >= 2 (its default, or the order of the last stoch_simul) and the file of the second
# derivatives exists
function hessian_is_finite(context::Context, ys::Vector{Float64}, x::Vector{Float64}, params::Vector{Float64})
    context.results.model_results[1].stoch_simul.options_order == 1 && return true
    m = context.models[1]
    len = length(m.dynamic_g2_sparse_indices)
    (len == 0 || length(m.dynamic_tmp_nbr) < 3) && return true
    isfile(joinpath(context.modfileinfo.modfilepath, "model", "julia", "SparseDynamicG2!.jl")) || return true
    z = zeros(len)
    try
        DFunctions.dynamic_derivatives2!(zeros(sum(m.dynamic_tmp_nbr[1:3])), z, repeat(ys, 3), x, params, ys)
    catch e
        # a second derivative that is complex in MATLAB is finite
        e isa DomainError || rethrow()
        return true
    end
    return all(isfinite, z)
end

# the elements of a Jacobian that are Inf or NaN, and those with an imaginary part
function diagnose_elements!(res::ModelDiagnosticsResults, io::IO, context::Context, J::Matrix, ys::Vector{Float64}, which::Symbol)
    for (store, found, what) in ((res.not_finite, findall(!isfinite, J), "Inf or NaN"),
                                 (res.complex, findall(z -> abs(imag(z)) > 1e-15, J), "imaginary parts"))
        isempty(found) && continue
        res.problem = true
        elements = [(e[1], e[2]) for e in found]
        append!(get!(store, which, Tuple{Int,Int}[]), elements)
        print(io, "\nMODEL_DIAGNOSTICS: The Jacobian of the $which model contains $what. The problem arises from: \n\n")
        display_problematic_elements(io, context, elements, ys, which, "MODEL_DIAGNOSTICS: ")
    end
end

"""
    display_problematic_elements(io, context, elements, ys, which, caller)

Port of matlab/display_problematic_vars_Jacobian.m (Dynare 7.2): the derivatives (equation, column) of the `:static` or `:dynamic`
model that are a problem. For an auxiliary variable MATLAB prints the name of `orig_index`; where that number is the one of a
shock (a lagged shock) or is missing (leads, expectations), it prints the name of another variable or an incomplete line:
Dynare.jl prints the shock, or the auxiliary variable itself. Before the name of a shock MATLAB prints the `lag of` or `lead of` of the
derivative listed before it, and stops if there is none; Dynare.jl prints neither. MATLAB prints the number of a multiplier's equation as a character
in the dynamic model; Dynare.jl prints the number.
"""
function display_problematic_elements(io::IO, context::Context, elements, ys::Vector{Float64}, which::Symbol, caller::String)
    m = context.models[1]
    n = m.endogenous_nbr
    names = get_endogenous(context.symboltable)
    shocks = get_exogenous(context.symboltable)
    foc_nbr = ramsey_sizes(context)[1]
    println(io)
    for (i, column) in elements
        equation = i <= foc_nbr ? "Auxiliary Equation $i" : "Equation $(i - foc_nbr)"
        if column > 3n
            # (the deterministic exogenous variables are ignored)
            column - 3n <= m.exogenous_nbr &&
                println(io, "Derivative of $equation with respect to shock $(shocks[column-3n]) ")
            continue
        end
        j = mod1(column, n)
        timing = which === :static ? "" : ("lag of ", " ", "lead of ")[(column - 1) ÷ n + 1]
        value(name, k) = @sprintf("Variable %s  (initial value of %s: %g) ", name, name, ys[k])
        if j <= m.original_endogenous_nbr
            what = value(names[j], j)
        else
            aux = auxiliary_variable(m, j)
            if aux["type"] == 6
                what = string(which === :static ? "" : "of ", "Lagrange multiplier of equation ", aux["eq_nbr"], @sprintf(" (initial value: %g) ", ys[j]))
            elseif aux["type"] == 3
                what = value(shocks[aux["orig_index"]], j)
            else
                k = get(aux, "orig_index", j)
                what = value(names[k], k)
            end
        end
        println(io, "Derivative of $equation with respect to ", timing, what)
    end
    print(io, """

        $caller  The problem most often occurs, because a variable with
        $caller  exponent smaller than $(which === :static ? 1 : 0) has been initialized to 0. Taking the derivative
        $caller  and evaluating it at the steady state then results in a division by 0.
        $caller  If you are using model-local variables (# operator), check their values as well.
        """)
end

"""
    singularity(J, full, names, equations) -> SingularityReport or nothing

`nothing` if the rank of `J` is at least `full`. Otherwise the relations of matlab/model_diagnostics.m: for each vector of a basis of the
null space, its elements above 0.1, 0.01, ... in absolute value, until they give a relation that holds to 1e-6. The rank is the
number of singular values above `max(size)*eps(largest)`, and full when `J` has an Inf or NaN (MATLAB's `rank` fails). No option
sets MATLAB's `options_.jacobian_tolerance`.
"""
function singularity(J::Matrix, full::Int, names::Vector{String}, equations::Vector{Int})
    all(isfinite, J) || return nothing
    s = svdvals(J)
    r = isempty(s) ? 0 : count(>(maximum(size(J))*eps(maximum(s))), s)
    r < full && size(J, 1) > 0 || return nothing
    relations(A) = map(eachcol(rational_null_space(A))) do v
        local k = Int[]
        for j in 1:10
            k = findall(z -> abs(z) > exp10(-j), v)
            maximum(abs, A[:, k]*v[k]; init = 0.0) < 1e-6 && break
        end
        k
    end
    # the number of relations counts the columns of the static Jacobian and the equations of the others
    return SingularityReport(r, (isempty(names) ? full : size(J, 2)) - r,
                             isempty(names) ? Vector{String}[] : [names[k] for k in relations(J)],
                             [equations[k] for k in relations(collect(transpose(J)))])
end

"""
    rational_null_space(A)

A basis of the null space of `A` read from its reduced row echelon form (Gauss-Jordan elimination with partial pivoting; a column
whose largest candidate pivot is at most `max(size)*eps*opnorm(A, Inf)` has none): the vector of each column without pivot has 1
there, 0 at the other such columns, and minus the entries of the form at the pivots. It is the basis that the MATLAB documentation
describes for `null(A, "rational")`, which matlab/utilities/general/compute_nullspace.m asks for.
"""
function rational_null_space(A::AbstractMatrix)
    R = Matrix{float(eltype(A))}(A)
    rows, columns = size(R)
    tol = max(rows, columns)*eps()*opnorm(R, Inf)
    pivots = Int[]
    i = 1
    for j in 1:columns
        i > rows && break
        p, k = findmax(abs, view(R, i:rows, j))
        k += i - 1
        if p <= tol
            R[i:rows, j] .= 0
            continue
        end
        push!(pivots, j)
        R[[i, k], j:columns] = R[[k, i], j:columns]
        R[i, j:columns] ./= R[i, j]
        for l in 1:rows
            l == i || (R[l, j:columns] .-= R[l, j] .* R[i, j:columns])
        end
        i += 1
    end
    free = setdiff(1:columns, pivots)
    Z = zeros(eltype(R), columns, length(free))
    for (k, j) in enumerate(free)
        Z[j, k] = 1
        Z[pivots, k] = -R[1:length(pivots), j]
    end
    return Z
end

function display_singularity(io::IO, context::Context, report::SingularityReport, label::String, title::String, text::String)
    println(io, "\n", DIAGNOSTICS_LINE, "\nMODEL_DIAGNOSTICS: ", title, "\n", DIAGNOSTICS_LINE)
    println(io, text)
    for (i, names) in enumerate(report.variables)
        println(io, "\n--- $label: Collinear variables (relation $i of $(length(report.variables))) ---")
        if length(names) > 5
            for row in Iterators.partition(names, 10)
                println(io, "    ", join(row, ", "))
            end
        else
            foreach(v -> println(io, "    ", v), names)
        end
    end
    for (i, equations) in enumerate(report.equations)
        println(io, "\n--- $label: Collinear equations (relation $i of $(length(report.equations))) ---")
        for e in equations
            name = equation_name(context, e)
            println(io, "    Equation ", e, isempty(name) ? "" : ": $name")
        end
    end
    println(io)
end

"""
    diagnosed_steady_state!(io, context, ys0, x, params) -> (ys, info)

The steady state from the current values `ys0`, with the options of the last `steady` command, and 0 or MATLAB's code of the failure
(`evaluate_steady_state!`; `params`, a copy, takes the parameters that a `steady_state_model` block sets). It writes the messages that
matlab/evaluate_steady_state.m and matlab/optimization/dynare_solve.m print in debug mode, which `model_diagnostics.m` sets, for a
model without a block nor `ramsey_model`. After a failure `ys` holds the values reached.
"""
function diagnosed_steady_state!(io::IO, context::Context, ys0::Vector{Float64}, x::Vector{Float64}, params::Vector{Float64})
    options = get(context.workspaces, :steady_options, nothing)
    o = options === nothing ? SteadyOptions(Dict{String,Any}()) : options::SteadyOptions
    kwargs = (tolf = o.tolf, tolx = o.tolx, maxit = o.maxit, solve_algo = o.solve_algo)
    numerical = steadystate_flag(context) == 0 && !context.modfileinfo.has_ramsey_model && !is_discretionary_policy(context)
    params0 = copy(params)
    start = copy(ys0)
    if numerical && context.modfileinfo.has_auxiliary_variables
        start = start_with_auxiliaries(start, x, params)
    end
    numerical && solver_start_messages(io, context, start, x, params, o)
    ys = try
        evaluate_steady_state!(context, start, x, params; check_flag = !o.nocheck, kwargs...)
    catch e
        e isa DynareSteadyStateError || rethrow()
        numerical && return solver_failure_messages(io, context, start, x, params0, o), e.info
        return failed_steady_state(context, start, x, params0), e.info
    end
    # the equations marked [static] and [dynamic]: the static model's solution must solve the dynamic model (error 25)
    r = dynamic_residuals(context, ys, x, params)
    if !(maximum(abs, r; init = 0.0) <= o.tolf) && maximum(abs, static_residuals(context, ys, x, params); init = 0.0) <= o.tolf
        return ys, 25
    end
    return ys, 0
end

function start_with_auxiliaries(ys::Vector{Float64}, x::Vector{Float64}, params::Vector{Float64})
    z = copy(ys)
    try
        DFunctions.static_auxiliary_variables!(z, x, params)
    catch e
        e isa DomainError || rethrow()
        DFunctions.real_or_nan!(z, DFunctions.complex_static_auxiliary_variables!(complex.(ys), x, params))
    end
    return z
end

function dynamic_residuals(context::Context, ys::Vector{Float64}, x::Vector{Float64}, params::Vector{Float64})
    m = context.models[1]
    T = zeros(m.dynamic_tmp_nbr[1])
    y3 = repeat(ys, 3)
    len = equation_nbr(context)
    return values_or_complex(() -> (r = zeros(len); DFunctions.dynamic_resid!(T, r, y3, x, params, ys); r),
                             () -> (r = zeros(ComplexF64, len);
                                    DFunctions.complex_dynamic_resid!(zeros(ComplexF64, length(T)), r, y3, x, params, ys); r), len)
end

# the values of a steady_state_model block that doesn't give the steady state, else the start values
function failed_steady_state(context::Context, ys::Vector{Float64}, x::Vector{Float64}, params::Vector{Float64})
    (steadystate_flag(context) == 2 && !context.modfileinfo.has_ramsey_model) || return ys
    return try
        evaluate_steady_state_file!(context, copy(ys), x, copy(params), check_flag = false)
    catch e
        e isa DynareSteadyStateError || rethrow()
        ys
    end
end

# what dynare_solve.m prints before it solves: nothing if the start values are a solution
function solver_start_messages(io::IO, context::Context, ys::Vector{Float64}, x::Vector{Float64}, params::Vector{Float64}, o::SteadyOptions)
    f!, j! = static_residual_function(context, x, params)
    r = zeros(length(ys))
    J = zeros(length(ys), length(ys))
    finite = safe_residuals!(f!, r, ys)
    finite && maximum(abs, r; init = 0.0) < o.tolf && return
    if !(safe_jacobian!(j!, J, ys) && finite)
        complex_start = !(eltype(static_residuals(context, ys, x, params)) <: Real) ||
            !(eltype(static_jacobian_values(context, ys, x, params)) <: Real)
        println(io, "dynare_solve: starting value results in ", complex_start ? "complex values" : "nonfinite/NaN value",
                ". Randomize initial guess...")
        return
    end
    if o.solve_algo in (2, 4)
        blocks = block_decomposition(J .!= 0)
        # (a structurally singular Jacobian: Dynare.jl solves the whole model at once)
        blocks === nothing || println(io, "DYNARE_SOLVE (solve_algo=2|4): number of blocks = ", length(blocks))
    end
end

# what evaluate_steady_state.m prints after a failure of the solver; returns the values reached
function solver_failure_messages(io::IO, context::Context, start::Vector{Float64}, x::Vector{Float64}, params::Vector{Float64}, o::SteadyOptions)
    f!, j! = static_residual_function(context, x, params)
    n = length(start)
    r, J = zeros(n), zeros(n, n)
    usable(y) = safe_residuals!(f!, r, y) & safe_jacobian!(j!, J, y)
    usable_start = usable(start)
    ys, errorflag = dynare_solve!(f!, j!, copy(start); solve_algo = o.solve_algo, maxit = o.maxit, tolf = o.tolf, tolx = o.tolx)
    errorflag || return ys
    if !usable(ys) && !usable_start
        println(io, "Nonlinear solver routine returned errorcode=-10.\n")
        ys = start
    else
        # the code of trust_region.m is that of the last system solved
        code = o.solve_algo in (0, 4, 9, 13, 14) ? trust_region_code(f!, j!, copy(start), J, o) : nothing
        println(io, code === nothing ? "Nonlinear solver routine failed.\n" : "Nonlinear solver routine returned errorcode=$code.\n")
    end
    elements = [(e[1], e[2]) for e in findall(!isfinite, J)]
    if !isempty(elements)
        print(io, "\nSTEADY:  The Jacobian at the initial values contains Inf or NaN. The problem arises from: \n")
        display_problematic_elements(io, context, elements, start, :static, "STEADY: ")
    end
    problematic = findall(!isfinite, r)
    if !isempty(problematic)
        println(io, "\nSTEADY:  numerical initial values or parameters incompatible with the following equations")
        println(io, join(lpad(i, max(6, ndigits(n) + 3)) for i in problematic))
        println(io, "\nPlease check for example\n   i) if all parameters occurring in these equations are defined\n",
                "  ii) that no division by an endogenous variable initialized to 0 occurs")
    end
    return ys
end

# the return code of trust_region.m in the solution that fails (solve_algo 4, 13, 14: block by block, as block_solve!)
function trust_region_code(f!, j!, x::Vector{Float64}, J::Matrix{Float64}, o::SteadyOptions)
    options = (tolf = o.tolf, tolx = o.tolx, maxit = o.maxit)
    safe_jacobian!(j!, J, x) || return nothing
    blocks = o.solve_algo in (0, 9) ? nothing : block_decomposition(J .!= 0)
    if blocks !== nothing
        rfull, Jfull = zeros(length(x)), zeros(size(J))
        for (eqs, vars) in blocks
            fb!(r, xb) = (x[vars] .= xb; f!(rfull, x); r .= view(rfull, eqs); r)
            jb!(A, xb) = (x[vars] .= xb; j!(Jfull, x); A .= view(Jfull, eqs, vars); A)
            xb, errorflag, code = trust_region_solve!(fb!, jb!, x[vars]; options...)
            x[vars] .= xb
            errorflag && (safe_jacobian!(j!, J, x); return code)
        end
    end
    _, _, code = trust_region_solve!(f!, j!, x; options...)
    safe_jacobian!(j!, J, x)
    return code
end
