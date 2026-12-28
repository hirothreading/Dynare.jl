# Parity test: model_info and model_diagnostics against MATLAB Dynare 7.2 (stock files). Cases: cases.txt; fixtures: printed.txt (what
# the commands print) and fixtures.csv (block structure, steady state, ranks and singular values of the Jacobians), written by
# make_fixtures.m (run_matlab.sh). What each case is for, and the differences from MATLAB: README.md. The .mod files run through
# dynare() in a temporary folder, with the commands at their end, each between two marks.
using Dynare
using Test
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # PP_72, PP_JULIA_SYNTAX

const MI_DIR = @__DIR__
const MI_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)
const MI_MARK = "@@@@@@"

const MI_CASES = [NamedTuple{(:name, :model, :statements, :commands)}((String(f[1]), String(f[2]), String(f[3]), String.(split(f[4]))))
                  for f in (split(l, '|') for l in eachline(joinpath(MI_DIR, "cases.txt")) if !startswith(l, "#"))]
const MI_FX = Dict((String(f[1]), String(f[2]), String(f[3])) => parse.(Float64, f[4:end])
                   for f in (split(l, ',') for l in eachline(joinpath(MI_DIR, "fixtures.csv")) if !startswith(l, "#")))
# (case, command) => the lines MATLAB prints; its error, if it stops
const MI_PRINTED = let d = Dict{Tuple{String,String},Tuple{Vector{String},String}}()
    sections = split(read(joinpath(MI_DIR, "printed.txt"), String), "##### ")[2:end]
    for s in sections
        head, body = split(s, '\n'; limit = 2)
        case, command = String.(split(head, '|'))
        parts = split(body, "@@error "; limit = 2)
        lines = String.(split(parts[1], '\n'))
        isempty(lines[end]) && pop!(lines)
        d[(case, command)] = (lines, length(parts) == 2 ? String(strip(parts[2])) : "")
    end
    d
end

# runs a case in a temporary folder: the context (or the exception), what each command prints, and what else `after` returns
function mi_run(case; commands = case.commands, after = context -> nothing)
    return mktempdir() do tmp
        for f in readdir(MI_DIR)
            endswith(f, ".inc") && cp(joinpath(MI_DIR, f), joinpath(tmp, f))
        end
        cp(joinpath(MI_DIR, "..", "sw2007", "sw2007_common.inc"), joinpath(tmp, "sw2007_common.inc"))
        cp(joinpath(MI_DIR, "..", "occbin_nkm", "NKM_common.inc"), joinpath(tmp, "NKM_common.inc"))
        text = read(joinpath(MI_DIR, case.model * ".mod"), String)
        endswith(case.name, "_noblock") && (text = replace(text, "model(block)" => "model"))
        mark = "println(\"$MI_MARK\");\n"
        write(joinpath(tmp, case.name * ".mod"), text * "\n" * case.statements * "\n" * join(mark * c * ";\n" * mark for c in commands))
        cd(tmp) do
            context = open("printed.log", "w") do io
                redirect_stdout(io) do
                    try
                        dynare(case.name * ".mod", "stoponerror")
                    catch e
                        e
                    end
                end
            end
            parts = split(read("printed.log", String), MI_MARK * "\n")
            printed = [2k <= length(parts) ? String.(split(chomp(parts[2k]), '\n')) : String[] for k in eachindex(commands)]
            (context = context, printed = printed, after = context isa Dynare.Context ? after(context) : nothing)
        end
    end
end

# Lines where MATLAB is wrong => what Dynare.jl prints instead (README.md, "Differences from MATLAB"). Every other line is compared as it is.
const MI_FAULTS = Dict(
    # the auxiliary variable of e(-1), with a lag of 0 in the table, is shown one lag too far
    ("nkm3_back", "model_info") => Dict("pai(-2) (original expression pai) " => "pai(-1) (original expression pai) "),
    ("aux", "model_info") => Dict("e(-2) (original expression e) " => "e(-1) (original expression e) "),
    ("exo_lag", "model_info") => Dict("e(-2) (original expression e) " => "e(-1) (original expression e) "),
    # diff of an expression: no name; lag of a diff: a position in the table is taken for the number of a variable
    ("static_aux", "model_info") => Dict("diff( (original expression diff(log(y))) " => "diff(log(y)) (original expression diff(log(y))) "),
    ("diff_lags_leads", "model_info") => Dict("diff(\x01(- (original expression diff(y(-1))) " => "diff(y(-1)) (original expression diff(y(-1))) "),
    # `lag of` is left from the derivative listed before the shock
    ("inf_aux_exo", "model_diagnostics") => Dict("Derivative of Equation 2 with respect to lag of shock e " => "Derivative of Equation 2 with respect to shock e "),
    # the auxiliary variable of a lead of a shock has no original variable, that of a lag has the number of the shock, which is taken for the
    # number of an endogenous variable (x); in the static model the two lines are printed as one
    ("inf_exo_lag", "model_diagnostics") => Dict(
        "Derivative of Equation 2 with respect to Variable    (initial value of Derivative of Equation 2 with respect to Variable x  (initial value of x: 0) " =>
            "Derivative of Equation 2 with respect to Variable AUX_EXO_LEAD_25  (initial value of AUX_EXO_LEAD_25: 0) \nDerivative of Equation 2 with respect to Variable e  (initial value of e: 0) ",
        "Derivative of Equation 2 with respect to lag of Variable x  (initial value of x: 0) " =>
            "Derivative of Equation 2 with respect to lag of Variable e  (initial value of e: 0) ",
        "Derivative of Equation 2 with respect to lead of Variable   (initial value of " =>
            "Derivative of Equation 2 with respect to lead of Variable AUX_EXO_LEAD_25  (initial value of AUX_EXO_LEAD_25: 0) \n"),
    # model(block): MATLAB solves the steady state block by block, and prints the number of blocks of each; the same model without the
    # option is the case bkk_noblock
    ("bkk", "model_diagnostics") => Dict("DYNARE_SOLVE (solve_algo=2|4): number of blocks = 3" => "DYNARE_SOLVE (solve_algo=2|4): number of blocks = 12"))

# the lines of the fixture, with MATLAB's faults replaced (each must be there)
function mi_expected(case, command)
    lines, message = MI_PRINTED[(case, command)]
    faults = get(MI_FAULTS, (case, command), Dict{String,String}())
    @test all(in(lines), keys(faults))
    return String[x for l in lines for x in split(get(faults, l, l), '\n')], message
end

mi_gap(x, y) = length(x) == length(y) ? maximum(abs(a - b)/max(1.0, abs(b)) for (a, b) in zip(x, y); init = 0.0) : Inf

# MATLAB's blocks (M_.block_structure_stat, M_.block_structure); nothing if there is none
function mi_blocks(case, which)
    blocks = Dynare.ModelBlock[]
    while haskey(MI_FX, (case, "$(which)_block", "$(length(blocks)+1)_type"))
        type, equations, variables = (Int.(MI_FX[(case, "$(which)_block", "$(length(blocks)+1)_$k")]) for k in ("type", "equation", "variable"))
        push!(blocks, Dynare.ModelBlock(type[1], equations, variables, 0))
    end
    return isempty(blocks) ? nothing : blocks
end
mi_same_blocks(a, b) = a === nothing || b === nothing ? a === b :
    length(a) == length(b) && all(x.type == y.type && x.equations == y.equations && x.variables == y.variables for (x, y) in zip(a, b))

# The models whose blocks depend on the build of the preprocessor: those of the build of preprocessor/ differ from the stock 7.2 binary's
# (compared on the M4 Mac mini, 2026-12-28), those of DynarePreprocessor_jll don't.
const MI_BUILD_DEPENDENT = ("basic", "bkk", "md_ramsey_inst_fewer", "mi_aux", "mi_ramsey_multipliers", "mi_ramsey_no_orig_expr", "nkm", "sw2007", "trends")
mi_blocks_as_matlab(case) = !(case.model in MI_BUILD_DEPENDENT) || !Dynare.external_preprocessor()

# the blocks that the binary in use writes in MATLAB mode, in <case>/driver.m: what read_block_bytecode must find in Julia mode
function mi_driver_blocks(name)
    args = ["$name.mod"]
    binary = Dynare.external_preprocessor() ? `$(Dynare.preprocessor_path()) $args` : `$(Dynare.dynare_preprocessor()) $args`
    run(pipeline(binary, stdout = devnull, stderr = devnull))
    found = Dict((w, k) => Vector{Int}[] for w in (:static, :dynamic) for k in ("Simulation_Type", "equation", "variable"))
    for m in eachmatch(r"^M_\.block_structure(_stat)?\.block\(\d+\)\.(Simulation_Type|equation|variable) = \[?([^;\]]*)\]?;"m, read(joinpath("+$name", "driver.m"), String))
        push!(found[(m[1] === nothing ? :dynamic : :static, m[2])], parse.(Int, split(m[3])))
    end
    return Dict(w => isempty(found[(w, "equation")]) ? nothing :
                    [Dynare.ModelBlock(t[1], e, v, 0) for (t, e, v) in zip((found[(w, k)] for k in ("Simulation_Type", "equation", "variable"))...)]
                for w in (:static, :dynamic))
end

# the text of model_info(block_static|block_dynamic[, incidence]) with given blocks
function mi_block_text(context, case, which, incidence, blocks)
    title = "\nInformation about $case ($which model)\n"
    io = IOBuffer()
    print(io, title, "="^length(title), "\n")
    Dynare.display_blocks(io, context, blocks, which === :static)
    incidence && Dynare.display_incidence(io, context, blocks, which === :static)
    return String.(split(chomp(String(take!(io))), '\n'))
end

# the steady state, and the rank and the singular values of the three Jacobians
function mi_test_numbers(context, case, res)
    haskey(MI_FX, (case, "ys", "all")) || return
    ys = MI_FX[(case, "ys", "all")]
    if case == "ramsey_inst_equal" && Sys.ARCH != :x86_64
        # The start values solve the problem. The function that csolve solves for the instrument is the norm of a residual that is zero up to
        # rounding (1e-17) for every value, so rounding decides whether it moves: MATLAB stays at the start; on arm64 Dynare.jl moves c by
        # 3e-6, within solve_tolf (6e-6). On x86_64 (Julia 1.13 and 1.10) it stays at the start too, and the case is compared like the others
        @test_broken mi_gap(res.steady_state, ys) <= MI_TOL
    else
        @test mi_gap(res.steady_state, ys) <= MI_TOL
    end
    x = Dynare.exogenous_with_det(context, Dynare.current_steady_state(context)[2])
    params = copy(context.work.params)
    Dynare.steadystate_flag(context) == 2 && Dynare.evaluate_steady_state!(context, ys, x, params, check_flag = false)   # the parameters it sets
    n = length(ys)
    g1 = Dynare.dynamic_jacobian_values(context, ys, x, params)
    for (which, J, reports) in (("static", Dynare.static_jacobian_values(context, ys, x, params), res.static),
                                ("dynamic", g1, res.dynamic), ("contemporaneous", g1[:, n+1:2n], res.contemporaneous))
        haskey(MI_FX, (case, which, "rank")) || continue
        @test mi_gap(Dynare.svdvals(J), MI_FX[(case, which, "sv")]) <= MI_TOL
        rank = Int(MI_FX[(case, which, "rank")][1])
        @test isempty(reports) ? rank == n : only(reports).rank == rank && only(reports).deficiency == n - rank
    end
end

@testset "model_info and model_diagnostics" begin
@testset "$(case.name)" for case in MI_CASES
    # (the blocks are read before the second run of the binary, which writes the bytecode again)
    run = mi_run(case; after = context -> (Dict(w => Dynare.model_blocks(context, w) for w in (:static, :dynamic)), mi_driver_blocks(case.name)))
    context = run.context
    if case.name == "example2_suite"
        # Dynare's test: rho = 1, so the static equations of a and b are 0 = 0; MATLAB's dynare_solve passes over these blocks (they
        # hold at the start), Dynare.jl's `steady` solves the whole model at once and fails. The cases example2_block and example2_noblock
        # start from the steady state.
        @test_broken context isa Dynare.Context
        continue
    elseif case.name in ("both", "incidence_only")
        @test context isa ErrorException && context.msg == MI_PRINTED[(case.name, only(case.commands))][2]
        continue
    end
    @test context isa Dynare.Context
    context isa Dynare.Context || continue
    if case.name == "example2_block"
        # Dynare.jl can't know of model(block): the check by blocks is a keyword of the function
        text = mi_run(case; after = context -> redirect_stdout(() -> Dynare.model_diagnostics!(context; block = true).text, devnull)).after
        @test split(chomp(text), '\n') == mi_expected(case.name, "model_diagnostics")[1]
        continue
    end
    blocks, driver_blocks = run.after
    for which in (:static, :dynamic)
        @test mi_same_blocks(blocks[which], driver_blocks[which])
        mi_blocks_as_matlab(case) && @test mi_same_blocks(blocks[which], mi_blocks(case.name, which))
    end
    for (command, printed) in zip(case.commands, run.printed)
        haskey(MI_PRINTED, (case.name, command)) || continue      # MATLAB stopped at the command before
        expected, message = mi_expected(case.name, command)
        which = occursin("block_static", command) ? :static : occursin("block_dynamic", command) ? :dynamic : :none
        if case.name == "ramsey_inst_fewer"
            # MATLAB finds no steady state (print_info 81); Dynare.jl searches again with the conditions reordered (known discrepancy)
            @test printed[1] == expected[1] && expected[end] == "MODEL_DIAGNOSTICS: The steady state cannot be computed"
            @test context.workspaces[:model_diagnostics].info == 0
            @test maximum(abs, Dynare.static_residuals(context, context.workspaces[:model_diagnostics].steady_state, [0.0], context.work.params)) < 1e-5
        elseif which !== :none && !mi_blocks_as_matlab(case)
            # other blocks than MATLAB's: the tables of these blocks
            @test printed == mi_block_text(context, case.name, which, occursin("incidence", command), blocks[which])
        elseif isempty(message)
            @test printed == expected
        else
            # MATLAB stops: the lines before its error
            @test printed[1:min(end, length(expected))] == expected
        end
        if which !== :none && mi_blocks(case.name, which) !== nothing && isempty(message)
            # the tables made from MATLAB's blocks, whatever binary ran
            @test mi_block_text(context, case.name, which, occursin("incidence", command), mi_blocks(case.name, which)) == expected
        end
    end
    states = Int.(MI_FX[(case.name, "states", "declaration")])
    @test Dynare.lead_lag_classes(context).states == sort(states)
    if "model_diagnostics" in case.commands && case.name != "ramsey_inst_fewer"
        mi_test_numbers(context, case.name, context.workspaces[:model_diagnostics])
    end
end
end

mi_case(name) = only(c for c in MI_CASES if c.name == name)

@testset "model_info: where MATLAB stops" begin
    # auxiliary variables that MATLAB can't name (README.md): what Dynare.jl prints
    printed = only(mi_run(mi_case("diff_lags_leads")).printed)
    @test "diff(y(-2)) (original expression diff(y(-2))) " in printed
    printed = only(mi_run(mi_case("ramsey_no_orig_expr")).printed)
    @test issubset(["MULT_1(1)", "MULT_2(1)", "MULT_3(1)"], printed)
    run = mi_run(mi_case("inf_exo"))
    @test "Derivative of Equation 1 with respect to shock e " in only(run.printed)
    @test run.context.workspaces[:model_diagnostics].not_finite == Dict(:dynamic => [(1, 4)])
end

@testset "model_info, model_diagnostics: errors and files" begin
    @test mi_run(mi_case("basic"); commands = ["model_info(block_static)"], after = function (context)
        option(name) = Dict{String,Any}("options" => Dict{String,Any}(name => true))
        @test_throws ErrorException("model_info: option foo is not supported by Dynare.jl") Dynare.model_info!(context, option("foo"))
        @test_throws ErrorException("model_diagnostics: option foo is not supported by Dynare.jl") Dynare.model_diagnostics!(context, option("foo"))
        file = joinpath("basic", "model", "bytecode", "block", "static.cod")
        bytes = read(file)
        # another format, or a truncated file
        write(file, bytes[1:end-4])
        @test_throws "the block decomposition can't be read" Dynare.model_blocks(context, :static)
        # the file of an earlier run (older than the one of the whole model) is not used
        write(file, bytes)
        run(`touch -t 202001010000 $file`)
        @test Dynare.model_blocks(context, :static) === nothing
        rm(joinpath("basic", "model", "bytecode", "static.cod"))
        @test_throws "is not available: the preprocessor's bytecode file" Dynare.model_blocks(context, :static)
        # an external steady-state file
        delete!(context.workspaces, :steadystate_m_file)
        write("basic_steadystate.m", "")
        @test_throws "steady_state_model block" Dynare.model_diagnostics!(context)
        true
    end).after
end
