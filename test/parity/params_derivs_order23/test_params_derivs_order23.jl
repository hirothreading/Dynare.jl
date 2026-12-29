# Parity test: the derivatives of the decision rule of orders 2 and 3 with respect to the parameters, the standard errors and the correlations of the shocks
# (src/params_derivs_order23.jl), against MATLAB Dynare 7.2: +identification/get_perturbation_params_derivs.m with one correction (corrected_derivs.m). Cases: cases.txt; fixtures:
# <case>_<order>.mat, stock.csv, gaps.csv, info.csv (make_fixtures.m, run by run_matlab.sh). What is compared and with which tolerance: README.md. The .mod files run
# through dynare() in a temporary folder.
using Dynare
using Dynare.Printf: @printf
using LinearAlgebra
using Test
include(joinpath(@__DIR__, "..", "measured_noise.jl"))   # the criterion for the modes with finite differences

const P3_DIR = @__DIR__
const P3_TOL = 1e-9
const P3_MAT = Dynare.MAT

p3_lines(file) = [l for l in eachline(joinpath(P3_DIR, file)) if !startswith(l, "#") && !isempty(strip(l))]
const P3_CASES = [NamedTuple{(:name, :model, :defines, :orders, :stderr, :corr, :parameters, :modes, :commands)}(Tuple(String.(strip.(split(l, '|')))))
                  for l in p3_lines("cases.txt")]
const P3_RULE2 = ("ghx", "ghu", "ghxx", "ghxu", "ghuu", "ghs2")
const P3_RULE3 = ("ghxxx", "ghxxu", "ghxuu", "ghuuu", "ghxss", "ghuss")

function p3_text(case, order)
    defines = join("@#define " * replace(d, "=" => " = ") * "\n" for d in split(case.defines))
    return defines * read(joinpath(P3_DIR, case.model * ".mod"), String) * "\n" * case.commands * "\nstoch_simul(order=$order, irf=0, noprint, nomoments, nograph);\n"
end

function p3_run(f, text, args...)
    return mktempdir() do tmp
        cd(tmp) do
            write("m.mod", text)
            context = redirect_stdout(() -> dynare("m.mod", "stoponerror", args...), devnull)
            context isa Dynare.Context || error("the preprocessor stopped")
            f(context)
        end
    end
end

# the solution of the context, in MATLAB's layout
function p3_rule(context, order)
    r = context.results.model_results[1]
    return Dynare.StochSimulDecisionRule(context.models[1], r.solution_derivatives, order, copy(r.trends.endogenous_steady_state))
end

# the columns of a derivative of the decision rule that make_fixtures.m keeps, and for every column its number among them
function p3_columns(q, ns, nx)
    kinds = collect(replace(q, "gh" => "", "s2" => "", "ss" => ""))
    ranges = Tuple(c == 'x' ? ns : nx for c in kinds)
    seen = Dict{Any, Int}()
    kept, back = Int[], Int[]
    # the last index varies fastest
    for (c, i) in enumerate(vec([reverse(Tuple(i)) for i in CartesianIndices(reverse(ranges))]))
        key = sort(collect(zip(kinds, i)); by = x -> (x[1] == 'u', x[2]))
        k = get!(() -> (push!(kept, c); length(kept)), seen, key)
        push!(back, k)
    end
    return kept, back
end

p3_array(x::Real) = fill(Float64(x), 1, 1, 1)
p3_array(x::AbstractArray) = reshape(Float64.(x), size(x, 1), size(x, 2), size(x, 3))

"""
Whether `x` is `y` within 1e-9 of the scale of the array, its largest element, and the derivatives with respect to each parameter within 1e-5 of their own largest element (not below 1e-6 of that of
the array: a derivative that is zero but for the rounding errors). `move` (or nothing): how far MATLAB's own value moves, for the measured-noise criterion in place of the first bound.
"""
function p3_compare(label, x, y, move)
    x, y = p3_array(x), p3_array(y)
    if size(x) != size(y)
        println("  $label: sizes $(size(x)) and $(size(y))")
        return false
    end
    isempty(y) && return true
    top = maximum(abs, y)
    # derivatives that are zero but for the rounding errors
    top < 1e-13 && return maximum(abs, x) < 1e-12
    gap = maximum(abs, x .- y)/top
    P3_GAPS[label] = gap
    move === nothing || return measured_noise_check(label, vec(x), vec(y), Float64.(vec(p3_array(move))); plain = fill(P3_TOL*top, length(y))).ok
    own = maximum(maximum(abs, view(x, :, :, k) .- view(y, :, :, k))/max(maximum(abs, view(y, :, :, k)), 1e-6*top) for k in axes(y, 3))
    P3_OWN[label] = own
    ok = gap <= P3_TOL && own <= 1e-5
    ok || println("  $label: the largest gap is $gap of the scale of the array, $own of that of a parameter")
    return ok
end
const P3_OWN = Dict{String, Float64}()
const P3_GAPS = Dict{String, Float64}()

# the derivatives of the model that make_fixtures.m keeps (each once, in the ascending order of the variables): (equation, column, parameter) => value
function p3_entries(t, shocks)
    d = Dict{NTuple{3, Int}, Float64}()
    for (e, i, k) in ((e, i, k) for (e, i) in enumerate(t.index) for k in shocks+1:size(t.d, 2))
        v = t.d[e, k]
        v == 0 || (d[(t.equation[e], foldl((c, j) -> c*t.nc + j - 1, sort(collect(i)); init = 0) + 1, k - shocks)] = v)
    end
    return d
end
function p3_compare_entries(label, t, shocks, rows, move)
    d = p3_entries(t, shocks)
    rows = p3_array(rows)[:, :, 1]
    y = rows[:, 4]
    keys = [Tuple(Int.(r[1:3])) for r in eachrow(rows)]
    # what MATLAB has as zero
    rest = setdiff(Base.keys(d), keys)
    return p3_compare(label, [get(d, k, 0.0) for k in keys], y, move) && all(k -> abs(d[k]) <= P3_TOL*maximum(abs, y), rest)
end

function p3_parameters(context, case)
    id(name) = context.symboltable[String(name)].orderintype
    return id.(split(case.parameters)), id.(split(case.stderr)), Tuple{Int, Int}[Tuple(id.(split(c, ':'))) for c in split(case.corr)]
end

@testset "derivatives of the decision rule of orders 2 and 3" begin
    @testset "$(case.name), order $order" for case in P3_CASES, order in parse.(Int, split(case.orders))
        fx = P3_MAT.matread(joinpath(P3_DIR, "$(case.name)_$order.mat"))
        p3_run(p3_text(case, order)) do context
            m = context.models[1]
            dr = p3_rule(context, order)
            @test dr.order == order
            ns, nx = dr.nspred, m.exogenous_nbr
            fields = order == 2 ? P3_RULE2 : (P3_RULE2..., P3_RULE3...)
            columns = Dict(q => p3_columns(q, ns, nx) for q in fields if q != "ghs2")
            matrix(q) = q == "ghs2" ? dr.ghs2 : getfield(dr, Symbol(q))[:, columns[q][1]]
            @testset "the point" begin
                @test all(q -> p3_compare("$(case.name) $order $q", matrix(q), fx["point"][q], nothing), fields)
                @test p3_compare("params", context.work.params, fx["point"]["params"], nothing)
            end
            parameters, stderr, corr = p3_parameters(context, case)
            shocks = length(stderr) + length(corr)
            start = vec(Float64.(fx["point"]["endo_start"]))
            before = deepcopy((context.work.params, m.Sigma_e, context.results.model_results[1].solution_derivatives))
            @testset "mode $mode" for mode in parse.(Int, split(case.modes))
                d = Dynare.higher_order_params_derivs(context, parameters, dr; stderr = stderr, corr = corr, mode = mode, steady_state_start = start,
                                                      options = Dynare.StochSimulOptions(order = order))
                y = fx[replace("mode_$mode", "-" => "m")]
                noise = get(fx, replace("noise_$mode", "-" => "m"), nothing)
                move(q) = noise === nothing ? nothing : noise["d" * q]
                @test p3_compare("$(case.name) $order mode $mode dYss", d.first.dYss, reshape(y["dYss"], :, length(parameters)), move("Yss"))
                for q in fields
                    x = q in ("ghx", "ghu") ? getfield(d.first, Symbol("d", q)) : getfield(d, Symbol("d", q))
                    if q == "ghs2"
                        @test p3_compare("$(case.name) $order mode $mode d$q", x, y["d" * q], move(q))
                        continue
                    end
                    kept, back = columns[q]
                    @test p3_compare("$(case.name) $order mode $mode d$q", x[:, kept, :], y["d" * q], move(q))
                    # the columns that are equal by symmetry
                    mode == 0 && @test maximum(abs, x .- x[:, kept[back], :]) <= 1e-10*maximum(abs, x)
                end
                @test p3_compare_entries("$(case.name) $order mode $mode dg2", d.g2, shocks, y["dg2"], noise === nothing ? nothing : noise["dg2"])
                order == 3 && @test p3_compare_entries("$(case.name) $order mode $mode dg3", d.g3, shocks, y["dg3"], noise === nothing ? nothing : noise["dg3"])
            end
            @test isequal(before, (context.work.params, m.Sigma_e, context.results.model_results[1].solution_derivatives))
        end
    end
end

@testset "the matrices with derivatives" begin
    # each operation against the derivative of the operation on matrices, by finite differences of matrices that are linear in two parameters
    D = Dynare.DerivedMatrix
    A0, A1 = [2.0 0.3; -0.4 1.5], [0.7 -0.2; 0.1 0.9]
    B0, B1 = [1.0 -0.6; 0.2 0.8], [0.3 0.5; -0.7 0.4]
    a, b = D(A0, cat(A1, zeros(2, 2); dims = 3)), D(B0, cat(zeros(2, 2), B1; dims = 3))
    @test a.d[2] === nothing && b.d[1] === nothing
    h = 1e-5
    for f in ((x, y) -> x*y, (x, y) -> x + y, (x, y) -> x - y, kron, (x, y) -> x\y, (x, y) -> vcat(x, y), (x, y) -> (x*y)', (x, y) -> reshape(x*y, 1, 4), (x, y) -> (x*y)[[2, 1, 1], :],
              (x, y) -> 3*x/2 - y, (x, y) -> [1.0 2.0; 3.0 4.0]*x*y, (x, y) -> kron(x, [1.0 2.0]), (x, y) -> kron([1.0 2.0], y))
        r = f(a, b)
        @test r.v ≈ f(A0, B0)
        for (k, (p, q)) in enumerate(((h, 0), (0, h)))
            difference = (f(A0 + p*A1, B0 + q*B1) - f(A0 - p*A1, B0 - q*B1))/2h
            @test maximum(abs, Dynare.derivatives_array(r)[:, :, k] - difference) < 1e-8
        end
    end
    X = D(reshape(collect(1.0:12.0), 1, 12), 1)
    # the column (i1, i2, i3) of the result, sizes 2, 2, 3: that of (i2, i1, i3)
    @test vec(Dynare.permuted(X, (2, 2, 3), (2, 1, 3)).v) == [1, 2, 3, 7, 8, 9, 4, 5, 6, 10, 11, 12]
end
