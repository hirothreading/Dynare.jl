# Parity test: the command identification at orders 2 and 3 and the derivatives of the pruned state space (src/identification/, src/pruned_state_space_derivs.jl), against MATLAB Dynare 7.2 with named
# corrections (corrected_order23.m and ../identification_strength/recorded_identification.m). Cases: cases.txt, pruned_cases.txt; fixtures: <case>.mat, pruned_<case>_<order>.mat, stock.csv, gaps.csv,
# margins.csv (make_fixtures.m, make_pruned.m, run by run_matlab.sh). What is compared and how: README.md. The .mod files run through dynare() in a temporary folder.
using Dynare
using Dynare.Printf: @printf
using Dynare.SparseArrays
using LinearAlgebra
using Test
include(joinpath(@__DIR__, "..", "measured_noise.jl"))   # the criterion for the modes with finite differences

const I3_DIR = @__DIR__
const I3_MAT = Dynare.MAT
i3_lines(file) = [l for l in eachline(joinpath(I3_DIR, file)) if !startswith(l, "#") && !isempty(strip(l))]
i3_fields(names, file) = [NamedTuple{names}(Tuple(String.(strip.(split(l, '|'))))) for l in i3_lines(file)]
const I3_CASES = i3_fields((:name, :model, :defines, :options), "cases.txt")
const I3_PRUNED = i3_fields((:name, :model, :defines, :orders, :obs, :stderr, :corr, :parameters, :lags, :kept), "pruned_cases.txt")

function i3_text(model, defines)
    return join("@#define " * replace(d, "=" => " = ") * "\n" for d in split(defines)) * read(joinpath(I3_DIR, model * ".mod"), String) * "\n"
end
# f(context, what was printed)
function i3_run(f, text, args...)
    return mktempdir() do tmp
        # the models of the other parity folders, at the same relative path
        for folder in ("identification", "params_derivs", "params_derivs_order23", "sw2007")
            symlink(joinpath(dirname(I3_DIR), folder), joinpath(tmp, folder))
        end
        cd(mkdir(joinpath(tmp, "run"))) do
            write("m.mod", text)
            context = open(io -> redirect_stdout(() -> dynare("m.mod", "stoponerror", args...), io), "out.txt", "w")
            context isa Dynare.Context || error("the preprocessor stopped")
            f(context, read("out.txt", String))
        end
    end
end

i3_matrix(x::Number) = fill(Float64(x), 1, 1)
i3_matrix(x::AbstractVector) = reshape(Float64.(x), :, 1)
i3_matrix(x::AbstractMatrix) = Matrix{Float64}(x)
i3_matrix(x::AbstractArray) = reshape(Float64.(x), size(x, 1), :)
# MATLAB's row vectors: columns here
i3_shape(x, y) = size(x) == size(y) ? y : isempty(x) && isempty(y) ? x : length(x) == length(y) ? reshape(y, size(x)) : y

"""
|x - y| <= tol times the scale of each column of `y`: its largest element, but not below 1e-6 of the largest one of the matrix. Prints the largest gap when it is above.
"""
function i3_close(label, x, y, tol; scale = nothing, move = nothing)
    x = i3_matrix(x)
    y = i3_shape(x, i3_matrix(y))
    if size(x) != size(y) || isnan.(x) != isnan.(y)
        println("  $label: sizes $(size(x)) and $(size(y)), or not the same NaN")
        return false
    end
    isempty(y) && return true
    finite(v) = maximum(abs, filter(!isnan, v); init = 0.0)
    top = max(finite(vec(y)), floatmin())
    s = scale === nothing ? [max(finite(c), 1e-6*top) for c in eachcol(y)] : fill(scale, size(y, 2))
    if move !== nothing
        plain = tol .* repeat(s', size(y, 1), 1)
        return measured_noise_check(label, vec(x), vec(y), Float64.(vec(i3_matrix(move))); plain = vec(plain)).ok
    end
    gap = finite(vec((x .- y) ./ s'))
    I3_GAPS[label] = gap/tol
    gap <= tol || @printf("  %s: the largest gap is %.2g, the tolerance %.1g\n", label, gap, tol)
    return gap <= tol
end
const I3_GAPS = Dict{String, Float64}()
function i3_equal(label, x, y)
    x = i3_matrix(x)
    x == i3_shape(x, i3_matrix(y)) && return true
    println("  $label: $(size(x)) and $(size(i3_matrix(y))), ", length(x) == length(y) ? "different in $(count(vec(x) .!= vec(i3_matrix(y)))) elements" : "different sizes")
    return false
end
i3_condition(x, y) = isequal(x, y) || abs(inv(x) - inv(y)) <= max(1e-6*inv(y), 1e-13)

const I3_EXACT = ("rank", "ind0", "ino", "jweak", "jweak_pair", "minimal_state_space", "flag_score")

"""
Compares a criterion of Dynare.jl with MATLAB's, one @test per field. The Jacobians at 1e-8 of the largest element of their column, with finite differences and at order 3
(README.md) by the measured-noise criterion with MATLAB's own moves `noise`; not compared, by cause: the collinearity coefficients and the condition number of a matrix without full rank.
"""
function i3_compare(name, criterion, ide, fx, mode, noise = Dict())
    haskey(fx, "rank") || return @test !haskey(ide, :rank)
    tol = 1e-8
    deficient = haskey(fx, "ino") && (0 in fx["ind0"] || fx["ino"] > 0)
    nullity = haskey(fx, "indno") ? size(i3_matrix(fx["indno"]), 1) - (0 in fx["ind0"]) : 0
    for (field, y) in fx
        # with finite differences the column of a parameter that is not identified is made of noise, which decides the sets
        mode < 0 && deficient && field in ("ind0", "indno", "jweak", "jweak_pair") && continue
        l = "$name $criterion $field"
        move = get(noise, field, nothing)
        x = field == "singular_values" ? svdvals(ide.dMINIMAL) : ide[Symbol(field)]
        if field in I3_EXACT || startswith(field, "ind_")
            @test i3_equal(l, x, y)
        elseif field == "indno"
            m, y = i3_matrix(x), i3_matrix(y)
            # with several null vectors, their basis, and so the sets, depend on the LAPACK library
            @test isempty(m) && isempty(y) || size(m) == size(y) && (nullity <= 1 ? m == y : any(!iszero, m; dims = 1) == any(!iszero, y; dims = 1))
        elseif field == "problpars"
            @test length(x) == length(y) && all(isempty(b) ? isempty(a) : a == i3_shape(a, i3_matrix(b)) for (a, b) in zip(x, vec(y)))
        elseif field == "pars"
            @test all(isequal(Float64.(vec(collect(x[i, k]))), vec(i3_matrix(y[i, k]))) for i in axes(y, 1), k in axes(y, 2))
        elseif field == "cond"
            deficient || mode < 0 || @test i3_condition(only(x), only(y))
        elseif field in ("Mco", "Pco", "cosndMOMENTS")
            (deficient && field != "cosndMOMENTS") || @test i3_close(l, x, y, 10tol; scale = 1.0, move = move)
        elseif field == "dDYNAMIC"
            I, J, V = findnz(sparse(x))
            m = sparse(Int.(y[:, 1]), Int.(y[:, 2]), y[:, 3], size(x)...)
            scale = [max(maximum(abs, nonzeros(m[:, j]); init = 0.0), 1e-6*maximum(abs, y[:, 3])) for j in axes(m, 2)]
            own = sparse(I, J, V, size(x)...)
            # the elements that are zero in MATLAB
            rest = own - own .* (m .!= 0)
            @test all(j -> maximum(abs, nonzeros(rest[:, j]); init = 0.0) <= tol*scale[j], axes(rest, 2))
            at(k) = own[Int(y[k, 1]), Int(y[k, 2])]
            s = [scale[Int(j)] for j in y[:, 2]]
            @test i3_close(l, [at(k) for k in axes(y, 1)] ./ s, y[:, 3] ./ s, tol; scale = 1.0, move = move === nothing ? nothing : vec(i3_matrix(move)) ./ s)
        elseif field == "AHess"
            δ = sqrt.(diag(y))
            @test i3_close(l, x ./ (δ*δ'), y ./ (δ*δ'), 1e-6; scale = 1.0)
        elseif startswith(field, "ide_strength") || field in ("deltaM", "deltaM_prior") || startswith(field, "si_")
            x, y = vec(i3_matrix(x)), vec(i3_matrix(y))
            gap = maximum(isequal(a, b) || a == b ? 0.0 : isnan(a) || isnan(b) ? Inf : abs(a - b)/abs(b) for (a, b) in zip(x, y))
            gap <= 1e-6 || println("  $l: the largest relative gap is $gap")
            @test gap <= 1e-6
        elseif field == "singular_values"
            @test i3_close(l, x, y, 1e-9; move = move)
        elseif field == "dREDUCEDFORM" && size(y, 2) < size(x, 2)
            @test i3_close(l, x[:, [1, 2, 3, end - 1, end]], y, tol; move = move)
        elseif field in ("REDUCEDFORM", "DYNAMIC")
            # the elements of the rows that are used: each with the scale of the largest one
            @test i3_close(l, x, y, 1e-9; move = move)
        else
            @test i3_close(l, x, y, tol; move = move)
        end
    end
end

# what the commands print, without the lines about the derivatives that only MATLAB or only a figure has
i3_report(text) = strip(join(rstrip.(split(replace(text, r"^\[Warning: Some of the parameters.*?\]\s*?\n"ms => ""), '\n')), "\n"))
i3_options(text) = Dict{String, Any}(length(q) == 1 ? q[1] => true : q[1] => something(tryparse(Int, q[2]), tryparse(Float64, q[2]), q[2])
                                     for q in (String.(strip.(split(o, '='))) for o in split(text, ',') if !isempty(strip(o))))
# a command with the given random numbers: the results and what it prints
function i3_identification(context, options, draws = Dynare.IdentificationDraws())
    file, io = mktemp()
    r = redirect_stdout(() -> Dynare.identification!(context, Dict{String, Any}("options" => merge(i3_options(options), Dict{String, Any}("nograph" => true))); draws = draws), io)
    close(io)
    return r, read(file, String)
end
function i3_draws(fx)
    normals = haskey(fx, "normals") ? [Matrix{Float64}(fx["normals"][:, :, k]) ./ 1e6 for k in axes(fx["normals"], 3)] : Matrix{Float64}[]
    prior = haskey(fx, "prior") ? [Vector{Float64}(c) for c in eachcol(fx["prior"])] : Vector{Float64}[]
    return Dynare.IdentificationDraws(normals = normals, prior = prior)
end

# the spectrum of these cases is compared by its matrix only: with finite differences its smallest singular values (2.6e-8 and 1.2e-6) are within a factor of the noise, and with MATLAB's Kronecker products
# (mode 1) the rounding errors decide whether two proportional columns count as collinear (a correlation of 1 within tol_rank)
const I3_MATRIX_ONLY = ("as2007_3_spectrum_m1", "as2007_3_spectrum_1")
const I3_CRITERIA = ("reducedform", "dynamic", "moments", "spectrum", "minimal")

@testset "identification at orders 2 and 3" begin
@testset "$model $defines" for (model, defines) in unique((c.model, c.defines) for c in I3_CASES)
    cases = filter(c -> (c.model, c.defines) == (model, defines) && isfile(joinpath(I3_DIR, c.name * ".mat")), I3_CASES)
    isempty(cases) && continue
    # (the preprocessor writes the derivatives of the model up to the largest order of the commands)
    i3_run(i3_text(model, defines) * "identification(order=3, no_identification_strength, no_identification_minimal, no_identification_moments, no_identification_reducedform, " *
           "no_identification_spectrum, nograph);") do context, text
        before = deepcopy((context.work.params, context.models[1].Sigma_e))
        @testset "$(c.name)" for c in cases
            fx = I3_MAT.matread(joinpath(I3_DIR, c.name * ".mat"))
            draws = i3_draws(fx)
            r, text = i3_identification(context, c.options, draws)
            @test isequal(before, (context.work.params, context.models[1].Sigma_e))
            # as many random numbers as MATLAB
            @test isempty(draws.normals) && isempty(draws.prior)
            @test i3_close("$(c.name) params", r.params, vec(i3_matrix(fx["params"])), 1e-9)
            @test r.options.analytic_derivation_mode == fx["mode"] && r.options.order == (occursin("order=2", c.options) ? 2 : 3)
            if c.name in I3_MATRIX_ONLY
                for q in ("dSPECTRUM_NO_MEAN", "dSPECTRUM")
                    @test i3_close("$(c.name) $q", r.ide_spectrum[Symbol(q)], fx["spectrum"][q], 1e-8; move = haskey(fx, "noise") ? fx["noise"]["spectrum"][q] : nothing)
                end
                continue
            end
            for criterion in I3_CRITERIA
                i3_compare(c.name, criterion, getfield(r, Symbol("ide_", criterion)), get(fx, criterion, Dict{String, Any}()), fx["mode"], get(get(fx, "noise", Dict()), criterion, Dict()))
            end
            @test haskey(get(fx, "hess", Dict()), "rank") == !isempty(r.ide_hess)
            isempty(r.ide_hess) || i3_compare(c.name, "hess", r.ide_hess, fx["hess"], fx["mode"])
            own, matlab = i3_report(text), i3_report(fx["report"])
            if fx["mode"] < 0 && any(k -> haskey(get(fx, k, Dict()), "ino") && (fx[k]["ino"] > 0 || 0 in fx[k]["ind0"]), I3_CRITERIA)
                # (the sets that i3_compare leaves out: the text up to the first criterion)
                own, matlab = (first(split(t, "\nREDUCED-FORM:")) for t in (own, matlab))
            end
            own == matlab || foreach(((a, b),) -> a == b || println("  $(c.name), Dynare.jl prints: $a\n  MATLAB: $b"), zip(split(own, '\n'), split(matlab, '\n')))
            @test own == matlab
            @test (r.sample === nothing) == !haskey(fx, "sample")
            haskey(fx, "sample") || continue
            y = fx["sample"]
            @test i3_close("$(c.name) pdraws", r.sample.pdraws, y["pdraws"], 1e-14)
            for (k, ide) in (("moments", r.sample.IDE_MOMENTS), ("reducedform", r.sample.IDE_REDUCEDFORM), ("dynamic", r.sample.IDE_DYNAMIC), ("spectrum", r.sample.IDE_SPECTRUM), ("minimal", r.sample.IDE_MINIMAL))
                @test haskey(y, k) == haskey(ide, :rank)
                for q in ("rank", "ino", "ind0", "minimal_state_space")
                    # (MATLAB repeats the number of the sets in columns)
                    haskey(get(y, k, Dict()), q) && @test i3_equal("$(c.name) sample $k $q", ide[Symbol(q)], q == "ino" ? i3_matrix(y[k][q])[:, 1] : y[k][q])
                end
                haskey(get(y, k, Dict()), "cond") && @test all(i3_condition(a, b) for (a, b) in zip(ide.cond, vec(i3_matrix(y[k]["cond"]))))
                haskey(get(y, k, Dict()), "S") && @test all(abs.(ide.S .- y[k]["S"]) .<= 1e-6 .* y[k]["S"])
            end
        end
    end
end
end

# the decision rule of the context at the order of its last solution
function i3_rule(context, order)
    r = context.results.model_results[1]
    return Dynare.StochSimulDecisionRule(context.models[1], r.solution_derivatives, order, copy(r.trends.endogenous_steady_state))
end

@testset "the pruned state space and its derivatives" begin
    @testset "$(c.name), order $order" for c in I3_PRUNED, order in parse.(Int, split(c.orders))
        fx = I3_MAT.matread(joinpath(I3_DIR, "pruned_$(c.name)_$order.mat"))
        i3_run(i3_text(c.model, c.defines) * "stoch_simul(order=$order, irf=0, noprint, nomoments, nograph);\n") do context, _
            id(name) = context.symboltable[String(name)].orderintype
            dr = i3_rule(context, order)
            Σ = context.models[1].Sigma_e
            D = Dynare.higher_order_params_derivs(context, id.(split(c.parameters)), dr; stderr = id.(split(c.stderr)), corr = Tuple{Int, Int}[Tuple(id.(split(x, ':'))) for x in split(c.corr)],
                                                  steady_state_start = vec(i3_matrix(fx["endo_start"])), options = Dynare.StochSimulOptions(order = order))
            nlags = parse(Int, c.lags)
            indy = dr.inv_order_var[id.(split(c.obs))]
            P = Dynare.pruned_state_space_derivatives(dr, Σ, D, indy, nlags)
            np = size(P.dA, 3)
            # the values are those of the function without derivatives
            Q = Dynare.pruned_state_space_system(dr, Σ, indy, nlags)
            for q in setdiff(keys(Q), (:E_inovzlag1,))
                @test i3_close("$(c.name) $order own $q", P[q], Q[q], 1e-12)
            end
            top(y) = max(maximum(abs, y; init = 0.0), floatmin())
            for q in (:A, :B, :C, :D, :c, :d, :Varinov, :E_y, :Var_y, :Var_yi, :Corr_y, :Corr_yi)
                y = fx[String(q)]
                @test i3_close("$(c.name) $order $q", P[q], y, 1e-9; scale = top(y))
            end
            for (j, k) in enumerate(Int.(vec(i3_matrix(fx["kept"])))), q in ("dA", "dB", "dVarinov")
                y = Matrix(vec(fx[q])[j])
                # (not below 1e-6 of the matrix itself: derivatives that are zero but for the rounding errors)
                @test i3_close("$(c.name) $order $q $k", P[Symbol(q)][:, :, k], y, 1e-9; scale = max(top(y), 1e-6*top(P[Symbol(q[2:end])])))
            end
            if order == 3
                W = fx["white"]
                for q in ("A", "C", "Varinov")
                    @test i3_close("$(c.name) $order white $q", P.spectral[Symbol(q)], Matrix(W[q]), 1e-9; scale = top(Matrix(W[q])))
                    for (j, k) in enumerate(Int.(vec(i3_matrix(fx["kept"]))))
                        y = Matrix(vec(W["d" * q])[j])
                        @test i3_close("$(c.name) $order white d$q $k", P.spectral[Symbol("d", q)][:, :, k], y, 1e-9; scale = max(top(y), 1e-6*top(Matrix(W[q]))))
                    end
                end
            end
            # the integral of the spectral density is the variance: with the innovations as they are, at order 2 only
            S = P.spectral
            integral(A, C, V) = C*Dynare.disclyap_doubling(A, P.B*V*P.B')*C' + P.D*V*P.D'
            @test i3_close("$(c.name) $order integral of the spectrum", integral(S.A, S.C, S.Varinov), P.Var_y, 1e-9; scale = top(P.Var_y))
            # (the difference is small in the NKM and fs2000)
            order == 3 && c.name in ("as2007", "brock_mirman") && @test maximum(abs, integral(P.A, P.C, P.Varinov) - P.Var_y) > 0.1*top(P.Var_y)
            for q in ("dC", "dD", "dc", "dd", "dE_y", "dVar_y", "dVar_yi", "dCorr_y", "dCorr_yi")
                y = reshape(i3_matrix(fx[q]), :, np)
                x = reshape(copy(P[Symbol(q)]), :, np)
                if q == "dCorr_y"
                    # MATLAB has the derivatives of the variances on the diagonal
                    n = length(indy)
                    diagonal = [i + (i - 1)*n for i in 1:n]
                    @test maximum(abs, x[diagonal, :]) <= 1e-12*top(y)
                    x[diagonal, :] = reshape(P.dVar_y, :, np)[diagonal, :]
                end
                @test i3_close("$(c.name) $order $q", x, y, 1e-9; scale = top(y))
            end
        end
    end
end

@testset "identification at orders 2 and 3: limits and messages" begin
    stock = i3_lines("stock.csv")
    @testset "a linear model is analysed at order 1" begin
        # MATLAB stops (pydynare's DYNARE_BUGS.md, #979)
        @test any(l -> startswith(l, "sw_2,ERROR,[get_perturbation_params_derivs"), stock)
        options = only(c.options for c in I3_CASES if c.name == "sw_2")
        i3_run(i3_text("sw2007", "") * "identification($options, grid_nbr=20, nograph);\n") do context, text
            @test !occursin("Pruned State Space System", text)
            a = Dynare.identification_results(context)
            b, _ = i3_identification(context, replace(options, "order=2" => "order=1") * ", grid_nbr=20")
            @test a.options.order == b.options.order == 1
            @test a.ide_moments.rank == b.ide_moments.rank && a.ide_moments.dMOMENTS == b.ide_moments.dMOMENTS && a.ide_reducedform.dREDUCEDFORM == b.ide_reducedform.dREDUCEDFORM
        end
    end
    @testset "the command in the file" begin
        i3_run(i3_text("BrockMirman", "") * "identification(order=2, no_identification_strength, tol_rank=1e-8, grid_nbr=100, nograph);\n") do context, text
            @test occursin("Based on Pruned State Space System (order=2)", text)
            r = Dynare.identification_results(context)
            # log(C) and log(K) are linear in the states and the shock: ghs2 = 0; the standard error and sigA enter as a product
            @test r.options.order == 2 && r.ide_moments.rank == 4 && r.ide_moments.ino == 1
            run(options...) = redirect_stdout(() -> Dynare.identification!(context, Dict{String, Any}("options" => Dict{String, Any}("nograph" => true, options...))), devnull)
            @test_throws "order = 4 is not supported: the orders are 1, 2 and 3" run("order" => 4)
            @test_throws "order = 3 needs the derivatives of order 3 of the model" (rm(joinpath("m", "model", "julia", "SparseDynamicG3!.jl"); force = true); run("order" => 3))
        end
    end
    @testset "errors of the kernels" begin
        i3_run(i3_text("BrockMirman", "") * "stoch_simul(order=2, irf=0, noprint, nomoments, nograph);\n") do context, _
            dr = i3_rule(context, 2)
            derivs(; kwargs...) = Dynare.higher_order_params_derivs(context, [1], dr; kwargs...)
            @test_throws "options of order 3" derivs(options = Dynare.StochSimulOptions(order = 3))
            @test_throws "loglinear" derivs(options = Dynare.StochSimulOptions(order = 2, loglinear = true))
            @test_throws "the modes are 0, 1, -1 and -2" derivs(mode = 3)
            first_order = Dynare.StochSimulDecisionRule(context.models[1], context.results.model_results[1].solution_derivatives[1:1], 1, dr.ys)
            @test_throws "the orders are 2 and 3" Dynare.higher_order_params_derivs(context, [1], first_order)
        end
    end
end
