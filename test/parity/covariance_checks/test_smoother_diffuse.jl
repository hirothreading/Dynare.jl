# Parity test against MATLAB Dynare 7.2: the diffuse Kalman smoother (calib_smoother and estimation with
# diffuse_filter) in diffuse periods where no nonstationary variable is observed (Finf = 0), with a unit root that
# is not observed, and the smoothed measurement errors of missing observations. MATLAB: DsgeSmoother.m,
# missing_DiffuseKalmanSmootherH1_Z.m (kalman_algo 3, multivariate), missing_DiffuseKalmanSmootherH3_Z.m
# (kalman_algo 4, univariate). Dynare.jl: diffuse_smoother_results (src/filters/kalman/kalman.jl), KalmanFilterTools'
# diffuse_kalman_smoother!. Cases (cases_smoother_diffuse.txt), fixtures and how to regenerate them: README.md here,
# "The diffuse smoother".
# In exact arithmetic MATLAB's two smoothers are the same smoother. H1_Z has bugs in the periods with Finf = 0
# (CSD_FINF0) and H3_Z one, in the variances only (CSD_N1): every result of Dynare.jl is compared with both,
# <case> (H1_Z) and <case>_ka4 (H3_Z), with @test_broken where the bugs spoil it. Where both are right MATLAB's agree
# to 2.3e-16. H3_Z's bug also reaches the fixtures of kalman_algo 3 where MATLAB switches to H3_Z (Finf singular,
# code 420: the dsum cases). Where the variances of both fixtures are spoiled they are compared with the variance
# from its definition instead (csd_definition_variance).
# Beside that, every result that the bugs spoil is compared with MATLAB with the bugs corrected
# (../_common/use_fixed_diffuse_smoother72.m, fixtures_smoother_diffuse_fixed.csv; README.md, "The diffuse smoother with the
# corrected lines").
# Tolerance: |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|) for every number, and the same NaN.
using Dynare
using CSV
using Dynare.Printf: @printf
using Test

const CSD_DIR = @__DIR__
const CSD_TOL = 1e-9

const CSD_FINF0 = "bugs of missing_DiffuseKalmanSmootherH1_Z.m in a diffuse period with Finf = 0: atilde is not set, so that " *
                  "the updated states and the next prediction are 0; -Lstar'*r0 for +Lstar'*r0; T'*N_2*T' for T'*N_2*T; r0 is " *
                  "0 if nothing is observed"
const CSD_SERIES = ("SmoothedVariables", "UpdatedVariables", "FilteredVariables", "SmoothedShocks", "SmoothedMeasurementErrors",
                    "FilteredVariablesKStepAhead.step3", "Smoother.Init_State_Vector")
# (case, object) => reason: tested with @test_broken against the multivariate fixture
const CSD_KNOWN = Dict{Tuple{String, String}, String}()
for c in ("d3m_ok", "d3m_me", "d3m_mecor", "d3e_ok", "d3e_me", "d3e_mecor", "est_d3m", "d3x_missing"), o in CSD_SERIES
    CSD_KNOWN[(c, o)] = CSD_FINF0
end
for c in ("d3e_ok", "d3e_me", "d3e_mecor")
    CSD_KNOWN[(c, "Smoother.State_uncertainty")] = CSD_FINF0
end
const CSD_N1 = "missing_DiffuseKalmanSmootherH3_Z.m leaves N_1 unchanged at an observation with Finf = 0 before the diffuse " *
               "phase ends, where N_1*L_i is right (KalmanFilterTools' test_diffuse_finf0.jl and " *
               "test_diffuse_variance_selection.jl have the smoother from its definition)"
for c in ("d3m_ok_ka4", "d3m_me_ka4", "d3e_ok_ka4", "d3e_me_ka4", "est_d3m_ka4")
    CSD_KNOWN[(c, "Smoother.State_uncertainty")] = CSD_N1
end
# Finf is singular in the only diffuse period of these cases: MATLAB runs H3_Z with kalman_algo 3 too (code 420), so
# that both fixtures have its bug. Until KalmanFilterTools' univariate step was corrected (N1*L_i) it had the same bug
# and these six checks passed.
for c in ("dsum_ok", "dsum_me", "est_dsum"), k in (c, c * "_ka4")
    CSD_KNOWN[(k, "Smoother.State_uncertainty")] = CSD_N1
end
# the first periods of the sample, for the variances from their definition
const CSD_DEFINITION_PERIODS = 8

function csd_gap(julia, matlab)
    isequal(julia, matlab) && return 0.0
    g = abs(julia - matlab) / max(1.0, abs(matlab))
    return isnan(g) ? Inf : g
end

function csd_cases()
    cases = Pair{String, Vector{String}}[]
    for l in eachline(joinpath(CSD_DIR, "cases_smoother_diffuse.txt"))
        if startswith(l, "===")
            push!(cases, String(strip(split(l[4:end], '|')[1])) => String[])
        elseif !startswith(l, "#") && !isempty(strip(l))
            push!(cases[end][2], l)
        end
    end
    return cases
end

# ragged rows case,object,variable,v1,...
function csd_values()
    fx = Dict{String, Vector{Tuple{String, String, Vector{Float64}}}}()
    for l in eachline(joinpath(CSD_DIR, "fixtures_smoother_diffuse.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        push!(get!(fx, String(f[1]), []), (String(f[2]), String(f[3]), parse.(Float64, f[4:end])))
    end
    return fx
end

# the corrected MATLAB: (set, case) => rows as csd_values, set h3_n1 (missing_DiffuseKalmanSmootherH3_Z.m) or h1 (H1_Z)
function csd_fixed_values()
    fx = Dict{Tuple{String, String}, Vector{Tuple{String, String, Vector{Float64}}}}()
    for l in eachline(joinpath(CSD_DIR, "fixtures_smoother_diffuse_fixed.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        push!(get!(fx, (String(f[1]), String(f[2])), []), (String(f[3]), String(f[4]), parse.(Float64, f[5:end])))
    end
    return fx
end

function csd_run(name, lines)
    mktempdir() do tmp
        for f in readdir(CSD_DIR; join = true)
            (endswith(f, ".inc") || startswith(basename(f), "ccs_diffuse") || startswith(basename(f), "ccsd_")) && cp(f, joinpath(tmp, basename(f)))
        end
        write(joinpath(tmp, name * ".mod"), join(lines, "\n") * "\n")
        redirect_stdout(devnull) do
            cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp)
        end
    end
end

# estimation's option kalman_algo
function csd_kalman_algo!(context, algo)
    o = context.work.likelihood
    context.work.likelihood = Dynare.LikelihoodOptions(; (f => (f == :kalman_algo ? algo : getfield(o, f)) for f in fieldnames(typeof(o)))...)
end

# the observations of the last smoother (variable × period)
csd_observations(context) = map(x -> ismissing(x) || isnan(x) ? missing : Float64(x), permutedims(Matrix(context.work.data)))

# the state space of diffuse_smoother_results
function csd_state_space(context)
    model = context.models[1]
    lre = context.results.model_results[1].linearrationalexpectations
    varobs = context.work.observed_variables
    Y = csd_observations(context)
    ny = size(Y, 1)
    ns = model.endogenous_nbr
    ids = [context.symboltable[String(v)].orderintype for v in varobs]
    Z = zeros(ny, ns)
    for i in 1:ny
        Z[i, ids[i]] = 1.0
    end
    H = Matrix{Float64}(context.work.Sigma_m)
    T = zeros(ns, ns)
    T[:, model.i_bkwrd_b] .= lre.g1_1
    R = Matrix{Float64}(lre.g1_2)
    Q = Matrix{Float64}(model.Sigma_e)
    Pstar0, Pinf0 = Dynare.compute_Pinf_Pstar(ids, T, R, Q, 1 + 1e-6)
    return (Y = Y, Z = Z, H = H, T = T, R = R, Q = Q, Pstar0 = Pstar0, Pinf0 = Pinf0)
end

# Var(y_t | all data): the commands don't give it with the diffuse filter; KalmanFilterTools' smoother on the state
# space of diffuse_smoother_results, from the variance T*Pstar*T' + R*Q*R' of period 1. `periods`: the sample cut
# to its first periods
function csd_state_uncertainty(context, periods = nothing)
    D = Dynare
    m = csd_state_space(context)
    Z, H, T, R, Q, Pstar0, Pinf0 = m.Z, m.H, m.T, m.R, m.Q, m.Pstar0, m.Pinf0
    Y = periods === nothing ? m.Y : m.Y[:, 1:periods]
    ny, nobs = size(Y)
    ns, np = size(R)
    pattern = [findall(!ismissing, view(Y, :, t)) for t in 1:nobs]
    P, Pinf, V = zeros(ns, ns, nobs + 1), zeros(ns, ns, nobs + 1), zeros(ns, ns, nobs)
    if iszero(Pinf0)
        P[:, :, 1] = Pstar0
        D.kalman_smoother!(Y, zeros(ny), Z, H, zeros(ns), T, R, Q, zeros(ns, nobs + 1), zeros(ns, nobs), P, zeros(ns, ns, nobs + 1),
                           zeros(ns, nobs), zeros(ny, nobs), zeros(np, nobs), V, zeros(ny, ny, 0), zeros(np, np, 0), 1, nobs, 0,
                           D.KalmanSmootherWs{Float64, Int64}(ny, ns, np, nobs), pattern)
    else
        P[:, :, 1] = T * Pstar0 * T' + R * Q * R'
        Pinf[:, :, 1] = Pinf0
        D.diffuse_kalman_smoother!(Y, zeros(ny), Z, H, zeros(ns), T, R, Q, zeros(ns, nobs + 1), zeros(ns, nobs), Pinf,
                                   zeros(ns, ns, nobs + 1), P, zeros(ns, ns, nobs + 1), zeros(ns, nobs), zeros(ny, nobs),
                                   zeros(np, nobs), V, zeros(ny, ny, 0), zeros(np, np, 0), 1, nobs, 0, 1e-6,
                                   D.DiffuseKalmanSmootherWs{Float64, Int64}(ny, ns, np, nobs), pattern)
    end
    return V
end

# Var(state_t | y_1, ..., y_n) from its definition, n = CSD_DEFINITION_PERIODS: Gaussian conditioning with the variance
# P1 + kappa*Pinf in period 1 gives V + kappa*W + O(1/kappa); V, the part that the diffuse smoothers give, from two
# values of kappa in high precision (as finite_part of KalmanFilterTools' test_diffuse_variance_selection.jl)
function csd_definition_variance(context; kappa = big(10.0)^25)
    m = csd_state_space(context)
    Y = m.Y[:, 1:CSD_DEFINITION_PERIODS]
    nobs, ns = size(Y, 2), size(m.T, 1)
    block(t) = (ns * (t - 1) + 1):(ns * t)
    rows = [(i, t) for t in 1:nobs for i in axes(Y, 1) if !ismissing(Y[i, t])]
    T, RQR = big.(m.T), big.(m.R) * big.(m.Q) * big.(m.R)'
    P1 = T * big.(m.Pstar0) * T' + RQR
    function conditional(k)
        W = zeros(BigFloat, ns * nobs, ns * nobs)
        P = P1 + k * big.(m.Pinf0)
        for t in 1:nobs
            C = copy(P)
            for s in t:nobs
                W[block(s), block(t)] = C
                W[block(t), block(s)] = C'
                C = T * C
            end
            P = T * P * T' + RQR
        end
        ZZ = zeros(BigFloat, length(rows), ns * nobs)
        for (j, (i, t)) in enumerate(rows)
            ZZ[j, block(t)] = m.Z[i, :]
        end
        HH = [t == s ? big(m.H[i, j]) : big(0.0) for (i, t) in rows, (j, s) in rows]
        G = W * ZZ'
        return W - G * ((ZZ * G + HH) \ G')
    end
    V = 2 * conditional(kappa) - conditional(2 * kappa)
    return cat([Float64.(V[block(t), block(t)]) for t in 1:nobs]...; dims = 3)
end

function csd_julia_value(s, V, object, name)
    endo(n) = findfirst(==(n), s.endogenous_names)
    object == "SmoothedVariables" && return s.smoothed_variables[:, endo(name)]
    object == "UpdatedVariables" && return s.updated_variables[:, endo(name)]
    object == "FilteredVariables" && return s.filtered_variables[:, endo(name)]
    object == "SmoothedShocks" && return s.smoothed_shocks[:, findfirst(==(name), s.exogenous_names)]
    object == "SmoothedMeasurementErrors" && return s.smoothed_measurement_errors[:, findfirst(==(name), s.observed_names)]
    object == "Smoother.Init_State_Vector" && return s.initial_state
    object == "FilteredVariablesKStepAhead.step3" && return s.filtered_variables_k_step_ahead[3, endo(name), :]
    a, b = split(name, ':')
    object == "Smoother.State_uncertainty" && return V[endo(a), endo(b), :]
    error("unknown fixture object $object")
end

function csd_gaps(s, V, rows)
    gaps = Dict{String, Float64}()
    for (object, var, m) in rows
        j = csd_julia_value(s, V, object, var)
        @test length(j) == length(m)
        length(j) == length(m) || continue
        gaps[object] = max(get(gaps, object, 0.0), maximum(csd_gap.(j, m)))
    end
    return sort(collect(gaps))
end

@testset "Diffuse smoother: Finf = 0, unobserved unit roots, missing measurement errors (MATLAB Dynare 7.2)" begin
    fx = csd_values()
    info = Dict((r.case, r.quantity) => string(coalesce(r.text, ""))
                for r in CSV.File(joinpath(CSD_DIR, "fixtures_smoother_diffuse_info.csv"); comment = "#", types = String))
    largest, largest_multivariate, largest_definition, largest_fixed = 0.0, 0.0, 0.0, 0.0
    fixed = csd_fixed_values()
    fixed_info = Dict((String(r.set), String(r.case), String(r.quantity)) => Float64(r.value)
                      for r in CSV.File(joinpath(CSD_DIR, "fixtures_smoother_diffuse_fixed_info.csv"); comment = "#"))
    # every result of the stock fixtures marked in CSD_KNOWN is in the corrected ones (CSD_KNOWN also names results that a
    # case doesn't have, such as measurement errors)
    marked = [k for k in keys(CSD_KNOWN) if any(x -> x[1] == k[2], fx[k[1]])]
    @test length(marked) == 54
    @test issubset(marked, Set((c, x[1]) for ((_, c), rows) in fixed for x in rows))
    @testset "$name" for (name, lines) in csd_cases()
        ka4 = name * "_ka4"
        @test info[(name, "status")] == info[(ka4, "status")] == "ok"
        context = csd_run("s_" * name, lines)
        results = context.results.model_results[1]
        s = results.estimation.smoother
        V = csd_state_uncertainty(context)

        # where MATLAB's bugs spoil the variances of both fixtures: the variance from its definition
        if haskey(CSD_KNOWN, (name, "Smoother.State_uncertainty")) && haskey(CSD_KNOWN, (ka4, "Smoother.State_uncertainty"))
            g = maximum(csd_gap.(csd_state_uncertainty(context, CSD_DEFINITION_PERIODS), csd_definition_variance(context)))
            @printf("  %-12s %-34s against the definition (first %d periods), gap %.1e\n", name, "Smoother.State_uncertainty",
                    CSD_DEFINITION_PERIODS, g)
            largest_definition = max(largest_definition, g)
            @test g <= CSD_TOL
        end

        # MATLAB's multivariate smoother (or the univariate one after code 420)
        for (object, g) in csd_gaps(s, V, fx[name])
            if haskey(CSD_KNOWN, (name, object))
                @printf("  %-12s %-34s multivariate smoother of MATLAB, known difference, gap %.1e\n", name, object, g)
                @test_broken g <= CSD_TOL
            else
                largest_multivariate = max(largest_multivariate, g)
                g <= CSD_TOL || @printf("  %-12s %-34s gap %.1e\n", name, object, g)
                @test g <= CSD_TOL
            end
        end

        # MATLAB's univariate smoother: the same results, but the smoothed measurement errors of missing
        # observations if they are correlated (NaN with kalman_algo 3)
        s3 = s
        if !startswith(name, "est_")
            # kalman_algo = 4 is an option of estimation only on this path
            csd_kalman_algo!(context, 4)
            s, _, _ = Dynare.diffuse_smoother_results(context, csd_observations(context))
        end
        for (object, g) in csd_gaps(s, V, fx[ka4])
            if haskey(CSD_KNOWN, (ka4, object))
                @printf("  %-12s %-34s univariate smoother of MATLAB, known difference, gap %.1e\n", ka4, object, g)
                @test_broken g <= CSD_TOL
                continue
            end
            largest = max(largest, g)
            g <= CSD_TOL || @printf("  %-12s %-34s gap %.1e\n", ka4, object, g)
            @test g <= CSD_TOL
        end

        # MATLAB with its bugs corrected, the same results without exception
        for (set, c) in sort([k for k in keys(fixed) if k[2] in (name, ka4)])
            for (object, g) in csd_gaps(c == name ? s3 : s, V, fixed[(set, c)])
                largest_fixed = max(largest_fixed, g)
                g <= CSD_TOL || @printf("  %-12s %-34s corrected MATLAB (%s), gap %.1e\n", c, object, set, g)
                @test g <= CSD_TOL
            end
            # in MATLAB the corrected N_1 line moves no series, and it moves the variances counted here (the committed
            # fixture of the stock run against the corrected one)
            set == "h3_n1" || continue
            @test fixed_info[(set, c, "series_moved")] == 0
            stock = Dict(v => m for (o, v, m) in fx[c] if o == "Smoother.State_uncertainty")
            moved = sum(count(csd_gap.(m, stock[v]) .> CSD_TOL) for (_, v, m) in fixed[(set, c)])
            @test moved == fixed_info[(set, c, "variances_changed")] > 0
        end

        if s !== s3
            @test s.smoothed_variables == s3.smoothed_variables && s.updated_variables == s3.updated_variables &&
                  s.smoothed_shocks == s3.smoothed_shocks
        end

        # the log posterior kernel with the diffuse filter (estimation): not affected by these cases
        if haskey(info, (name, "logpost"))
            for (c, algo) in ((name, 3), (ka4, 4))
                csd_kalman_algo!(context, algo)
                problem = Dynare.DSGELogPosteriorDensity(context, csd_observations(context), context.work.observed_variables)
                m = parse(Float64, info[(c, "logpost")])
                g = csd_gap(problem([parse(Float64, info[(c, "rho")])]), m)
                @printf("  %-12s log posterior kernel at the initial values: MATLAB %.10f, gap %.1e\n", c, m, g)
                @test g <= CSD_TOL
            end
        end
    end
    @printf("  largest gap: %.1e with MATLAB's univariate smoother, %.1e with the multivariate one (known differences excluded)\n",
            largest, largest_multivariate)
    @printf("  largest gap of the variances compared with their definition: %.1e\n", largest_definition)
    @printf("  largest gap with MATLAB with its bugs corrected (no exceptions): %.1e\n", largest_fixed)
end
