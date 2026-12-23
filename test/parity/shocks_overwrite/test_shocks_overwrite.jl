# Parity test: shocks(overwrite) and mshocks(overwrite) against MATLAB Dynare 7.2 (fixtures, cases and
# MATLAB's behaviour: README.md here). What the shocks blocks leave (Sigma_e, the correlation matrices,
# the covariance matrix of the measurement errors, the deterministic shocks) and one downstream object
# per case: the theoretical moments and the conditional variance decomposition of stoch_simul (small
# model), the log likelihood at fixed parameters with measurement errors (Smets and Wouters (2007)).
#
# Tolerance: |Julia - MATLAB| <= 1e-9 max(1, |MATLAB|) for every number.
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @printf
using Test

const SO_DIR = @__DIR__
const SO_TOL = 1e-9

# NaN where MATLAB has NaN (the theoretical moments of the unit-root variables of so_mccandless) counts as equal
so_gap(j, m) = (j == m || (isnan(j) && isnan(m))) ? 0.0 : isnan(j - m) ? Inf : abs(j - m) / max(1.0, abs(m))

const SO_FX = [(run = r.run, point = coalesce(r.point, ""), quantity = r.quantity,
                name = coalesce(r.name, ""), name2 = coalesce(r.name2, ""), value = r.value)
               for r in CSV.File(joinpath(SO_DIR, "fixtures.csv"); comment = "#", stringtype = String,
                                 types = Dict(:value => Float64, :point => String, :name => String,
                                              :name2 => String))]
so_rows(run, point, quantity) = [r for r in SO_FX if r.run == run && r.point == point && r.quantity == quantity]
so_value(run, point, quantity, name = "", name2 = "") =
    only(r.value for r in SO_FX if r.run == run && r.point == point && r.quantity == quantity &&
                                    r.name == name && r.name2 == name2)

function so_run(case)
    mktempdir() do tmp
        for f in readdir(SO_DIR)
            (endswith(f, ".mod") || endswith(f, ".inc")) && cp(joinpath(SO_DIR, f), joinpath(tmp, f))
        end
        cp(joinpath(SO_DIR, "..", "priors_shocks", "ps_model.inc"), joinpath(tmp, "ps_model.inc"))
        try
            return redirect_stdout(devnull) do
                cd(() -> dynare(joinpath(tmp, case * ".mod"), "stoponerror"), tmp)
            end
        catch e
            return sprint(showerror, e)
        end
    end
end

function so_report(case, what, g)
    @printf("  %-12s %-12s %-30s gap %.1e\n", case, "", what, g)
    return g
end

# a matrix indexed by names against the fixture rows (run, point, quantity)
function so_matrix_gap(case, point, quantity, A, names)
    rows = so_rows(case, point, quantity)
    length(rows) == length(names)^2 || return Inf
    return maximum(so_gap(A[findfirst(==(r.name), names), findfirst(==(r.name2), names)], r.value) for r in rows; init = 0.0)
end

function so_check_blocks(ctx, case)
    D = Dynare
    exo = D.get_exogenous(ctx.symboltable)
    varobs = ctx.work.observed_variables
    Σ = ctx.models[1].Sigma_e
    H = ctx.work.Sigma_m
    @test so_report(case, "Sigma_e", so_matrix_gap(case, "", "Sigma_e", Σ, exo)) <= SO_TOL
    @test so_report(case, "Correlation_matrix", so_matrix_gap(case, "", "Correlation_matrix", ctx.work.Correlation_matrix, exo)) <= SO_TOL
    if Int(so_value(case, "", "H_size")) == length(varobs)
        @test so_report(case, "H", so_matrix_gap(case, "", "H", H, varobs)) <= SO_TOL
    else
        # a shocks(overwrite) block without measurement-error statements: MATLAB's M_.H = 0 (1 x 1);
        # Dynare.jl keeps a zero matrix of the size of varobs (the same measurement errors: none)
        @test Int(so_value(case, "", "H_size")) == 1 && all(r -> r.value == 0, so_rows(case, "", "H"))
        @test all(iszero, H)
    end
    if Int(so_value(case, "", "Correlation_matrix_ME_size")) == length(varobs)
        @test so_report(case, "Correlation_matrix_ME", so_matrix_gap(case, "", "Correlation_matrix_ME", ctx.work.Correlation_matrix_ME, varobs)) <= SO_TOL
    else
        # MATLAB's M_.Correlation_matrix_ME = 1 (1 x 1) there; Dynare.jl resets it to the identity
        # (Known discrepancies of PORTING_STATUS.md: a later corr of measurement errors grows MATLAB's
        # 1 x 1 matrix with zeros on the diagonal)
        @test Int(so_value(case, "", "Correlation_matrix_ME_size")) == 1
        @test ctx.work.Correlation_matrix_ME == Matrix{Float64}(I, length(varobs), length(varobs))
    end
    # the calibration an estimation starts from (MATLAB reads M_.Sigma_e and M_.H when it starts)
    @test ctx.work.calibrated_Sigma_e == Σ
    @test ctx.work.calibrated_Sigma_m == H
    # the deterministic shocks (MATLAB's M_.det_shocks), as multisets of (variable, type, periods, value)
    det = [s for s in D.deterministic_shocks(ctx) if s.learnt_in == 1]
    @test length(det) == Int(so_value(case, "", "det_shocks_nbr"))
    jl = sort([(exo[s.exo_id], string(s.type), Int.(s.periods), s.value) for s in det])
    ml = sort([(r.name, String(split(r.name2, ':')[1]), parse.(Int, split(split(r.name2, ':')[2])), r.value)
               for r in so_rows(case, "", "det_shock")])
    @test jl == ml
end

function so_check_moments(ctx, case; broken = false)
    tm = ctx.results.model_results[1].stoch_simul.theoretical_moments
    en = tm.var_list
    if broken
        # so_mccandless (a model with unit roots, m and p): the theoretical variance is NaN for m and p
        # only, as MATLAB's (test/parity/unit_root_moments). The conditional variance decomposition of g
        # is 0/0 = NaN in Dynare.jl where MATLAB's is 1: after overwrite only eps_lambda has a variance and
        # g doesn't respond to it; MATLAB's 1 is rounding residue over rounding residue (its
        # ghu(g, eps_lambda) is -1.8e-17, ../unit_root_moments/fixtures.csv, run ur_mcc), Dynare.jl's
        # entry is an exact 0. Not related to overwrite: kept as found
        @test so_report(case, "theoretical variance", so_matrix_gap(case, "", "var", tm.var, en)) <= SO_TOL
        C = tm.conditional_variance_decomposition
        exo = Dynare.get_exogenous(ctx.symboltable)
        g = maximum(so_gap(C[findfirst(==(r.name), en), parse(Int, split(r.name2, ':')[2]), findfirst(==(split(r.name2, ':')[1]), exo)], r.value)
                    for r in so_rows(case, "", "cvd"))
        @test_broken so_report(case, "conditional variance decomp.", g) <= SO_TOL
        return
    end
    @test so_report(case, "theoretical variance", so_matrix_gap(case, "", "var", tm.var, en)) <= SO_TOL
    exo = Dynare.get_exogenous(ctx.symboltable)
    C = tm.conditional_variance_decomposition
    rows = so_rows(case, "", "cvd")
    @test length(rows) == length(C)
    isempty(rows) && return
    g = 0.0
    for r in rows
        s, h = split(r.name2, ':')
        g = max(g, so_gap(C[findfirst(==(r.name), en), parse(Int, h), findfirst(==(s), exo)], r.value))
    end
    @test so_report(case, "conditional variance decomp.", g) <= SO_TOL
end

function so_check_likelihood(ctx, case)
    D = Dynare
    ep = ctx.work.estimated_parameters
    names = D.matlab_parameter_name.(D.get_parameter_names(ep))
    varobs = ctx.work.observed_variables
    exo = D.get_exogenous(ctx.symboltable)
    observations = D.get_transposed_data!(ctx, joinpath(SO_DIR, "..", "sw2007", "usmodel_data.csv"), D.EstimationOptions().data,
                                          varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 230)
    ssws = D.SSWs(ctx, observations, varobs)
    # make_fixtures.m evaluates dsge_likelihood with riccati_tol = -1 (the full Kalman filter)
    D.set_riccati_tol!(ctx, -1)
    for point in ("calibration", "initial")
        θ = [so_value(case, point, "param", n) for n in names]
        D.set_estimated_parameters!(ctx, θ)
        sgap = so_matrix_gap(case, point, "Sigma_e", ctx.models[1].Sigma_e, exo)
        hgap = so_matrix_gap(case, point, "H", ctx.work.Sigma_m, varobs)
        @test so_value(case, point, "info") == 0
        lgap = so_gap(D.loglikelihood(θ, ctx, observations, ssws), so_value(case, point, "loglik"))
        @printf("  %-12s %-12s gaps Sigma_e %.1e, H %.1e, log likelihood %.1e\n", case, point, sgap, hgap, lgap)
        @test sgap <= SO_TOL
        @test hgap <= SO_TOL
        @test lgap <= SO_TOL
    end
end

@testset "shocks(overwrite) (MATLAB Dynare 7.2 parity)" begin
    @testset "small model: $case" for case in ("so_noow", "so_ow", "so_ow_det", "so_mshocks", "so_ow_partial", "so_mccandless")
        ctx = so_run(case)
        @test ctx isa Dynare.Context
        ctx isa Dynare.Context || (println(case, ": ", first(ctx, 600)); continue)
        so_check_blocks(ctx, case)
        so_check_moments(ctx, case; broken = case == "so_mccandless")
    end
    @testset "Smets and Wouters (2007) with measurement errors: $case" for case in ("so_sw_noow", "so_sw_ow")
        ctx = so_run(case)
        @test ctx isa Dynare.Context
        ctx isa Dynare.Context || (println(case, ": ", first(ctx, 600)); continue)
        so_check_blocks(ctx, case)
        so_check_likelihood(ctx, case)
    end
    # the fixtures show what overwrite changes (the second block is the same in so_ow and so_noow): so
    # the comparisons above fail without the reset
    @test so_value("so_ow", "", "H", "y", "y") == 0 && so_value("so_noow", "", "H", "y", "y") > 0
    @test so_value("so_ow", "", "Correlation_matrix", "e", "u") == 0 && so_value("so_noow", "", "Correlation_matrix", "e", "u") > 0
    @test so_value("so_ow", "", "det_shocks_nbr") == 0 && so_value("so_noow", "", "det_shocks_nbr") == 1
    @test so_value("so_sw_ow", "calibration", "loglik") != so_value("so_sw_noow", "calibration", "loglik")
end
