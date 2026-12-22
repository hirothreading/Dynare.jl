# Parity test against MATLAB Dynare 7.2: Weibull priors, and the shock and measurement-error covariance
# matrices that setting the estimated parameters builds (MATLAB: set_all_parameters.m with
# check_for_calibrated_covariances.m). Model: Smets and Wouters (2007) variants without an estimation
# command; fixtures, cases and tolerances: README.md here.
#
# Tolerances (a gap is |Julia - MATLAB| / max(1, |MATLAB|)):
#   - 1e-12 for the Weibull shape and scale (weibull_specification);
#   - 1e-9 for every other deterministic quantity (prior hyperparameters, modes, bounds, log prior
#     densities, Sigma_e, H, log likelihood, log posterior; as ../sw2007).
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @printf
using Test

const PS_DIR = @__DIR__
const PS_DIST = Dynare.Distributions   # Distributions is not a test dependency
const PS_TOL = 1e-9
const PS_WEIBULL_TOL = 1e-12

ps_gap(julia, matlab) = julia == matlab ? 0.0 : abs(julia - matlab) / max(1.0, abs(matlab))

const PS_FX = [(variant = r.variant, point = coalesce(r.point, ""), quantity = r.quantity,
                name = coalesce(r.name, ""), name2 = coalesce(r.name2, ""), value = r.value)
               for r in CSV.File(joinpath(PS_DIR, "fixtures.csv"); comment = "#", stringtype = String,
                                 types = Dict(:value => Float64, :point => String, :name => String,
                                              :name2 => String))]

ps_rows(variant, point, quantity) = [r for r in PS_FX if r.variant == variant && r.point == point && r.quantity == quantity]
ps_value(variant, point, quantity, name = "", name2 = "") =
    only(r.value for r in PS_FX if r.variant == variant && r.point == point && r.quantity == quantity &&
                                    r.name == name && r.name2 == name2)

# runs `variant`.mod from a temporary folder; returns the context, or the error message
function ps_run(variant)
    mktempdir() do tmp
        cp(joinpath(PS_DIR, "ps_model.inc"), joinpath(tmp, "ps_model.inc"))
        cp(joinpath(PS_DIR, "..", "occbin_nkm", "NKM_common.inc"), joinpath(tmp, "NKM_common.inc"))
        cp(joinpath(PS_DIR, variant * ".mod"), joinpath(tmp, variant * ".mod"))
        try
            return cd(() -> dynare(joinpath(tmp, variant * ".mod"), "stoponerror"), tmp)
        catch e
            return sprint(showerror, e)
        end
    end
end

# the shifted Weibull (lower bound p3 > 0) is Weibull + p3
ps_weibull(d::PS_DIST.Weibull) = d
ps_weibull(d::PS_DIST.LocationScale) = d.ρ

function ps_variant_tests(variant)
    D = Dynare
    context = ps_run(variant)
    @test context isa Dynare.Context
    context isa Dynare.Context || return
    ep = context.work.estimated_parameters
    names = D.matlab_parameter_name.(D.get_parameter_names(ep))
    @test sort(names) == sort([r.name for r in ps_rows(variant, "", "pshape")])
    varobs = context.work.observed_variables
    exo = D.get_exogenous(context.symboltable)
    # ps_nkm: NKM with the OccBin piecewise Kalman filter (occbin_setup), 120 observations
    occbin = variant == "ps_nkm"
    datafile = occbin ? joinpath(PS_DIR, "..", "occbin_nkm", "nkm_data.csv") : joinpath(PS_DIR, "..", "sw2007", "usmodel_data.csv")
    observations = D.get_transposed_data!(context, datafile, D.EstimationOptions().data, varobs,
                                          D.Undated(typemin(Int)), D.Undated(typemin(Int)), occbin ? 120 : 230)
    ssws = D.SSWs(context, observations, varobs)
    # make_fixtures.m evaluates dsge_likelihood with options_full.riccati_tol = -1 (the full Kalman
    # filter in every period): the same here (the OccBin filter never switches)
    D.set_riccati_tol!(context, -1)
    likelihood(θ) = occbin ? D.occbin_pkf_loglikelihood(θ, context, observations) :
                             D.loglikelihood(θ, context, observations, ssws)

    @testset "priors" begin
        gaps = Dict{String, Float64}()
        addgap!(k, g) = (gaps[k] = max(get(gaps, k, 0.0), g))
        for (k, n) in enumerate(names)
            d = ep.prior[k]
            pshape = ps_value(variant, "", "pshape", n)
            addgap!("mean (p1)", ps_gap(PS_DIST.mean(d), ps_value(variant, "", "p1", n)))
            addgap!("prior bounds", ps_gap(ep.prior_lower_bound[k], ps_value(variant, "", "prior_lb", n)))
            addgap!("prior bounds", ps_gap(ep.prior_upper_bound[k], ps_value(variant, "", "prior_ub", n)))
            addgap!("bounds", ps_gap(ep.lower_bound[k], ps_value(variant, "", "lb", n)))
            addgap!("bounds", ps_gap(ep.upper_bound[k], ps_value(variant, "", "ub", n)))
            if pshape == 5
                # MATLAB's prior mode of a uniform prior is NaN (set_prior.m); Dynare.jl's is its mean
                # (Distributions.mode): README.md, #983
                @test isnan(ps_value(variant, "", "p5", n))
            else
                addgap!("mode (p5)", ps_gap(PS_DIST.mode(d), ps_value(variant, "", "p5", n)))
            end
            if pshape == 8
                k_shape, λ_scale = PS_DIST.params(ps_weibull(d))
                @test minimum(d) == ps_value(variant, "", "p3", n)
                @test ps_gap(k_shape, ps_value(variant, "", "p6", n)) <= PS_WEIBULL_TOL
                @test ps_gap(λ_scale, ps_value(variant, "", "p7", n)) <= PS_WEIBULL_TOL
            end
        end
        for (k, g) in sort(collect(gaps))
            @printf("  %-16s %-22s gap %.1e\n", variant, k, g)
            @test g <= PS_TOL
        end
    end

    function check_point(point; again = false)
        θ = [ps_value(variant, point, "param", n) for n in names]
        D.set_estimated_parameters!(context, θ)
        Σ = copy(context.models[1].Sigma_e)
        H = copy(context.work.Sigma_m)
        info = ps_value(variant, point, "info")
        loglik = info == 0 ? likelihood(θ) : NaN
        again && return (Σ, H, loglik)
        # the prior
        lpdf_gap = maximum(ps_gap(PS_DIST.logpdf(ep.prior[k], θ[k]), ps_value(variant, point, "lpdf", n)) for (k, n) in enumerate(names))
        logprior = D.logpriordensity(θ, ep)
        prior_gap = ps_gap(logprior, ps_value(variant, point, "logprior"))
        # Sigma_e and H after the parameters are set (MATLAB: set_all_parameters)
        sgap = maximum(ps_gap(Σ[findfirst(==(r.name), exo), findfirst(==(r.name2), exo)], r.value)
                       for r in ps_rows(variant, point, "Sigma_e"))
        hrows = ps_rows(variant, point, "H")
        hgap = isempty(hrows) ? (all(iszero, H) ? 0.0 : Inf) :
            maximum(ps_gap(H[findfirst(==(r.name), varobs), findfirst(==(r.name2), varobs)], r.value) for r in hrows)
        @printf("  %-16s %-12s gaps lpdf %.1e, log prior %.1e, Sigma_e %.1e, H %.1e", variant, point, lpdf_gap,
                prior_gap, sgap, hgap)
        @test lpdf_gap <= PS_TOL
        @test prior_gap <= PS_TOL
        @test sgap <= PS_TOL
        @test hgap <= PS_TOL
        if info == 0
            lgap = ps_gap(loglik, ps_value(variant, point, "loglik"))
            pgap = ps_gap(logprior + loglik, ps_value(variant, point, "logpost"))
            @printf(", log likelihood %.1e, log posterior %.1e\n", lgap, pgap)
            @test lgap <= PS_TOL
            @test pgap <= PS_TOL
        else
            # MATLAB's dsge_likelihood rejects the point (info 41: a parameter outside its bounds,
            # 43: Sigma_e not positive definite); no likelihood to compare
            @printf(", no likelihood (MATLAB info %d)\n", Int(info))
        end
        return (Σ, H, loglik)
    end

    points = unique(r.point for r in PS_FX if r.variant == variant && r.quantity == "param")
    @test points == ["prior_mean", "initial", "calibration", "perturbed"]
    @testset "at $p" for p in points
        check_point(p)
    end
    @testset "no memory of the previous evaluation" begin
        # the matrices depend on the parameter vector only, not on the previous one (the order of
        # the evaluations is prior_mean, initial, calibration, perturbed above)
        for p in ("initial", "prior_mean", "perturbed")
            first = check_point(p; again = true)
            check_point("calibration"; again = true)
            second = check_point(p; again = true)
            @test first[1] == second[1]
            @test first[2] == second[2]
            @test isequal(first[3], second[3])
        end
    end
end

@testset "Weibull priors and shock/measurement-error covariances (MATLAB Dynare 7.2)" begin
    D = Dynare

    @testset "weibull_specification" begin
        for c in unique(r.point for r in PS_FX if r.variant == "weibull_specification")
            μ, σ, lb = parse.(Float64, split(c, ';'))
            err = [r for r in PS_FX if r.variant == "weibull_specification" && r.point == c && r.quantity == "error"]
            if !isempty(err)
                msg = try
                    D.weibull_specification(μ, σ^2; lb = lb, name = "x")
                    ""
                catch e
                    sprint(showerror, e)
                end
                @test occursin(only(err).name, msg)
                continue
            end
            α, θ = D.weibull_specification(μ, σ^2; lb = lb)
            m_shape = ps_value("weibull_specification", c, "shape")
            m_scale = ps_value("weibull_specification", c, "scale")
            if m_shape < 0
                # MATLAB's fzero leaves k > 0 and returns a negative shape (no valid Weibull
                # distribution) when the coefficient of variation is tiny; Dynare.jl returns the
                # positive root, or NaN when log(1 + σ²/μ²) rounds to 0 (README.md, known discrepancy)
                @printf("  weibull_specification(%g, %g², %g): MATLAB shape %.6g (invalid), Dynare.jl %.6g\n",
                        μ, σ, lb, m_shape, α)
                @test isnan(α) || α > 0
                continue
            end
            g = max(ps_gap(α, m_shape), ps_gap(θ, m_scale))
            @printf("  weibull_specification(%g, %g², %g): shape %.6g, gap %.1e\n", μ, σ, lb, α, g)
            if m_shape > 200
                # The root is fixed only to about 2e-12 relative when it is this large (shape 255.8
                # here): the arguments 1 + 2/k and 1 + 1/k of log Γ are rounded to Float64, so the
                # residual is a staircase with steps of about 1e-16 while its slope is about 2e-7,
                # and MATLAB's fzero and the bisection stop on different steps. In BigFloat (256
                # bits, with the same Float64 right-hand side) the root is 255.78217107156308:
                # Dynare.jl's is 9.3e-13 from it, MATLAB's 2.5e-12. Measured gap 3.5e-12.
                @test_broken g <= PS_WEIBULL_TOL
                @test g <= 1e-11
            else
                @test g <= PS_WEIBULL_TOL
            end
        end
    end

    for variant in ("ps_weibull", "ps_corr_calib", "ps_cov_calib", "ps_corr_first", "ps_me", "ps_nkm")
        @testset "$variant" begin
            ps_variant_tests(variant)
        end
    end

    @testset "measurement errors on variables that are not observed" begin
        # MATLAB 7.2 (behaviour.txt): `corr dy, y` and `corr y, dy` silently scale the variance of the
        # measurement error on dy by the "correlation"; `corr y, c` stops with a size mismatch in
        # set_prior.m; `stderr y` stops with the message below. Dynare.jl stops with a clear message.
        for (variant, var) in (("ps_me_unobs2", "y"), ("ps_me_unobs1", "y"), ("ps_me_unobs12", "y"),
                               ("ps_me_stderr_unobs", "y"))
            msg = ps_run(variant)
            @test msg isa String
            msg isa String || continue
            @test occursin("The variable $var has to be declared as observable", msg)
        end
    end
end
