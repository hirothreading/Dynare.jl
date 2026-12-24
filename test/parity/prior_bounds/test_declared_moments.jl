# Parity test against MATLAB Dynare 7.2: without an initial value in estimated_params, the estimation starts from the declared
# prior mean (MATLAB: bayestopt_.p1, set_prior.m), the number of the .mod file bit for bit, not from the mean computed back from
# the parameters of the distribution; the same for the declared standard deviation (bayestopt_.p2). Dynare.jl:
# src/estimation/generalized_priors.jl (declared_prior_moments). Fixtures: the rows p1, p2 and start of fixtures_priors.csv and
# fixtures_models.csv (make_fixtures.m), compared with ==.
using Dynare
using CSV
using Serialization
using Dynare.Printf: @printf
using Test

const PDM_DIR = @__DIR__
const PDM_INPUTS = [joinpath(PDM_DIR, "pb_model.inc"), joinpath(PDM_DIR, "..", "priors_shocks", "ps_model.inc"),
                    joinpath(PDM_DIR, "..", "occbin_nkm", "NKM_common.inc")]

function pdm_context(name)
    mktempdir() do tmp
        foreach(f -> cp(f, joinpath(tmp, basename(f))), [PDM_INPUTS; joinpath(PDM_DIR, name * ".mod")])
        redirect_stdout(devnull) do
            Base.CoreLogging.with_logger(() -> cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp), Base.CoreLogging.NullLogger())
        end
    end
end

@testset "declared prior moments and starting values (MATLAB Dynare 7.2)" begin
    D = Dynare
    PDM_DIST = D.Distributions
    @testset "$model" for (model, file) in (("pb_priors", "fixtures_priors.csv"), ("pb_sw2007", "fixtures_models.csv"), ("pb_nkm", "fixtures_models.csv"))
        fx = Dict((r.quantity, r.name) => r.value for r in CSV.File(joinpath(PDM_DIR, file); comment = "#", stringtype = String,
                  types = Dict(:value => Float64, :point => String, :name => String)) if r.model == model && r.quantity in ("p1", "p2", "start"))
        context = pdm_context(model)
        ep = context.work.estimated_parameters
        names = D.matlab_parameter_name.(D.get_parameter_names(ep))
        start = D.get_initial_value_or_mean(context = context)
        for (k, n) in enumerate(names)
            p1, p2 = D.declared_prior_moments(ep, k)
            for (q, v) in (("p1", p1), ("p2", p2), ("start", start[k]))
                v == fx[(q, n)] || @printf("  %s %s %s: Julia %.17g, MATLAB %.17g\n", model, n, q, v, fx[(q, n)])
                @test v == fx[(q, n)]
            end
        end
        # what the moments of the distributions would give
        moved = count(k -> PDM_DIST.mean(ep.prior[k]) != fx[("p1", names[k])], eachindex(names))
        @printf("  %s: %d parameters; the mean of the distribution differs from the declared one for %d\n", model, length(names), moved)
        @test D.prior_mean(ep) == [fx[("p1", n)] for n in names]
        model == "pb_priors" || continue
        # estimated_params_remove keeps the moments with their parameters
        D.estimated_params_remove!(context, Dict{String, Any}("params" => Any[Dict{String, Any}("param" => "b3")]))
        n2 = D.matlab_parameter_name.(D.get_parameter_names(ep))
        @test length(n2) == length(names) - 1 == length(ep.declared_mean) == length(ep.declared_std)
        @test all(D.declared_prior_moments(ep, k) == (fx[("p1", n)], fx[("p2", n)]) for (k, n) in enumerate(n2))
        # a saved context keeps them
        io = IOBuffer()
        serialize(io, context.work)
        @test deserialize(seekstart(io)).estimated_parameters.declared_mean == ep.declared_mean
        # a file written before the fields existed: the 15 fields of that version, then the next field of `Work`
        io = IOBuffer()
        s = Serializer(io)
        Serialization.writeheader(s)
        Serialization.serialize_type(s, typeof(ep))
        foreach(f -> serialize(s, getfield(ep, f)), filter(f -> !(f in (:declared_mean, :declared_std)), fieldnames(typeof(ep))))
        serialize(s, context.work.limits)
        @test_throws "earlier version of Dynare.jl" deserialize(seekstart(io))
    end

    @testset "prior!" begin
        # the Julia interface: the moments given, or those of the distribution
        context = pdm_context("pb_priors")
        ep = context.work.estimated_parameters
        n = length(ep)
        D.prior!(:rho; shape = D.InverseGamma1, mean = 0.3, stdev = 0.1, context = context)
        D.prior!(:b1; shape = PDM_DIST.Uniform, domain = [-1.0, 2.0], context = context)
        D.prior!(:b2; shape = PDM_DIST.Gamma, mean = 0.3, variance = 0.04, context = context)
        @test D.declared_prior_moments(ep, n + 1) == (0.3, 0.1)
        @test D.declared_prior_moments(ep, n + 2) == (0.5, 3 / sqrt(12))
        @test D.declared_prior_moments(ep, n + 3) == (0.3, 0.2)
        @test D.prior_mean(ep)[n+1:end] == [0.3, 0.5, 0.3]
    end
end
