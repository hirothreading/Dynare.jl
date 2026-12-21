# Parity test: the Kalman filters of the likelihood against MATLAB Dynare 7.2's dsge_likelihood.m
# (kalman_algo 0 to 4, lik_init 1 and 3, use_univariate_filters_if_singularity_is_detected,
# presample, measurement errors, missing observations). Fixtures, models and how to regenerate them:
# README.md here (make_fixtures.m, run_matlab.sh). The log likelihood and MATLAB's per-period
# contributions (dsge_likelihood's DLIK) are compared at the parameter points of the fixtures.
using Dynare
using Dynare.Printf: @printf
using Test

const LF_DIR = @__DIR__
const LF_PARITY = joinpath(LF_DIR, "..")
const LF_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

# option variants of make_fixtures.m: kalman_algo, lik_init, use_univariate..., presample
const LF_VARIANTS = Dict("ka0" => (0, 1, true, 0), "ka0_nouni" => (0, 1, false, 0), "ka1" => (1, 1, true, 0),
                         "ka2" => (2, 1, true, 0), "ka3" => (3, 1, true, 0), "ka4" => (4, 1, true, 0),
                         "ka2_pre4" => (2, 1, true, 4), "li3_ka0" => (0, 3, true, 0), "li3_ka3" => (3, 3, true, 0),
                         "li3_ka4" => (4, 3, true, 0), "li3_ka1" => (1, 3, true, 0), "li3_ka0_nouni" => (0, 3, false, 0),
                         "li3_ka3_pre1" => (3, 3, true, 1), "li3_ka4_pre3" => (4, 3, true, 3), "li3_ka2" => (2, 3, true, 0))

function lf_read_values(path)
    fx = Dict{Tuple{String, String, String}, Vector{Float64}}()
    for line in eachline(path)
        startswith(line, "#") && continue
        f = split(line, ',')
        fx[(String(f[1]), String(f[2]), String(f[3]))] = parse.(Float64, f[4:end])
    end
    return fx
end

function lf_read_info(path)
    rows = NamedTuple{(:run, :kind, :name, :value), NTuple{4, String}}[]
    for line in eachline(path)
        (startswith(line, "#") || startswith(line, "run,kind")) && continue
        f = split(line, ','; limit = 4)
        push!(rows, (run = String(f[1]), kind = String(f[2]), name = String(f[3]), value = length(f) > 3 ? String(f[4]) : ""))
    end
    return rows
end

const LF_FX = lf_read_values(joinpath(LF_DIR, "fixtures_values.csv"))
const LF_INFO = lf_read_info(joinpath(LF_DIR, "fixtures_info.csv"))

lf_gap(a, b) = maximum(abs(x - y) / max(1.0, abs(y)) for (x, y) in zip(a, b); init = 0.0)

# runs `run`.mod (without its estimation command: Dynare.jl's estimation doesn't take these options
# yet, and the likelihood is evaluated directly) in a temporary folder with its inputs; returns the
# context and the observations of the estimation command's sample (variable × period)
function lf_setup(run)
    D = Dynare
    tmp = mktempdir()
    inputs = [joinpath(LF_DIR, f) for f in readdir(LF_DIR) if endswith(f, ".inc") || endswith(f, ".csv")]
    append!(inputs, [joinpath(LF_PARITY, "estimation_options2", "fs2000_common.inc"),
                     joinpath(LF_PARITY, "fs2000_likelihood", "fs2000_data.csv"),
                     joinpath(LF_PARITY, "sw2007", "sw2007_common.inc"), joinpath(LF_PARITY, "sw2007", "usmodel_data.csv")])
    for f in inputs
        cp(f, joinpath(tmp, basename(f)); force = true)
    end
    src = read(joinpath(LF_DIR, run * ".mod"), String)
    est = match(r"estimation\(([^;]*)\);", src)
    write(joinpath(tmp, run * ".mod"), replace(src, est.match => ""))
    opt(k) = (m = match(Regex("\\b$k\\s*=\\s*'?([^,')]+)'?"), est[1]); m === nothing ? nothing : m[1])
    datafile = opt("datafile")
    first_obs = opt("first_obs") === nothing ? 1 : parse(Int, opt("first_obs"))
    context = cd(() -> dynare(run * ".mod", "stoponerror"), tmp)
    varobs = context.work.observed_variables
    table = D.read_datafile(joinpath(tmp, datafile), varobs)
    nobs = opt("nobs") === nothing ? size(table, 1) - first_obs + 1 : parse(Int, opt("nobs"))
    rows = first_obs:(first_obs + nobs - 1)
    names = D.column_labels(table)
    data = Matrix(table)
    Y = Matrix{Union{Missing, Float64}}(undef, length(varobs), nobs)
    for (i, v) in enumerate(varobs), (k, r) in enumerate(rows)
        x = data[r, findfirst(==(Symbol(v)), names)]
        Y[i, k] = (ismissing(x) || isnan(x)) ? missing : Float64(x)
    end
    # the sample, as the estimation command stores it (the row numbers of the data file date the
    # observation trends)
    context.work.data = D.AxisArrayTable(Matrix(transpose(Y)), D.row_labels(table)[rows], Symbol.(varobs))
    return context, Y
end

# θ in Dynare.jl's order from the fixture point (MATLAB's order and names)
function lf_theta(context, run, point)
    D = Dynare
    mnames = [r.value for r in sort([r for r in LF_INFO if r.run == run && r.kind == "parameter"], by = r -> parse(Int, r.name))]
    x = LF_FX[(run, "point", point)]
    jnames = D.matlab_parameter_name.(D.get_parameter_names(context.work.estimated_parameters))
    return [x[findfirst(==(n), mnames)] for n in jnames]
end

function lf_check_run(run)
    D = Dynare
    context, Y = lf_setup(run)
    ssws = D.SSWs(context, Y, context.work.observed_variables)
    tags = unique([r.name for r in LF_INFO if r.run == run && r.kind in ("info", "error")])
    maxgap = 0.0
    for tag in tags
        variant, point = split(tag, '/')
        ka, li, uni, pre = LF_VARIANTS[variant]
        context.work.likelihood = D.LikelihoodOptions(kalman_algo = ka, lik_init = li,
                                                      use_univariate_filters_if_singularity_is_detected = uni,
                                                      presample = pre)
        θ = lf_theta(context, run, point)
        err = [r.value for r in LF_INFO if r.run == run && r.kind == "error" && r.name == tag]
        if !isempty(err)
            # MATLAB's error (its commas written as semicolons in the fixture)
            e = try
                D.loglikelihood(θ, context, Y, ssws)
                nothing
            catch e
                e
            end
            @test e isa ErrorException && replace(e.msg, ',' => ';') == err[1]
            continue
        end
        info = split(only(r.value for r in LF_INFO if r.run == run && r.kind == "info" && r.name == tag))
        ll = D.loglikelihood(θ, context, Y, ssws)
        if info[1] == "50"
            # singular forecast error variance without the univariate fallback: MATLAB's info 50
            @test ll == -Inf
            continue
        end
        @test info[1] == "0"
        g = lf_gap([ll], LF_FX[(run, "loglik", tag)])
        ref = LF_FX[(run, "dlik", tag)]
        gl = length(ssws.lik) == length(ref) ? lf_gap(ssws.lik, ref) : Inf
        maxgap = max(maxgap, g, gl)
        (g > LF_TOL || gl > LF_TOL) &&
            @printf("  %-18s %-24s loglik Julia %.12g MATLAB %.12g gap %.2e; contributions gap %.2e (%d vs %d)\n",
                    run, tag, ll, LF_FX[(run, "loglik", tag)][1], g, gl, length(ssws.lik), length(ref))
        @test g <= LF_TOL
        @test gl <= LF_TOL
    end
    @printf("  %-18s %d evaluations, largest gap %.2e\n", run, length(tags), maxgap)
end

@testset verbose = true "likelihood filters (MATLAB Dynare 7.2)" begin
    for run in unique([r.run for r in LF_INFO])
        @testset "$run" begin
            lf_check_run(run)
        end
    end
end
