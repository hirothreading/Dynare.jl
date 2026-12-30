# Parity test: the mappings of the command sensitivity (src/gsa/{restrictions,calibration,reduced_form,fit}.jl) against MATLAB Dynare 7.2. Cases: cases.txt; fixtures: inputs.csv (MATLAB's
# random numbers), fixtures.csv and reports.txt (make_fixtures.m, run by run_matlab.sh). What is compared, how and with which corrections of MATLAB: README.md.
using Dynare
using Test
include(joinpath(@__DIR__, "..", "measured_noise.jl"))

const GM_DIR = @__DIR__
gm_lines(file) = [l for l in eachline(joinpath(GM_DIR, file)) if !startswith(l, "# ") && !isempty(strip(l))]
const GM_CASES = [NamedTuple{(:name, :model, :defines, :blocks, :options)}(Tuple(String.(strip.(split(l, '|'))))) for l in gm_lines("cases.txt")]
const GM_FX = Dict(c.name => Dict{String, Matrix{Float64}}() for c in GM_CASES)
for l in gm_lines("fixtures.csv")
    f = split(l, ',')
    m, n = parse.(Int, f[3:4])
    GM_FX[f[1]][String(f[2])] = reshape(m*n == 0 ? Float64[] : parse.(Float64, f[5:end]), m, n)
end
# MATLAB's own moves (make_noise.m) at the draws of the cases listed as ill conditioned: draws over the whole range of the priors of Smets and Wouters, where the log likelihood reaches -1e5
const GM_NOISE = Dict{Tuple{String, String}, Matrix{Float64}}()
for l in gm_lines("noise.csv")
    f = split(l, ',')
    GM_NOISE[(f[1], f[2])] = reshape(parse.(Float64, f[5:end]), parse(Int, f[3]), parse(Int, f[4]))
end
const GM_PERMUTATIONS = Dict(c.name => Vector{Int}[] for c in GM_CASES)
for l in gm_lines("inputs.csv")
    f = split(l, ',')
    push!(GM_PERMUTATIONS[f[1]], parse.(Int, f[3:end]))
end
const GM_REPORTS = Dict(String(strip(first(split(p, '\n')))) => String(last(split(p, '\n'; limit = 2)))
                        for p in split(read(joinpath(GM_DIR, "reports.txt"), String), "##### ")[2:end])

# the options of a command, as the preprocessor's JSON gives them
function gm_value(v)
    startswith(v, "(") && return Dict{String, Any}("symbol_list" => String.(strip.(split(strip(v, ['(', ')']), ','))))
    startswith(v, "[") && return [something(tryparse(Int, x), tryparse(Float64, x)) for x in split(strip(v, ['[', ']']))]
    return something(tryparse(Int, v), tryparse(Float64, v), String(strip(v, '\'')))
end
function gm_options(text)
    options = Dict{String, Any}("nodisplay" => true, "graph_format" => "none")
    for m in eachmatch(r"(\w+)\s*(?:=\s*(\([^)]*\)|\[[^\]]*\]|[^,]+))?(?:,|$)", text)
        options[m[1]] = m[2] === nothing ? true : gm_value(strip(m[2]))
    end
    return options
end
# the lines of a report from the title of its first part on, without empty ones
function gm_report(text)
    lines = [rstrip(l) for l in split(text, '\n') if !isempty(strip(l)) && !startswith(l, "DsgeSmoother:")]    # (messages of MATLAB's smoother, which Dynare.jl doesn't print)
    # a coefficient that is zero but for rounding errors
    lines = [replace(l, r"(?<=is CONSTANT = )-?\d\S*e-(1[4-9]|[2-9]\d)$" => "0") for l in lines]
    k = findfirst(l -> occursin(r"^Sensitivity Analysis: Stability mapping|^\[\w+ vs |^Starting sensitivity analysis", l), lines)
    return lines[k:end]
end

# the model with its macro variables and blocks, then the commands (in a temporary folder)
function gm_run(f, model, defines, blocks, commands = "sensitivity(stab = 0);")
    text = join("@#define " * replace(d, "=" => " = ") * "\n" for d in split(defines)) *
           replace(read(joinpath(GM_DIR, "..", "gsa_stability", model * ".mod"), String), "\"../" => "\"" * joinpath(dirname(GM_DIR), "")) *
           "\n" * (isempty(blocks) ? "" : read(joinpath(GM_DIR, blocks), String))
    return mktempdir() do tmp
        cd(tmp) do
            for file in ("../gsa_stability/toy_data.csv", "../sw2007/usmodel_data.csv", "../sw2007/usmodel_mode.mat", "../occbin_nkm/nkm_data.csv", "data_ca1.csv")
                cp(joinpath(GM_DIR, file), basename(file))
            end
            write("m.mod", text * "\n" * commands * "\n")
            context = open(io -> redirect_stdout(() -> dynare("m.mod", "stoponerror"), io), "out.txt", "w")
            f(context, read("out.txt", String))
        end
    end
end
function gm_sensitivity(context, options; draws = Dynare.SensitivityDraws(), more...)
    file, io = mktemp()
    r = redirect_stdout(() -> Dynare.sensitivity!(context, Dict{String, Any}("options" => options); draws = draws, more...), io)
    close(io)
    return r, read(file, String)
end

function gm_close(label, x, y, tol; scale = max.(1, abs.(y)))
    length(x) == length(y) || (println("  $label: sizes $(size(x)) and $(size(y))"); return false)
    x, y, scale = vec(x), vec(y), vec(scale)
    gap = [isequal(a, b) || a == b ? 0.0 : isnan(a) || isnan(b) || isinf(b) ? Inf : abs(a - b)/s for (a, b, s) in zip(x, y, scale)]
    worst = maximum(gap; init = 0.0)
    get(ENV, "GS_VERBOSE", "") == "1" && worst > 1e-13 && println("  $label: gap $worst")
    worst <= tol || println("  $label: the largest gap is $worst, the tolerance $tol")
    return worst <= tol
end
gm_int(x) = Int.(vec(x))
# a field with a row for each draw: the first rows, and the sum over all
function gm_rows(label, X, fx, field, tol)
    if haskey(GM_NOISE, (label, field))
        check(x, y, move, what) = measured_noise_check("$label $what", vec(x), vec(y), vec(move)).ok
        return check(X[1:size(fx[field], 1), :], fx[field], GM_NOISE[(label, field)], field) & check(sum(X; dims = 1), fx[field * ".sum"], GM_NOISE[(label, field * ".sum")], field * ".sum")
    end
    return gm_close("$label $field", X[1:size(fx[field], 1), :], fx[field], tol) && gm_close("$label $field.sum", sum(X; dims = 1), fx[field * ".sum"], tol)
end

function gm_filter(label, f, fx)
    get_field(q) = fx["$(f.name)@$q"]
    @test f.behaviour == gm_int(get_field("behaviour")) && f.nonbehaviour == gm_int(get_field("nonbehaviour"))
    @test gm_close("$label $(f.name) p-value", f.pvalue, get_field("pvalue"), 1e-9)
    @test gm_close("$label $(f.name) statistic", f.statistic, get_field("statistic"), 1e-9)
    @test f.selected == gm_int(get_field("selected"))
    @test all([(j, i) for (j, i, _) in found] == [(Int(q[1]), Int(q[2])) for q in eachrow(get_field("pairs$k"))] for (k, found) in enumerate(f.correlations))
end

# The reports are equal; in the cases listed as ill conditioned, the numbers of the tables of the fit (a line for each variable) up to the measured noise of the sum over the draws, which is
# that of the draws that move most, and the last digit printed
function gm_same_report(c, a, b, variables)
    length(a) == length(b) || return false
    title = ""
    for (x, y) in zip(a, b)
        occursin(r"^(RMSE|R2) (over|ranges)", y) && (title = String(first(split(y))))
        x == y && continue
        u, v = split(x), split(y)
        k = findfirst(==(first(v)), variables)
        key = (c.name, title == "RMSE" ? "rmse_MC.sum" : "r2_MC.sum")
        noisy = k !== nothing && haskey(GM_NOISE, key) && length(u) == length(v) && u[1] == v[1] &&
                all(isequal(p, q) || abs(p - q) <= measured_noise_bound(q, GM_NOISE[key][k]; plain = 1.01e-5) for (p, q) in zip(parse.(Float64, u[2:end]), parse.(Float64, v[2:end])))
        noisy || (println("  $(c.name) report:\n    $x\n    $y"); return false)
    end
    return true
end

function gm_compare(c, r, text, draws)
    fx = GM_FX[c.name]
    label = c.name
    @test isempty(draws.permutations)
    for field in ("istable", "irestriction", "iunstable", "ixun", "infox")
        @test getfield(r, Symbol(field)) == gm_int(fx[field])
    end
    filters = copy(r.filters)
    if haskey(fx, "T.size")
        @test collect(size(r.T)) == gm_int(fx["T.size"])
        @test gm_close("$label T", r.T[:, :, 1], fx["T.first"], 1e-9) && gm_close("$label T.sum", sum(r.T; dims = 3), fx["T.sum"], 1e-9)
    end
    if r.calibration !== nothing
        q = r.calibration
        @test all(gm_rows(label, M, fx, "mat_irf$k", 1e-9) for (k, M) in enumerate(q.mat_irf))
        @test all(gm_rows(label, M, fx, "mat_moment$k", 1e-9) for (k, M) in enumerate(q.mat_moment))
        @test q.indx_irf == (fx["indx_irf"] .!= 0) && q.indx_moment == (fx["indx_moment"] .!= 0)
        append!(filters, q.filters)
    end
    for q in r.reduced_form
        name = "$(r.options.pprior ? "prior" : "mc")_$(q.endogenous)_vs_$(q.variable)_threshold"
        q.filter === nothing || push!(filters, q.filter)
        @test haskey(fx, "$name@extreme") == !isempty(q.extreme)
        isempty(q.extreme) && continue
        @test gm_close("$label $name extreme", q.extreme_pvalue, fx["$name@extreme_pvalue"], 1e-9)
        @test q.extreme == gm_int(fx["$name@extreme"])
    end
    if r.fit !== nothing
        q = r.fit
        @test gm_rows(label, [r.lpmat0[r.istable, :] r.lpmat[r.istable, :]], fx, "x", 1e-9)
        # log densities in units of their size, which reaches 1e10 far from the mode
        @test gm_rows(label, q.logpo2, fx, "logpo2", 1e-9)
        @test gm_rows(label, q.likelihood, fx, "likelihood", 1e-9)
        if !r.options.lik_only
            @test gm_rows(label, q.rmse_MC, fx, "rmse_MC", 1e-9)
            @test gm_rows(label, q.r2_MC, fx, "r2_MC", 1e-9)
            # the order of the draws for a variable whose fit doesn't vary is that of rounding errors
            kept = findall(!in(q.invariant), q.variables)
            m = length(q.variables)
            @test q.ixx[:, kept] == Int.(fx["ixx"][:, kept])
            @test gm_close("$label PP", q.PP[:, kept], fx["PP"][:, kept], 1e-9)
            @test gm_close("$label PPV", q.PPV[kept, kept, :], reshape(fx["PPV"], m, m, :)[kept, kept, :], 1e-9)
            haskey(fx, "rmse_mode") ? (@test gm_close("$label rmse_mode", q.rmse_mode, fx["rmse_mode"], 1e-9) && gm_close("$label r2_mode", q.r2_mode, fx["r2_mode"], 1e-9)) :
                                      (@test isempty(q.rmse_mode))
        end
        # MATLAB filters the variables only with the figures (nograph of an estimation command before stays in force)
        r.options.nograph && !r.options.lik_only || append!(filters, q.filters)
    end
    recorded = unique(first(split(k, '@')) for k in keys(fx) if endswith(k, "@pvalue"))
    # without restrictions MATLAB compares the stable draws with an empty group
    isempty(c.blocks) && setdiff!(recorded, ["prior_calib", "mc_calib"])
    @test sort(recorded) == sort([f.name for f in filters])
    foreach(f -> gm_filter(label, f, fx), filters)
    a, b = gm_report(text), gm_report(GM_REPORTS[c.name])
    @test gm_same_report(c, a, b, r.fit === nothing ? String[] : r.fit.variables)
    return nothing
end

@testset "sensitivity: the mappings against MATLAB Dynare 7.2" begin
    only_models = split(get(ENV, "GS_ONLY", ""), ','; keepempty = false)
    for key in unique((c.model, c.defines, c.blocks) for c in GM_CASES)
        isempty(only_models) || key[1] in only_models || continue
        gm_run(key..., isempty(key[3]) ? "sensitivity(stab = 0);" : "") do context, _
            before = (copy(context.work.params), copy(context.models[1].Sigma_e), deepcopy(context.work.likelihood))
            for c in GM_CASES
                (c.model, c.defines, c.blocks) == key || continue
                @testset "$(c.name)" begin
                    draws = Dynare.SensitivityDraws(permutations = copy(GM_PERMUTATIONS[c.name]))
                    r, text = gm_sensitivity(context, gm_options(c.options); draws = draws)
                    gm_compare(c, r, text, draws)
                end
            end
            @test isequal(before[1:2], (context.work.params, context.models[1].Sigma_e)) && string(before[3]) == string(context.work.likelihood)
        end
    end
end

@testset "sensitivity: the mappings in a .mod file, their figures and errors" begin
    commands = """
        moment_calibration; x, x, [0.005, 0.05]; end;
        irf_calibration; w(1:3), e, -; end;
        sensitivity(redform = 1, threshold_redform = [-0.3 -0.1], namendo = (w), namexo = (e), namlagendo = (x), rmse = 1, datafile = 'toy_data.csv', Nsam = 100, nodisplay, graph_format = (pdf),
                    alpha_rmse = 0.2);
        """
    gm_run("toy", "", "", commands) do context, text
        r = Dynare.sensitivity_results(context)
        @test r.calibration !== nothing && length(r.reduced_form) == 2 && r.fit !== nothing
        figures = vcat(r.calibration.figures, (q.figures for q in r.reduced_form)..., r.fit.figures)
        @test !isempty(figures) && all(f -> !isempty(f.files) && all(p -> filesize(p) > 1000, f.files), figures)
        @test occursin("Sensitivity analysis for calibration criteria", text) && occursin("trade off exists", text)
        run(; options...) = gm_sensitivity(context, Dict{String, Any}("nograph" => true, (String(k) => v for (k, v) in options)...); ntasks = 1)[1]
        serial = run(rmse = 1, datafile = "toy_data.csv", Nsam = 100)
        parallel = gm_sensitivity(context, Dict{String, Any}("nograph" => true, "rmse" => 1, "datafile" => "toy_data.csv", "Nsam" => 100); ntasks = 3)[1]
        @test all(isequal(getfield(serial.fit, k), getfield(parallel.fit, k)) for k in (:logpo2, :likelihood, :rmse_MC, :r2_MC, :ixx, :PP))
        @test isequal(serial.calibration.mat_moment, parallel.calibration.mat_moment)
        # what is not supported
        for (options, message) in ((redform = 1, namendo = "w") => "SS-ANOVA-R", (redform = 1, namendo = "w", logtrans_redform = 1) => "SS-ANOVA-R", (rmse = 1,) => "needs the option datafile",
                                   (first_obs = 3,) => "needs the option datafile", (load_rmse = 1,) => "not supported", (load_redform = 1,) => "not supported", (ppost = 1,) => "not supported",
                                   (datafile = "toy_data.csv", nobs = [10, 20]) => "recursive estimation", (loglinear = true,) => "not supported", (load_stab = 1, pprior = 0, neighborhood_width = 0.1) => "earlier",
                                   (redform = 1, namendo = "nobody", threshold_redform = [0, 1]) => "no such endogenous variable", (threshold_redform = [1],) => "two numbers",
                                   (rmse = 1, datafile = "nothing_here.csv") => "", (rmse = 1, datafile = "toy_data.csv", pfilt_rmse = 0.0001) => "leaves no draw")
            @test_throws message run(; options...)
        end
    end
    # in MATLAB the restrictions are part of the prior of an estimation
    @test_throws "part of the prior" gm_run((context, text) -> nothing, "toy", "", "toy_calib.inc", "estimation(datafile = 'toy_data.csv', mode_compute = 0, mh_replic = 0);")
    @test Dynare.restriction_range.(["3", "1:4", "-(1:4)", "(-1:1)", "-2:0", "-1"]) == [[3], 1:4, -1:-1:-4, -1:1, -2:0, [-1]]
    @test_throws "periods start at 1" gm_run((context, text) -> nothing, "toy", "", "", "irf_calibration; w(0), e, -; end;")
end
