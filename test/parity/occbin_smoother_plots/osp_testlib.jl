# Helpers of the parity tests test/parity/occbin_smoother_plots and test/parity/shock_decomposition_graphs
# (README.md of each): the reader of the fixtures written by osp_run_cases.m, the comparison of the OccBin
# smoother's figures with MATLAB's, and the graph files in Dynare.jl's names.

const OSP_TOL = 1e-9        # |Julia - MATLAB| <= OSP_TOL * max(1, |MATLAB|)

osp_num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)

# <case>.csv and <case>.f64 (format: osp_run_cases.m): flags ('flag,<name>' => values), arrays, the figures MATLAB
# saved (in order), the errors of the MATLAB run (none expected)
function osp_fixture(dir, case)
    raw = read(joinpath(dir, "$case.f64"))
    v = ltoh.(collect(reinterpret(Float64, raw)))
    scalars = Dict{String, Vector{String}}()
    arrays = Dict{String, Matrix{Float64}}()
    figs = Dict{Any, Any}[]
    errors = String[]
    for l in eachline(joinpath(dir, "$case.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        if f[1] == "error"
            push!(errors, join(f[2:end], ','))
        elseif f[1] == "array"
            off, r, c = parse.(Int, f[end-2:end])
            arrays[join(f[2:end-3], ',')] = reshape(v[off+1:off+r*c], r, c)
        elseif f[1] == "fig"
            push!(figs, Dict{Any, Any}(:folder => String(f[3]), :file => String(f[4]), :name => join(f[5:end-1], ','),
                                       :visible => String(f[end]), :annot => Any[], :axes => Dict{Int, Any}()))
        elseif f[1] == "formats"
            figs[parse(Int, f[2])][:formats] = String.(f[3:end])
        elseif f[1] == "nodisplay"
            figs[parse(Int, f[2])][:nodisplay] = f[3] == "1"
        elseif f[1] == "annot"
            push!(figs[parse(Int, f[2])][:annot], (string = String(f[4]), color = Tuple(osp_num.(f[5:7])),
                                                    pos = osp_num.(f[8:11])))
        elseif f[1] == "axes"
            figs[parse(Int, f[2])][:axes][parse(Int, f[3])] =
                Dict{Symbol, Any}(:grid => osp_num.(f[4:6]), :title => join(f[7:end], ','), :objs => Any[])
        elseif f[1] == "labels"
            ax = figs[parse(Int, f[2])][:axes][parse(Int, f[3])]
            ax[:xlabel], ax[:ylabel] = String(f[4]), String(f[5])
        elseif f[1] == "lim"
            ax = figs[parse(Int, f[2])][:axes][parse(Int, f[3])]
            x = osp_num.(f[4:9])
            ax[:xlim], ax[:ylim], ax[:xauto], ax[:yauto] = (x[1], x[2]), (x[3], x[4]), x[5] == 1, x[6] == 1
        elseif f[1] == "obj"
            ax = figs[parse(Int, f[2])][:axes][parse(Int, f[3])]
            push!(ax[:objs], (key = "xy_$(f[2])_$(f[3])_$(f[4])", type = String(f[5]), style = String(f[6]),
                              marker = String(f[7]), color = Tuple(osp_num.(f[8:10])), width = osp_num(f[11]),
                              n = parse(Int, f[12]), seq = f[13] == "1"))
        else
            scalars[join(f[1:min(2, end)], ',')] = String.(f[3:end])
        end
    end
    out = []
    for d in figs
        axes = [d[:axes][a] for a in sort(collect(keys(d[:axes])))]
        for ax in axes
            ax[:objs] = [(o..., xy = !haskey(arrays, o.key) ? nothing :
                                     o.seq ? hcat(1.0:o.n, vec(arrays[o.key])) : arrays[o.key]) for o in ax[:objs]]
        end
        push!(out, (folder = d[:folder], file = d[:file], name = d[:name], visible = d[:visible],
                    formats = get(d, :formats, String[]), nodisplay = get(d, :nodisplay, false), annot = d[:annot],
                    axes = axes))
    end
    return (scalars = scalars, arrays = arrays, figs = out, errors = errors)
end

osp_gap(j::Real, m::Real) = (isnan(j) && isnan(m)) || j == m ? 0.0 : abs(j - m) / max(1.0, abs(m))
osp_gap(j::AbstractArray, m::AbstractArray) = size(j) == size(m) ? maximum(osp_gap.(j, m); init = 0.0) : Inf

# Julia's OccBin smoother figures (all figures of the OccbinSmootherPlotResults `plots`, in order) against
# MATLAB's (`mfigs`, in the order dyn_saveas saved them): figure names, file names, grids, panel positions,
# titles, objects (colour, line style, width) and text boxes (string, colour) exactly; data and the x limits
# MATLAB sets within OSP_TOL; MATLAB's y limits are automatic (none in Julia). Returns the largest gap.
function osp_compare(plots, mfigs, model; label = model)
    jfigs = [(fig, annot) for r in plots for (fig, annot) in zip(r.figures, r.annotations)]
    gap = 0.0
    @test length(jfigs) == length(mfigs)
    length(jfigs) == length(mfigs) || (println("  $label: $(length(jfigs)) figures, MATLAB $(length(mfigs))"); return Inf)
    for ((jf, annot), mf) in zip(jfigs, mfigs)
        ok = jf.name == mf.name && jf.matlab_file == "$(mf.folder)/$(mf.file)" && jf.file == mf.file
        ok || println("  $label: figure $(jf.name) / $(jf.matlab_file), MATLAB $(mf.name) / $(mf.folder)/$(mf.file)")
        @test ok
        @test [a[1] for a in annot] == [a.string for a in mf.annot]
        @test [a[2] for a in annot] == [a.color for a in mf.annot]
        @test length(jf.panels) == length(mf.axes)
        length(jf.panels) == length(mf.axes) || continue
        for (p, ax) in zip(jf.panels, mf.axes)
            @test [jf.nr, jf.nc, p.position] == ax[:grid]
            @test p.title == ax[:title]
            @test ax[:xlabel] == "" && ax[:ylabel] == ""
            @test length(p.series) == length(ax[:objs])
            length(p.series) == length(ax[:objs]) || continue
            for (s, o) in zip(p.series, ax[:objs])
                same = String(s.kind) == o.type && s.color == o.color && s.linestyle == o.style && s.width == o.width &&
                       o.marker == "none"
                same || println("  $label: $(jf.file) $(p.title): $(s.kind) $(s.color) $(s.linestyle) $(s.width), MATLAB $o")
                @test same
                @test o.xy !== nothing
                o.xy === nothing || (gap = max(gap, osp_gap(hcat(s.x, s.y), o.xy)))
            end
            @test (p.xlim === nothing) == ax[:xauto]
            p.xlim === nothing || (gap = max(gap, osp_gap(collect(p.xlim), collect(ax[:xlim]))))
            @test p.ylim === nothing && ax[:yauto]
        end
    end
    @printf("  %-34s %3d figures, largest gap %.1e\n", label, length(jfigs), gap)
    @test gap <= OSP_TOL
    return gap
end

# MATLAB's graph file name (<model>/graphs/<file>) in Dynare.jl's name, or nothing for a file that `keep`
# rejects: the OccBin smoother's files keep MATLAB's name (as occbin_graph's); the others as
# ../posterior_graphs2 (<model>_ dropped, Name<k> -> Name_<k>); eps and fig -> png
function osp_julia_name(f, model; keep = _ -> true)
    m = match(r"^(.*)\.(eps|pdf|fig)$", f)
    m === nothing && return nothing
    base, ext = m.captures[1], m.captures[2] == "pdf" ? "pdf" : "png"
    keep(base) || return nothing
    if !occursin("_smoothedshocks_occbin", base)
        base = replace(base, Regex("^$(model)_") => "")
        n = match(r"^(PriorsAndPosteriors|Priors|SmoothedShocks|SmoothedObservationErrors|HistoricalAndSmoothedVariables)([0-9]+)$", base)
        n === nothing || (base = "$(n.captures[1])_$(n.captures[2])")
    end
    return "$base.$ext"
end

# files.csv: the graph files of each MATLAB run (case == model), in Dynare.jl's names
function osp_matlab_files(dir; keep = _ -> true)
    files = Dict{String, Set{String}}()
    for (case, folder, f) in keys(osp_matlab_other_files(dir))
        folder == "graphs" || continue
        j = osp_julia_name(f, case; keep = keep)
        j === nothing || push!(get!(files, case, Set{String}()), j)
    end
    return files
end

# every row of files.csv: (case, folder, file)
function osp_matlab_other_files(dir)
    rows = Dict{NTuple{3, String}, Bool}()
    for l in eachline(joinpath(dir, "files.csv"))
        (startswith(l, "#") || l == "case,folder,file") && continue
        case, folder, f = split(l, ','; limit = 3)
        rows[(String(case), String(folder), String(f))] = true
    end
    return rows
end

osp_graph_files(tmp, model; keep = _ -> true) =
    (d = joinpath(tmp, model, "graphs");
     isdir(d) ? Set(f for f in readdir(d) if keep(first(splitext(f)))) : Set{String}())

function osp_setup(tmp, dir, inputs)
    for (sub, file) in inputs
        cp(joinpath(dir, "..", sub, file), joinpath(tmp, file); force = true)
    end
    for f in readdir(dir)
        endswith(f, ".mod") && cp(joinpath(dir, f), joinpath(tmp, f); force = true)
    end
end

function osp_run(tmp, model)
    for d in ("graphs", "output", "Output")
        rm(joinpath(tmp, model, d); recursive = true, force = true)
    end
    return cd(() -> dynare(joinpath(tmp, "$model.mod"), "stoponerror"), tmp)
end
