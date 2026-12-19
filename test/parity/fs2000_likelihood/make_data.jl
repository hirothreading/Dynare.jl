# Builds fs2000_data.csv from Dynare's examples/fsdat_simul.m (see README.md, "Data").
# Usage: julia make_data.jl /path/to/dynare/examples/fsdat_simul.m
# Writes value - 1 (the Dynare.jl fs2000.mod subtracts 1 in its observation equations),
# printed with 17 significant digits so that MATLAB and Julia read identical doubles.
using Printf

function read_series(text, name)
    m = match(Regex(name * raw"\s*=\s*\[(.*?)\];", "s"), text)
    m === nothing && error("series $name not found")
    return parse.(Float64, split(strip(m.captures[1])))
end

src = ARGS[1]
text = read(src, String)
gy = read_series(text, "gy_obs")
gp = read_series(text, "gp_obs")
length(gy) == length(gp) || error("series lengths differ")
open(joinpath(@__DIR__, "fs2000_data.csv"), "w") do io
    println(io, "gy_obs,gp_obs")
    for (a, b) in zip(gy, gp)
        @printf(io, "%.17g,%.17g\n", a - 1, b - 1)
    end
end
println("wrote $(length(gy)) rows from $src")
