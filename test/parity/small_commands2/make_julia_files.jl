# Writes julia_sv_steady.txt and julia_sw_saved.txt, the inputs of make_fixtures.m that MATLAB reads with
# load_params_and_steady_state: the files that Dynare.jl writes for sv_save.mod and sw_save.mod.
# Run from the repository root: julia --project=. test/parity/small_commands2/make_julia_files.jl
using Dynare

const HERE = @__DIR__
tmp = mktempdir()
for f in ("sv_save.mod", "sv.inc", "sw_save.mod")
    cp(joinpath(HERE, f), joinpath(tmp, f))
end
for f in ("sw2007_common.inc", "usmodel_data.csv")
    cp(joinpath(HERE, "..", "sw2007", f), joinpath(tmp, f))
end
cd(tmp) do
    dynare("sv_save.mod", "stoponerror")
    dynare("sw_save.mod", "stoponerror")
end
cp(joinpath(tmp, "sv_steady.txt"), joinpath(HERE, "julia_sv_steady.txt"); force = true)
cp(joinpath(tmp, "sw_saved.txt"), joinpath(HERE, "julia_sw_saved.txt"); force = true)
