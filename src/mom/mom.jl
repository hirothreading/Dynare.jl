# The method of moments toolbox of MATLAB Dynare 7.2 (matlab/+mom/, Dynare Team, GPL-3+): the blocks `matched_irfs` and
# `matched_irfs_weights` and the command `method_of_moments`. Only impulse-response matching is ported
# (`mom_method = irf_matching`); `mom_method = GMM` and `SMM` raise an error.
include("matched_irfs.jl")
include("mom_options.jl")
include("irf_objective.jl")
include("irf_matching.jl")
include("irf_matching_display.jl")
