# The method of moments toolbox of MATLAB Dynare 7.2 (matlab/+mom/, Dynare Team, GPL-3+): the blocks `matched_moments`, `matched_irfs` and
# `matched_irfs_weights` and the command `method_of_moments` (`mom_method` = GMM, SMM or irf_matching).
include("matched_irfs.jl")
include("matched_moments.jl")
include("mom_options.jl")
include("irf_objective.jl")
include("moments_objective.jl")
include("moments_derivatives.jl")
include("irf_matching.jl")
include("irf_matching_display.jl")
include("gmm_smm.jl")
include("gmm_smm_display.jl")
