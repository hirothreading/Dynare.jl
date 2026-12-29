# The nonlinear filters: the likelihood of a model approximated at order 2 or 3, `estimation(order = 2)` and `estimation(order = 3)`.
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3+): matlab/nonlinear-filters/, matlab/estimation/non_linear_dsge_likelihood.m,
# matlab/estimation/check_particle_filter_options.m, and the parts for order > 1 of dynare_estimation_1.m and initial_estimation_checks.m.
# The files here:
#   options.jl       the options of the command and their checks
#   linear_algebra.jl  small factorizations without allocations, reduced_rank_cholesky.m, probability2.m
#   reduced_form.jl  the decision rules of the states and of the observed variables, evaluated for many particles at a time (the MEX files
#                    local_state_space_iteration_2 and _3), with and without pruning
#   resampling.jl    resample.m, traditional_resampling.m, multivariate_smooth_resampling.m, univariate_smooth_resampling.m, neff.m
#   kalman_step.jl   the sigma points and the Kalman step that nlkf, gf, gmf and cpf share
#   filters.jl       nonlinear_kalman_filter.m, gaussian_filter.m, sequential_importance_particle_filter.m, auxiliary_particle_filter.m,
#                    gaussian_mixture_filter.m, conditional_particle_filter.m
#   likelihood.jl    non_linear_dsge_likelihood.m and how it enters the estimation
#   online.jl        the online filter (posterior_sampling_method = 'online'): online_auxiliary_filter.m, solve_model_for_online_filter.m
#
# How it enters the estimation: the observations are wrapped in a `NonlinearSample`, as those of a DSGE-VAR in a `DsgeVarSample`. The mode
# searches, the Hessian, mode_check and the MCMC take their objective from `newrat_objective` and `DSGELogPosteriorDensity`, whose methods for a
# `NonlinearSample` give the nonlinear likelihood.
# Parity test: test/parity/particle_filters.

include("options.jl")
include("linear_algebra.jl")
include("reduced_form.jl")
include("resampling.jl")
include("kalman_step.jl")
include("filters.jl")
include("likelihood.jl")
include("online.jl")
