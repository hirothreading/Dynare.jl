# Which Dynare preprocessor binary the tests run, for the checks that depend on it (included by
# those test files). Three binaries exist (PORTING_STATUS.md, "Preprocessor: towards 7.2"):
#   - the one of DynarePreprocessor_jll (the pinned build, tag julia-7.0.0; DYNARE_PREPROCESSOR unset): it rejects the
#     options that Dynare 7.0 to 7.2 added and accepts the Julia-only syntax (src/DynarePreprocessor.jl,
#     JULIA_ONLY_PREPROCESSOR_SYNTAX);
#   - the one of MATLAB Dynare 7.2 (<dynare>/preprocessor/dynare-preprocessor): the reverse;
#   - the build of preprocessor/ (Dynare 7.2 with the Julia-only commits): it accepts both.
# The two properties are probed with the binary in use, once.
using Dynare
if !@isdefined(PP_72)
    const PP_PROBE = "var y; varexo e; parameters rho; rho = 0.5;\nmodel; y = rho*y(-1) + e; end;\n"
    # the options and syntax of Dynare 7.2 (probe: skew in a shocks block, new in 7.0)
    const PP_72 = Dynare.preprocessor_accepts(PP_PROBE * "shocks; var e; stderr 0.01; skew e = 0.2; end;\n")
    # the Julia-only syntax (probe: the option nonstationary of stoch_simul)
    const PP_JULIA_SYNTAX = Dynare.preprocessor_accepts(PP_PROBE * "shocks; var e; stderr 0.01; end;\nstoch_simul(order = 1, nonstationary);\n")
end

# the message of the preprocessor's error in the last dynare() call that returned no context
pp_last_error_message() = (e = Dynare.last_preprocessor_error(); e === nothing ? "" : sprint(showerror, e))
