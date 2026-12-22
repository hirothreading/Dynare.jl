# Which Dynare preprocessor binary the tests run, for the checks that depend on it (included by
# those test files). DYNARE_PREPROCESSOR unset: the binary of DynarePreprocessor_jll (the pinned
# build, tag julia-7.0.0). DYNARE_PREPROCESSOR set: the tests assume it is the preprocessor of
# MATLAB Dynare 7.2 (<dynare>/preprocessor/dynare-preprocessor), which accepts the 7.2 options the
# pinned build rejects and rejects the pinned build's Julia-only syntax (src/DynarePreprocessor.jl,
# JULIA_ONLY_PREPROCESSOR_SYNTAX).
using Dynare
if !@isdefined(PP_STOCK_72)
    const PP_STOCK_72 = Dynare.external_preprocessor()
end

# the message of the preprocessor's error in the last dynare() call that returned no context
pp_last_error_message() = (e = Dynare.last_preprocessor_error(); e === nothing ? "" : sprint(showerror, e))
