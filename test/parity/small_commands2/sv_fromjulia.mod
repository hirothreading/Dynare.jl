// MATLAB reads the file that Dynare.jl wrote (julia_sv_steady.txt)
@#include "sv.inc"
load_params_and_steady_state('julia_sv_steady.txt');
save_params_and_steady_state('sv_fromjulia.txt');
