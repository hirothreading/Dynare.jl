// MATLAB reads the file that Dynare.jl wrote (julia_sw_saved.txt)
@#include "sw2007_common.inc"
load_params_and_steady_state('julia_sw_saved.txt');
save_params_and_steady_state('sw_fromjulia.txt');
