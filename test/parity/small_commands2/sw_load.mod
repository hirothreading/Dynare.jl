// Smets and Wouters (2007) loading MATLAB's file (matlab_sw_saved.txt)
@#include "sw2007_common.inc"
load_params_and_steady_state('matlab_sw_saved.txt');
save_params_and_steady_state('sw_loaded.txt');
steady;
save_params_and_steady_state('sw_loaded_steady.txt');
