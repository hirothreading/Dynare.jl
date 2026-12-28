// after endval, the file holds the terminal side (MATLAB's oo_.steady_state)
@#include "ev.inc"
save_params_and_steady_state('ev_endval.txt');
steady;
save_params_and_steady_state('ev_steady.txt');
