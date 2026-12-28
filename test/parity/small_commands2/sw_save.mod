// Smets and Wouters (2007): parameters changed, steady state, file
@#include "sw2007_common.inc"
calfa = 0.24; constepinf = 0.7; constebeta = 0.21; ctrend = 0.45;
steady;
save_params_and_steady_state('sw_saved.txt');
