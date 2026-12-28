// the file of save_params_and_steady_state: with auxiliary variables (lags and leads of 2, an exogenous
// lag) and a deterministic exogenous variable, after initval and after steady
@#include "sv.inc"
initval;
y = 1; x = 2; e = 0; d = 0.5;
end;
save_params_and_steady_state('sv_initval.txt');
steady;
save_params_and_steady_state('sv_steady.txt');
