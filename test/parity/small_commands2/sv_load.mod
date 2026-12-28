// a hand-made file: unknown names (zzz and the auxiliary variables, which the preprocessor doesn't know),
// missing names (a, AUX) keep their values or are completed
@#include "sv.inc"
initval;
y = 1; x = 2; e = 0; d = 0.5;
end;
load_params_and_steady_state('sv_in.txt');
save_params_and_steady_state('sv_loaded.txt');
