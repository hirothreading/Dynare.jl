// load after endval replaces the terminal side: the perfect foresight path that follows uses it
@#include "ev.inc"
load_params_and_steady_state('ev_in.txt');
save_params_and_steady_state('ev_loaded.txt');
perfect_foresight_setup(periods = 30);
perfect_foresight_solver;
dynatype(ev_path);
