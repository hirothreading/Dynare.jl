// parity/sw2007_coverage commands fixture model (README.md): Smets and Wouters (2007).
@#include "sw2007_common.inc"

epilogue;
pinf4 = pinf + pinf(-1) + pinf(-2) + pinf(-3);
ygap = y - yf;
end;

estimation(datafile='usmodel_data.csv', mode_file=usmodel_mode, mode_compute=0, mh_replic=0, plot_priors=0, nograph, nodiagnostic, smoother, consider_all_endogenous);
shock_decomposition(parameter_set=posterior_mode, with_epilogue, nograph) y pinf;
