// Smets and Wouters (2007), ../sw2007/sw2007_common.inc with its 36 estimated parameters and its data. COMMAND: the options of an estimation command
@#include "../sw2007/sw2007_common.inc"
@#ifdef COMMAND
estimation(order=1, datafile='usmodel_data.csv', mh_replic=0, plot_priors=0, nograph, @{COMMAND});
@#endif
