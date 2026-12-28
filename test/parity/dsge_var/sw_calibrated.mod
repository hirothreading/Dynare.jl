// Smets and Wouters (2007) as a DSGE-VAR with a calibrated weight of the DSGE prior. The estimation command is in cases.txt.
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', first_obs=71, nobs=156, dsge_var=1);
