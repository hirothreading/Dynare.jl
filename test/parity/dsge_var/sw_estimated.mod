// Smets and Wouters (2007) as a DSGE-VAR with an estimated weight of the DSGE prior. The estimation command is in cases.txt.
@#include "sw2007_common.inc"
estimated_params;
dsge_prior_weight, 1, , , uniform_pdf, , , 0, 10;
end;
estimation(datafile='usmodel_data.csv', first_obs=71, nobs=156, dsge_var, dsge_varlag=2);
