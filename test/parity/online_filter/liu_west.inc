// tests/particle/dsge_base_Liu_West.mod of Dynare 7.2 (Copyright (C) Dynare Team, GPL-3 or later; see SOURCE.md): the model, the estimated parameters and
// the data of ../particle_filters/dsge.inc, with that file's own initial values of the standard deviations of the measurement errors.
@#include "dsge.inc"
estimated_params_init;
	stderr y, .001;
	stderr l, .001;
	stderr i, .001;
end;
