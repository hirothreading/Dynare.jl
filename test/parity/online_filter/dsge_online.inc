// ../particle_filters/dsge.inc (the model, the data and the observed variables of Dynare 7.2's tests/particle/dsge_base_Liu_West.mod) with narrower uniform priors. With those of that file (alp up to
// 0.99, tau up to 100) the residuals of the static model are differences of numbers as large as 1e20, and rounding decides whether they are below the tolerance of the steady state
// (options_.solve_tolf), that is, whether a draw of the parameters is kept.
@#include "dsge.inc"
estimated_params_remove;
alp; bet; tet; tau; delt;
end;
estimated_params;
alp, uniform_pdf,,, 0.2, 0.6;
bet, uniform_pdf,,, 0.9, 0.9999;
tet, uniform_pdf,,, 0.2, 0.6;
tau, uniform_pdf,,, 0.5, 5;
delt, uniform_pdf,,, 0.005, 0.05;
end;
estimated_params_init;
alp, 0.4;
bet, 0.99;
tet, 0.357;
tau, 2;
delt, 0.02;
end;
