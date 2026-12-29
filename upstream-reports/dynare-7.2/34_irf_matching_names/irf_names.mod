// The table that method_of_moments(mom_method=irf_matching) prints. In the block the responses of c come first, varobs begins with y.
// DUPLICATE=1: period 2 is given twice for c, with two values.
@#ifndef DUPLICATE
@#define DUPLICATE = 0
@#endif
var y c;
varobs y c;
varexo e;
parameters rho a;
rho = 0.8; a = 0.5;
model(linear);
y = rho*y(-1) + e;
c = a*y;
end;
shocks;
var e; stderr 1;
end;
estimated_params;
rho, 0.8, 0, 0.99;
end;
matched_irfs;
@#if DUPLICATE
var c; varexo e; periods 1:2 2; values 0.5 0.7;
@#else
var c; varexo e; periods 1:2; values 0.5;
@#endif
var y; varexo e; periods 1:2; values 0.9;
end;
method_of_moments(mom_method=irf_matching, mode_compute=0, cova_compute=0, nograph);
verbatim;
fprintf('CHECK DUPLICATE=@{DUPLICATE}: responses of c in the model: %.4f %.4f, of y: %.4f %.4f\n', 0.5, 0.5*0.8, 1, 0.8);
fprintf('CHECK data used, in the order of varobs: %s\n', mat2str(oo_.mom.data_moments', 4));
end;
