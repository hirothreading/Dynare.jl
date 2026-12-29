// Three Jacobians of identification at order 3. The parameter c enters the third derivatives of the model only.
// y has a decision rule that depends on the variance of the shocks: x(+1)^2 has the mean rho^2*x^2 + var(e).
var y x z;
varobs y x;
varexo e u;
parameters rho a b c;
rho = 0.7; a = 0.4; b = 0.3; c = 0.5;
model;
x = rho*x(-1) + e;
z = 0.5*z(-1) + u;
y = a*y(+1) + x + z + b*x*x(+1)^2 + c*x^2*z;
end;
shocks;
var e; stderr 0.8;
var u; stderr 0.5;
end;
steady_state_model;
x = 0; z = 0; y = 0;
end;
steady;
identification(order=3, analytic_derivation_mode=0, no_identification_strength, no_identification_moments, grid_nbr=20, nograph);
verbatim;
file = [M_.dname '/identification/' M_.fname '_identif.mat'];
analytic = load(file);
end;
identification(order=3, analytic_derivation_mode=-1, no_identification_strength, no_identification_moments, grid_nbr=20, nograph);
verbatim;
numerical = load(file);
names = {'stderr e', 'stderr u', 'rho', 'a', 'b', 'c'};
s0 = analytic.ide_spectrum_point.dSPECTRUM_NO_MEAN; s1 = numerical.ide_spectrum_point.dSPECTRUM_NO_MEAN;
for j = 1:6
    fprintf('CHECK spectrum, G(j,j) for %-8s: analytic %.6f, finite differences %.6f\n', names{j}, s0(j,j), s1(j,j));
end
d = analytic.ide_dynamic_point;
fprintf('CHECK dynamic model: rank of the Jacobian %d of 4 parameters\n', d.rank);
fprintf('CHECK dynamic model: largest derivative with respect to c %g\n', full(max(abs(d.dDYNAMIC(:, 4)))));
fprintf('CHECK dynamic model: nonzero elements of DYNAMIC %d, rows of dDYNAMIC with a derivative %d\n', nnz(d.DYNAMIC), numel(d.ind_dDYNAMIC));
end;
