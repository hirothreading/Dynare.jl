// The Jacobian of the theoretical moments at order 3 (pruned state space): analytic (analytic_derivation_mode = 0) against
// Dynare's own finite differences (analytic_derivation_mode = -1), and the rank that identification finds.
// The standard error of the shock and sigA enter the model as a product only: 5 parameters, rank 4. Brock and Mirman's model.
var C K A;
varobs C;
varexo e;
parameters alph betta rhoA sigA;
alph = 0.35; betta = 0.99; rhoA = 0.9; sigA = 0.6;
model;
C^(-1) = alph*betta*C(+1)^(-1)*A(+1)*K^(alph-1);
K = A*K(-1)^alph - C;
log(A) = rhoA*log(A(-1)) + sigA*e;
end;
shocks;
var e = 1;
end;
steady_state_model;
A = 1;
K = (alph*betta)^(1/(1-alph));
C = K^alph - K;
end;
steady;
identification(order=3, ar=3, tol_rank=1e-6, tol_deriv=1e-5, analytic_derivation_mode=0, no_identification_strength, no_identification_spectrum, nograph);
verbatim;
file = [M_.dname '/identification/' M_.fname '_identif.mat'];
analytic = load(file);
end;
identification(order=3, ar=3, tol_rank=1e-6, tol_deriv=1e-5, analytic_derivation_mode=-1, no_identification_strength, no_identification_spectrum, nograph);
verbatim;
numerical = load(file);
m0 = analytic.ide_moments_point; m1 = numerical.ide_moments_point;
names = {'stderr e', 'alph', 'betta', 'rhoA', 'sigA'};
for j = 1:5
    fprintf('CHECK %-8s: largest difference of the column of dMOMENTS %.1e, largest element %.1e\n', names{j}, max(abs(m0.dMOMENTS(:,j)-m1.dMOMENTS(:,j))), max(abs(m1.dMOMENTS(:,j))));
end
fprintf('CHECK rank of the Jacobian of the moments: analytic %d, finite differences %d (of 5 parameters)\n', m0.rank, m1.rank);
end;
