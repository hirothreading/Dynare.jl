// The minimal system criterion of identification (Komunjer and Ng, 2011) when the solution has a redundant state.
// y = x, so the two states x(-1) and y(-1) move together. The observed variable is an ARMA(1,1), c = rho*c(-1) + e + a*e(-1):
// rho, a and the standard error of e are identified.
var c x y;
varobs c;
varexo e;
parameters rho a;
rho = 0.8; a = 0.3;
model(linear);
x = rho*x(-1) + e;
y = x;
c = x + a*y(-1);
end;
shocks;
var e; stderr 0.5;
end;
steady;
stoch_simul(order=1, periods=0, irf=0, nomoments, noprint);
identification(ar=3, no_identification_strength, nograph);
verbatim;
r = load([M_.dname '/identification/' M_.fname '_identif.mat']);
fprintf('CHECK rank by the moments %d, by the spectrum %d, of 3 parameters\n', r.ide_moments_point.rank, r.ide_spectrum_point.rank);
if isfield(r.ide_minimal_point, 'rank')
    fprintf('CHECK minimal system: rank %d of %d columns\n', r.ide_minimal_point.rank, size(r.ide_minimal_point.dMINIMAL, 2));
else
    fprintf('CHECK minimal system: skipped, "Order condition for dMINIMAL failed"\n');
end
% the matrices of the minimal system, c = C*s(-1) + D*e, s = A*s(-1) + B*e, and their derivatives with respect to rho
dr = oo_.dr; o = options_; o.analytic_derivation_mode = 0;
i = dr.order_var(M_.nstatic+(1:M_.nspred));   % x and y, the states
dr.derivs = identification.get_perturbation_params_derivs(M_, o, estim_params_, dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state, 1:2, 1, [], 0);
s = dr.inv_order_var(i); ic = dr.inv_order_var(1);
S = struct('A', dr.ghx(s,:), 'B', dr.ghu(s,:), 'C', dr.ghx(ic,:), 'D', dr.ghu(ic,:), ...
           'dA', dr.derivs.dghx(s,:,:), 'dB', dr.derivs.dghu(s,:,:), 'dC', dr.derivs.dghx(ic,:,:), 'dD', dr.derivs.dghu(ic,:,:));
[ok, n, m] = identification.get_minimal_state_representation(S, 1);
fprintf('CHECK minimal system with %d state: A = %g, dA/drho = %g (A = rho)\n', n, m.A, m.dA(1,1,2));
end;
