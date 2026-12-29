// oo_.posterior.metropolis.Variance against the covariance matrix of the same draws, with two chains that are far from having converged.
var y c;
varobs y c;
varexo e u;
parameters rho a;
rho = 0.8; a = 0.5;
model(linear);
y = rho*y(-1) + e;
c = a*y + 0.3*c(-1) + u;
end;
shocks;
var e; stderr 1;
var u; stderr 0.8;
end;
stoch_simul(order=1, periods=200, irf=0, nomoments, noprint);
verbatim;
writetable(array2table(oo_.endo_simul', 'VariableNames', {'y', 'c'}), 'data1.csv');
end;
estimated_params;
rho, 0.8, beta_pdf, 0.7, 0.1;
a, 0.5, normal_pdf, 0.5, 0.3;
end;
estimation(datafile='data1.csv', order=1, mode_compute=4, silent_optimizer, mh_replic=300, mh_nblocks=2, mh_drop=0.5, mh_jscale=0.02, mh_init_scale_factor=10, plot_priors=0, nodiagnostic, nograph);
verbatim;
draws = [];
for chain = 1:2
    f = load(sprintf('%s/metropolis/%s_mh1_blck%d.mat', M_.dname, M_.fname, chain));
    draws = [draws; f.x2(151:end, :)];
end
m = oo_.posterior.metropolis;
fprintf('CHECK draws kept: %d of each of 2 chains; means of rho in the chains: %.6f %.6f\n', size(draws, 1)/2, mean(draws(1:150, 1)), mean(draws(151:300, 1)));
fprintf('CHECK mean:     metropolis.mean     %.6f %.6f, of the draws %.6f %.6f\n', m.mean, mean(draws));
fprintf('CHECK variance: metropolis.Variance %.4e %.4e, of the draws %.4e %.4e\n', diag(m.Variance), var(draws, 1));
fprintf('CHECK the variance of rho in oo_.posterior_variance: %.4e\n', oo_.posterior_variance.parameters.rho);
end;
