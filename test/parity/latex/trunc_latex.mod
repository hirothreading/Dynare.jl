// The option prior_trunc of estimation holds for the prior table written after it: other bounds, "Bounds*" and the
// notes about the truncation.
var y; varexo e;
parameters rho $\rho$ mu;
rho = 0.5; mu = 0.1;

model(linear);
y = mu + rho*y(-1) + e;
end;

shocks; var e; stderr 0.1; end;

varobs y;

estimated_params;
rho, beta_pdf, 0.5, 0.2;
mu, normal_pdf, 0.1, 0.5;
stderr e, inv_gamma_pdf, 0.1, inf;
end;

estimation(datafile = 'trunc_data.csv', mode_compute = 0, mh_replic = 0, prior_trunc = 0.05, nograph);

write_latex_prior_table;
collect_latex_files;
