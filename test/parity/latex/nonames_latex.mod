// No TeX names, no long names and no priors; underscores in the names; leads and lags of two periods (auxiliary
// variables); commands on one line, with parentheses and comments. write_latex_prior_table writes no file.
var y_gap pi_t i_rate;
varexo e_y e_i;
parameters beta_f rho_i phi_pi unset_p;
beta_f = 0.99; rho_i = 0.5; phi_pi = 1.5;

model(linear);
y_gap = y_gap(+2) - (i_rate - pi_t(+1)) + e_y;
pi_t = beta_f*pi_t(+1) + 0.1*y_gap + 0.01*pi_t(-2);
i_rate = rho_i*i_rate(-1) + (1-rho_i)*phi_pi*pi_t + e_i(-1) + 0*unset_p;
end;

shocks; var e_y; stderr 0.01; var e_i; stderr 0.01; end;

write_latex_original_model;
write_latex_dynamic_model(write_equation_tags);
write_latex_static_model;
write_latex_definitions(); write_latex_parameter_table ;  % two commands on one line
write_latex_prior_table;
collect_latex_files ();
