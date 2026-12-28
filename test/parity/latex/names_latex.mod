// TeX names and long names (underscores, percent signs, backslashes), equation tags, exogenous deterministic
// variables (a fourth table of definitions), a steady_state_model block and a parameter without value.
var y $Y_t$ (long_name='Output, in % of trend') c ${\hat{c}}$ (long_name='private_consumption') k;
varexo e $\varepsilon_{t}$ (long_name='TFP_shock');
varexo_det tau $\tau$ (long_name='tax_rate 50%');
parameters alpha $\alpha$ (long_name='Capital share (in %)') betta $\beta$ delta $\delta_{K}$ rho_z $\rho_{z}$ sig
    unused_p $\frac{a}{b}$ (long_name='never_set');
alpha = 0.36; betta = 0.99; delta = 0.025; rho_z = 0.9; sig = -2.25e-3;

model;
[name = 'Production_function', mcp = 'k > 0']
y = exp(e)*k(-1)^alpha + rho_z*e(-1)*0;
[name = 'Euler equation']
1/c = betta/c(+1)*(alpha*y(+1)/k + 1 - delta)*(1 - 0*tau);
k = y - c + (1-delta)*k(-1);
end;

steady_state_model;
k = (alpha/(1/betta - 1 + delta))^(1/(1-alpha));
y = k^alpha;
c = y - delta*k;
end;

shocks; var e; stderr 0.01; end;

write_latex_original_model(write_equation_tags);
write_latex_dynamic_model(write_equation_tags);
write_latex_static_model(write_equation_tags);
write_latex_steady_state_model;
write_latex_definitions;
write_latex_parameter_table;
collect_latex_files;
