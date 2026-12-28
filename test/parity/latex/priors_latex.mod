// Every shape of prior, with and without bounds p3 and p4, and every type of estimated parameter (standard
// deviations and correlations of shocks and of measurement errors, parameters), declared out of MATLAB's order.
var y $Y$ pie $\pi$ r;
varexo e_a $\epsilon^{a}$ e_b;
parameters pa $p_{a}$ pb pc pd pe pf pg ph pk pl pm pn po;
pa=0.5; pb=2; pc=0.1; pd=0.5; pe=1; pf=1; pg=2; ph=0.1; pk=0.5; pl=0.5; pm=1; pn=0.5; po=0.02;

model(linear);
y = pa*y(+1) - 0.1*(r - pie(+1)) + e_a + 0*(pb+pc+pd+pe+pf+pg+ph+pk+pl+pm+pn+po);
pie = 0.9*pie(+1) + 0.1*y + e_b;
r = 1.5*pie + 0.1*r(-1);
end;

shocks; var e_a; stderr 0.01; var e_b; stderr 0.01; end;

varobs y pie;

estimated_params;
pa, beta_pdf, 0.5, 0.2;
pb, gamma_pdf, 2, 0.5, 1;
pc, normal_pdf, 0.1, 0.5;
pd, normal_pdf, 0.5, 0.5, 0, 1;
pe, uniform_pdf, , , 0, 3;
pf, uniform_pdf, 1, 0.5;
pg, weibull_pdf, 2, 1;
ph, inv_gamma_pdf, 0.3, 0.2, 0.1;
pk, beta_pdf, 0.5, 0.45;
pl, beta_pdf, 0.6, 0.2, -1, 2;
pm, gamma_pdf, 0.5, 0.8;
pn, weibull_pdf, 1.5, 1, 0.5;
po, inv_gamma2_pdf, 0.02, 0.01;
corr y, pie, beta_pdf, 0.1, 0.2, -1, 1;
corr e_a, e_b, normal_pdf, 0, 0.3;
stderr y, inv_gamma_pdf, 0.01, inf;
stderr pie, gamma_pdf, 0.1, 0.05;
stderr e_a, inv_gamma_pdf, 0.01, inf;
stderr e_b, inv_gamma2_pdf, 0.02, inf;
end;

write_latex_prior_table;
write_latex_definitions;
write_latex_parameter_table;
collect_latex_files;
