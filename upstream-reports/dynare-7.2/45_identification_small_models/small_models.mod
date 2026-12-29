// identification on small models.
//   CASE=1: one endogenous variable;  CASE=2: no lags and leads;  CASE=3: checks_via_subsets with one parameter;  CASE=4: checks_via_subsets with the default tol_rank in a
//   model where one of the three parameters (b, which enters nowhere) is not identified;  CASE=5: the same with tol_rank=1e-10;  CASE=6: load_ident_files;
//   CASE=7: a linear model with order=2;  CASE=0: runs.
@#ifndef CASE
@#define CASE = 0
@#endif
@#if CASE == 1
var y;
@#else
var y c;
@#endif
varobs y;
varexo e;
parameters rho a b;
rho = 0.8; a = 0.5; b = 0.3;
@#if CASE == 1
model;
y = rho*y(-1) + e;
end;
@#elseif CASE == 2
model;
y = rho*e;
c = a*y;
end;
@#elseif CASE == 7
model(linear);
y = rho*y(-1) + e;
c = a*c(+1) + y;
end;
@#else
model;
y = rho*y(-1) + a*c(-1) + e;
c = 0.5*c(-1) + e;
end;
@#endif
shocks;
var e; stderr 1;
end;
steady;
estimated_params;
rho, 0.8, normal_pdf, 0.8, 0.1;
@#if CASE == 4 || CASE == 5 || CASE == 0
a, 0.5, normal_pdf, 0.5, 0.1;
b, 0.3, normal_pdf, 0.3, 0.1;
@#endif
end;
@#if CASE == 0 || CASE == 1 || CASE == 2
identification(no_identification_strength, nograph);
@#elseif CASE == 3 || CASE == 4
identification(no_identification_strength, nograph, checks_via_subsets=1);
@#elseif CASE == 5
identification(no_identification_strength, nograph, checks_via_subsets=1, tol_rank=1e-10);
@#elseif CASE == 6
identification(no_identification_strength, nograph);
identification(no_identification_strength, nograph, load_ident_files=1);
@#elseif CASE == 7
identification(order=2, no_identification_strength, nograph);
@#endif
verbatim;
fprintf('CHECK CASE @{CASE}: the command ended\n');
@#if CASE == 4 || CASE == 5
r = load([M_.dname '/identification/' M_.fname '_identif.mat']);
names = {'rho', 'a', 'b'};
fprintf('CHECK   single parameters not identified, by the moments: %s; by the spectrum: %s\n', ...
        strjoin(names(r.ide_moments_point.problpars{1}), ' '), strjoin(names(r.ide_spectrum_point.problpars{1}), ' '));
@#endif
end;
