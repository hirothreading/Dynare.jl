// Options of identification: CASE=1 the default of tol_rank; CASE=2 no_identification_moments; CASE=3 no_identification_moments with
// no_identification_strength; CASE=4, 5 the option periods where the analytic Hessian is available (50 and 300).
@#ifndef CASE
@#define CASE = 1
@#endif
var y c;
varobs y c;
varexo e u;
parameters rho a;
rho = 0.8; a = 0.3;
model(linear);
y = rho*y(-1) + e;
c = a*c(-1) + u;
end;
shocks;
var e; stderr 1;
var u; stderr 1;
end;
steady;
estimated_params;
rho, 0.8, beta_pdf, 0.8, 0.05;
a, 0.3, beta_pdf, 0.3, 0.1;
end;
@#if CASE == 1
identification(nograph);
@#elseif CASE == 2
identification(nograph, no_identification_moments);
@#elseif CASE == 3
identification(nograph, no_identification_moments, no_identification_strength);
@#elseif CASE == 4
identification(nograph, periods=50);
@#else
identification(nograph, periods=300);
@#endif
verbatim;
r = load([M_.dname '/identification/' M_.fname '_identif.mat']);
fprintf('CHECK CASE @{CASE}: the check by the moments was computed: %d\n', isfield(r.ide_moments_point, 'rank'));
if isfield(r.ide_hess_point, 'AHess')
    fprintf('CHECK   from the analytic Hessian: %d; information on rho %.2f, on a %.2f\n', r.ide_hess_point.flag_score, diag(r.ide_hess_point.AHess));
end
end;
