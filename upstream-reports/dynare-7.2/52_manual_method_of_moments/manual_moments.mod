// The fields of oo_.mom and M_ that the manual describes. IRF=1: impulse response matching; IRF=0: GMM.
@#ifndef IRF
@#define IRF = 0
@#endif
var y c z;
varobs y c z;
varexo e u;
parameters rho a;
rho = 0.8; a = 0.5;
model(linear);
y = rho*y(-1) + e;
c = a*y + 0.3*c(-1) + u;
z = c + y;
end;
shocks;
var e; stderr 1;
var u; stderr 2;
end;
verbatim;
t = (1:60)';
y = sin(t) + 0.3*cos(2.1*t); c = cos(1.7*t) + 0.5*sin(t);
writetable(table(y, c, y+c, 'VariableNames', {'y', 'c', 'z'}), 'data2.csv');
end;
estimated_params;
rho, 0.8, 0, 0.99;
end;
@#if IRF
matched_irfs;
var c; varexo e; periods 1:5; values 0.5;
var y; varexo e; periods 1:5; values 0.9;
end;
matched_irfs_weights;
c(1), e, y(2), e, 0.1;
end;
method_of_moments(mom_method=irf_matching, mode_compute=0, cova_compute=0, nograph);
verbatim;
fprintf('CHECK irf_model_varobs: %s, with 3 observed variables, 2 shocks and a largest horizon of 5\n', mat2str(size(oo_.mom.irf_model_varobs)));
fprintf('CHECK M_.matched_irfs_weights for "c(1), e, y(2), e, 0.1":');
for k = 1:numel(M_.matched_irfs_weights), x = M_.matched_irfs_weights{k}; if isnumeric(x), x = num2str(x); end, fprintf(' {%s}', x); end
fprintf('\n');
end;
@#else
matched_moments;
y*y; c*c; y*c(-1);
end;
method_of_moments(mom_method=GMM, datafile='data2.csv', mode_compute=4, silent_optimizer, verbose, nograph, analytic_standard_errors);
verbatim;
fprintf('CHECK size of oo_.mom.model_moments_params_derivs with analytic_standard_errors: %s\n', mat2str(size(oo_.mom.model_moments_params_derivs)));
fprintf('CHECK fields of oo_.mom.verbose: %s\n', strjoin(fieldnames(oo_.mom.verbose)', ', '));
end;
@#endif
