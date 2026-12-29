// mode_check with the penalized estimator of the method of moments: the second curve should be the objective without the penalty.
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
verbatim;
t = (1:60)';
writetable(table(sin(t) + 0.3*cos(2.1*t), cos(1.7*t) + 0.5*sin(t), 'VariableNames', {'y', 'c'}), 'data2.csv');
end;
estimated_params;
rho, 0.5, beta_pdf, 0.6, 0.1;
stderr u, 0.8, gamma_pdf, 1, 0.2;
end;
matched_moments;
y*y; c*c; y*c(-1); y*c;
end;
method_of_moments(mom_method=GMM, datafile='data2.csv', penalized_estimator, mode_compute=0, mode_check, mode_check_number_of_points=4, nodisplay);
verbatim;
r = load([M_.dname '/graphs/' M_.fname '_check_plot_data.mat']);
v = r.mcheck.cross.rho;                            % value of rho, objective, second curve
penalty = ((v(:,1) - 0.6)/0.1).^2 - ((0.5 - 0.6)/0.1)^2;  % of rho, less its value at the estimate
for i = 1:size(v, 1)
    fprintf('CHECK rho = %.4f: objective %9.4f, second curve %9.4f, objective without the penalty of rho %9.4f\n', v(i, :), v(i,2) - penalty(i));
end
end;
