// A Monte Carlo experiment on the standard errors and the J statistic of SMM. The data are simulated at the true parameters, in 300 samples
// of 1000 periods; each sample is estimated with its own simulated series (another seed) and with simulation_multiple = MULTIPLE (1 by default). -DGMM: the same with GMM.
// The J statistic should have mean 1 (its degrees of freedom) and exceed the 5% critical value in 5% of the samples.
@#ifndef MULTIPLE
@#define MULTIPLE = 1
@#endif
@#ifdef GMM
@#define METHOD = "GMM"
@#else
@#define METHOD = "SMM"
@#endif
var y x;
varobs y;
varexo e;
parameters rho;
rho = 0.5;
model(linear);
y = rho*y(-1) + e;
x = 0.3*y;
end;
shocks;
var e; stderr 1;
end;
verbatim;
rng(1); T = 1000; R = 300;
end;
estimated_params;
rho, 0.5, -0.9, 0.9;
stderr e, 1, 0.1, 3;
end;
matched_moments;
y*y;
y*y(-1);
y*y(-2);
end;
verbatim;
J = NaN(R, 1); estimate = NaN(R, 2); se = NaN(R, 2);
for r = 1:R
    z = filter(1, [1 -0.5], randn(T+100, 1));      % the data: another sample of the model at the true parameters
    writetable(table(z(101:end), 'VariableNames', {'y'}), 'mc_data.csv');
    % what the preprocessor writes for method_of_moments(mom_method=@{METHOD}, datafile='mc_data.csv', order=1, mode_compute=4, silent_optimizer, nograph,
    %   bartlett_kernel_lag=5, weighting_matrix=['DIAGONAL','OPTIMAL'], simulation_multiple=@{MULTIPLE}, burnin=100, seed=r), with another seed for each sample
    o = struct('datafile', 'mc_data.csv', 'order', 1, 'mode_compute', 4, 'silent_optimizer', true, 'nograph', true);
    o.mom = struct('mom_method', '@{METHOD}', 'bartlett_kernel_lag', 5, 'weighting_matrix', {{'DIAGONAL'; 'OPTIMAL'}});
@#if METHOD == "SMM"
    o.mom.simulation_multiple = @{MULTIPLE}; o.mom.burnin = 100; o.mom.seed = r;
@#endif
    result = mom.run(bayestopt_, options_, oo_, estim_params_, M_, o);
    m = result.mom.(lower('@{METHOD}_mode')); q = result.mom.(lower('@{METHOD}_std_at_mode'));
    estimate(r, :) = [m.parameters.rho, m.shocks_std.e];
    se(r, :) = [q.parameters.rho, q.shocks_std.e];
    J(r) = result.mom.J_test.j_stat;
end
@#if METHOD == "SMM"
fprintf('CHECK SMM, simulation_multiple = @{MULTIPLE}, sqrt(1 + 1/simulation_multiple) = %.3f, %d samples of %d periods\n', sqrt(1 + 1/@{MULTIPLE}), R, T);
@#else
fprintf('CHECK GMM, %d samples of %d periods\n', R, T);
@#endif
fprintf('CHECK   rho:      standard deviation of the estimates %.4f, mean of the standard errors reported %.4f, ratio %.3f\n', std(estimate(:,1)), mean(se(:,1)), std(estimate(:,1))/mean(se(:,1)));
fprintf('CHECK   stderr e: standard deviation of the estimates %.4f, mean of the standard errors reported %.4f, ratio %.3f\n', std(estimate(:,2)), mean(se(:,2)), std(estimate(:,2))/mean(se(:,2)));
fprintf('CHECK   J statistic: mean %.3f (degrees of freedom: 1), above the 5%% critical value in %.1f%% of the samples\n', mean(J), 100*mean(J > 3.8415));
end;
