addpath(pwd);
fprintf('=== semantics\n'); exp_semantics(); exp_semantics_sparse();
fprintf('=== mex\n'); try, exp_mex; catch ME, disp(getReport(ME)); end
fprintf('=== newton\n'); try, exp_newton; catch ME, disp(getReport(ME)); end
fprintf('=== fs\n'); try, exp_fs; catch ME, disp(getReport(ME)); end
