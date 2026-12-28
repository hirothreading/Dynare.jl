% Checks in MATLAB Dynare 7.2 (stock files) of faults of the routines ported in src/params_derivs.jl (README.md, "Faults of Dynare 7.2"). Run
% through run_matlab.sh check_faults. Writes checks.txt; no value is typed in.
stock = use_stock_dynare72();
fid = fopen(fullfile(getenv('OUT_DIR'), 'checks.txt'), 'w');
fx('header', fid, 'Faults of get_perturbation_params_derivs.m and sylvester3.m seen in MATLAB.', 'check_faults.m', stock);
global M_ oo_ options_

% 1. osr/objective.m passes estim_params_ = []: modes -1 and -2
[dr, o] = solve_case('fs2000');
i_params = [1; 2];
for m = [0 -1 -2]
    o.analytic_derivation_mode = m;
    try
        identification.get_perturbation_params_derivs(M_, o, [], dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state, i_params, [], [], 0);
        fprintf(fid, '1. estim_params_ = [] (as +osr/objective.m), mode %d: runs\n', m);
    catch ME
        fprintf(fid, '1. estim_params_ = [] (as +osr/objective.m), mode %d: %s (%s:%d)\n', m, ME.message, ME.stack(1).name, ME.stack(1).line);
    end
end

% 2. a unit root with an empty qz_criterium: select_qz_criterium_value.m makes it 1-1e-6 inside the routine (lik_init = 1)
[dr, o] = solve_case('unit_root');
for qz = {[], 1+1e-6}
    o.qz_criterium = qz{1};
    o.analytic_derivation_mode = 0;
    D = identification.get_perturbation_params_derivs(M_, o, [], dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state, (1:4)', [], [], 0);
    fprintf(fid, '2. unit root, qz_criterium = [%s], mode 0: %d of %d elements of dYss are NaN\n', num2str(qz{1}, 10), sum(isnan(D.dYss(:))), numel(D.dYss));
end

% 3. sylvester3 with a 2 x 2 block of the Schur form of c at column n (more columns than rows; not at order 1): residual of a*x+b*x*c-d
rng(1);
a = eye(3) + 0.1*randn(3); b = 0.3*randn(3);
c = [0.5 0.1 0.2 0.3 0.1; 0 0.4 0.1 0.2 0.2; 0 0 0.3 0.6 0.1; 0 0 -0.6 0.3 0.2; 0 0 0 0 0.2];
d = randn(3, 5);
[~, t] = schur(c);
x = sylvester3(a, b, c, d);
fprintf(fid, '3. sylvester3, 2 x 2 block at columns %s, n = 3: largest residual %.3g\n', mat2str(find(diag(t, -1))'), max(max(abs(a*x + b*x*c - d))));
c = c([1 3 4 2 5], [1 3 4 2 5]);
[~, t] = schur(c);
x = sylvester3(a, b, c, d);
fprintf(fid, '3. sylvester3, 2 x 2 block at columns %s, n = 3: largest residual %.3g\n', mat2str(find(diag(t, -1))'), max(max(abs(a*x + b*x*c - d))));
fclose(fid);
fprintf('check_faults: done\n');

function [dr, o] = solve_case(model)
    global M_ oo_ options_
    fid = fopen([model '_check.mod'], 'w');
    fwrite(fid, [fileread([model '.mod']) newline 'stoch_simul(order=1, irf=0, noprint, nomoments, nograph);' newline ...
                 'verbatim;' newline 'if false' newline 'end;' newline 'identification;' newline 'verbatim;' newline 'end' newline 'x_ = 1;' newline 'end;' newline]);
    fclose(fid);
    fx('clear');
    dynare([model '_check'], 'noclearall', 'nolog', 'nograph');
    o = options_;
    o.order = 1;
    dr = oo_.dr;
    o.qz_criterium = 1+1e-6;
end
