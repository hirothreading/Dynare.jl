% newton_solve.m (solve_algo 6, Dynare 7.2) on example3ss from its initval: iterates and residuals.
global M_ oo_ options_
dynare e3pre noclearall nograph
ys0 = oo_.steady_state; exo = [oo_.exo_steady_state; oo_.exo_det_steady_state];
f = @(x) e3wrap(x, exo, M_);
[x, errorflag, errorcode] = newton_solve(f, ys0, true, options_.gstep, options_.solve_tolf, options_.solve_tolx, options_.steady.maxit, 6, options_.steady.incomplete_lu);
fprintf('newton_solve: errorflag %d, errorcode %d, isreal(x) %d, sum(imag(x).^2) %g\n', errorflag, errorcode, isreal(x), sum(imag(x).^2));
fprintf('x = %s\n', mat2str(x.', 6));
for algo = [6 7 8]
    options_.solve_algo = algo;
    [ys, params, info] = evaluate_steady_state(ys0, exo, M_, options_, true);
    fprintf('evaluate_steady_state solve_algo %d: info %s, isreal(ys) %d, ys = %s\n', algo, mat2str(info), isreal(ys), mat2str(ys.', 17));
end
