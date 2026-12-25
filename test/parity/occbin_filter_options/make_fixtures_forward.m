% Fixtures of test/parity/occbin_filter_options (README.md, "A forward-looking unit root"): the model unit_forward.inc, whose unit root
% is that of a forward-looking variable, with lik_init = 1. Run it through run_matlab_forward.sh. Stock MATLAB Dynare 7.2
% (../_common/use_stock_dynare72.m); no expected value is typed in here.
% Output (OUT_DIR), ragged rows without header:
%   fixtures_forward.csv  case,object,values (%.17g): the runs of cases_forward.txt (Object:variable; steps and second variables as
%   Object<step>_<j>:variable) and, case 'objective', for each lik_init and rho: param, objective (info(1), info(2), info(4), fval) and dlik.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ options_ oo_ estim_params_ bayestopt_
fv = fopen(fullfile(outdir, 'fixtures_forward.csv'), 'w');
fx('header', fv, 'A forward-looking unit root with lik_init = 1 (README.md), ragged rows without header: case,object,values.', 'make_fixtures_forward.m', stock_status);

%% the smoothers
name = ''; lines = {};
text = [regexp(fileread('cases_forward.txt'), '\r?\n', 'split'), {'=== '}];
for l = text
    if ~startsWith(l{1}, '===')
        if ~startsWith(l{1}, '#') && ~isempty(strtrim(l{1})), lines{end+1} = l{1}; end %#ok<SAGROW>
        continue
    end
    if ~isempty(name), run_case(fv, name, lines); end
    name = strtrim(extractBefore([extractAfter(l{1}, '===') '|'], '|')); lines = {};
end

%% the objective
write_mod('f_objective', {'@#include "unit_forward.inc"'});
clear_globals();
global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
evalc('dynare(''f_objective'', ''noclearall'', ''nograph'')');
for lik_init = [1 2]
    o = options_;
    o.datafile = 'occopt_rw_full.csv'; o.nobs = 120; o.mode_compute = 0; o.plot_priors = 0; o.lik_init = lik_init;
    if isempty(oo_.steady_state), oo_.steady_state = zeros(M_.endo_nbr, 1); end
    if isempty(oo_.exo_steady_state), oo_.exo_steady_state = zeros(M_.exo_nbr, 1); end
    [dataset_, dataset_info, ~, ~, M, o, oo, ep, bt, bounds] = dynare_estimation_init({}, M_.fname, [], M_, o, oo_, estim_params_, bayestopt_);
    o = select_qz_criterium_value(o);
    for rho = [0.3 0.6 0.8 0.95]
        [fval, info, ~, dlik] = dsge_likelihood(rho, dataset_, dataset_info, o, M, ep, bt, bounds, oo.dr, oo.steady_state, oo.exo_steady_state, oo.exo_det_steady_state);
        info = [info(:); zeros(4 - numel(info), 1)];
        tag = sprintf('objective,lik%d/%g', lik_init, rho);
        fx('row', fv, [tag ':param'], rho);
        fx('row', fv, [tag ':objective'], [info(1), info(2), info(4), fval]);
        if info(1) == 0, fx('row', fv, [tag ':dlik'], dlik(2:end)); end
        fprintf('POINT %s: info %d, info(2) %.17g, fval %.17g\n', tag, info(1), info(2), fval);
    end
end
fclose(fv);
fprintf('make_fixtures_forward: done\n');

function run_case(fv, name, lines)
global M_ options_ oo_
write_mod(['f_' name], lines);
clear_globals();
global M_ options_ oo_ %#ok<REDEFGL>
evalc('dynare([''f_'' name], ''noclearall'', ''nograph'')');
fprintf('CASE %s: ok, lik_init %d, eigenvalues %s\n', name, options_.lik_init, mat2str(oo_.dr.eigval', 17));
for o = {'SmoothedVariables', 'UpdatedVariables', 'SmoothedShocks'}
    for f = fieldnames(oo_.(o{1}))', fx('row', fv, sprintf('%s,%s:%s', name, o{1}, f{1}), oo_.(o{1}).(f{1})); end
end
fx('row', fv, sprintf('%s,initial_state:all', name), oo_.Smoother.Init_State_Vector);
F = oo_.FilteredVariablesKStepAhead; steps = options_.filter_step_ahead; n = M_.endo_names;
for i = 1:numel(n)
    for k = 1:numel(steps), fx('row', fv, sprintf('%s,filtered%d:%s', name, steps(k), n{i}), F(k, i, :)); end
    for j = 1:numel(n)
        if options_.smoothed_state_uncertainty, fx('row', fv, sprintf('%s,variance_%d:%s', name, j, n{i}), oo_.Smoother.State_uncertainty(i, j, :)); end
        if options_.filter_covariance
            fx('row', fv, sprintf('%s,filter_variance_%d:%s', name, j, n{i}), oo_.Smoother.Variance(i, j, :));
            for k = 1:numel(steps), fx('row', fv, sprintf('%s,filter_variance%d_%d:%s', name, steps(k), j, n{i}), oo_.FilteredVariablesKStepAheadVariances(k, i, j, :)); end
        end
    end
end
end

function write_mod(name, lines)
fm = fopen([name '.mod'], 'w');
fprintf(fm, '%s\n', lines{:});
fclose(fm);
end

function clear_globals()
evalin('base', 'clear global M_ oo_ options_ estim_params_ bayestopt_ oo_recursive_ dataset_ dataset_info estimation_info');
clear functions; %#ok<CLFUNC>
end
