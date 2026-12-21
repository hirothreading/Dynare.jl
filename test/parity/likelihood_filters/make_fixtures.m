% MATLAB Dynare 7.2 reference fixtures for the Kalman filters of the likelihood (README.md): the log likelihood and its
% per-period (per-observation with the univariate filters) contributions at fixed parameter points, for kalman_algo 0 to
% 4, lik_init 1 and 3 (diffuse filter), use_univariate_filters_if_singularity_is_detected, measurement errors and missing
% observations. Run through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only (dsge_likelihood, as the objective of
% dynare_estimation_1.m: eval_point.m of ../sw2007); no expected value is typed in here.
%
% Every evaluation uses options_.riccati_tol = -1 (the full Kalman filter in every period: Dynare.jl has no steady-state
% filter).
%
% Output (OUT_DIR):
%   fs2000_data_missing.csv, tr_data_missing.csv   inputs: the data files with NaN at fixed positions (below)
%   fixtures_values.csv   ragged rows, no header: run,object,name,v1,... (%.17g)
%                         point,<point>        the parameter vector (MATLAB's order, names in info)
%                         loglik,<variant>/<point>   log likelihood (-fval - log prior), info(1) == 0 only
%                         dlik,<variant>/<point>     the per-period contributions DLIK(2:end) of dsge_likelihood
%                                                    (minus the log density of each period; with the univariate
%                                                    filters one value per period and observed variable, period
%                                                    fastest: MATLAB's lik(:))
%   fixtures_info.csv     run,kind,name,value: parameter names, info(1) and info(4) of each evaluation, errors
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ oo_ options_ estim_params_ bayestopt_

% inputs with missing observations: NaN at fixed positions of the original data files
d = readtable('fs2000_data.csv');
d.gy_obs([1 10 100]) = NaN;
d.gp_obs([50 51 100]) = NaN;
writetable(d, fullfile(outdir, 'fs2000_data_missing.csv')); writetable(d, 'fs2000_data_missing.csv');
d = readtable('data.csv');
d.infl([2 3 60]) = NaN;     % rows 2 and 3: the first periods of the sample (first_obs = 2), in the diffuse filter
d.y([40 60]) = NaN;
writetable(d, fullfile(outdir, 'tr_data_missing.csv')); writetable(d, 'tr_data_missing.csv');

% option variants: name, kalman_algo, lik_init, use_univariate_filters_if_singularity_is_detected, presample
V1 = {'ka0', 0, 1, 1, 0; 'ka0_nouni', 0, 1, 0, 0; 'ka1', 1, 1, 1, 0; 'ka2', 2, 1, 1, 0; 'ka3', 3, 1, 1, 0; ...
      'ka4', 4, 1, 1, 0; 'ka2_pre4', 2, 1, 1, 4; 'li3_ka0', 0, 3, 1, 0; 'li3_ka3', 3, 3, 1, 0; 'li3_ka4', 4, 3, 1, 0; ...
      'li3_ka1', 1, 3, 1, 0};
V3 = {'li3_ka0', 0, 3, 1, 0; 'li3_ka0_nouni', 0, 3, 0, 0; 'li3_ka3', 3, 3, 1, 0; 'li3_ka4', 4, 3, 1, 0; ...
      'li3_ka3_pre1', 3, 3, 1, 1; 'li3_ka4_pre3', 4, 3, 1, 3; 'li3_ka1', 1, 3, 1, 0; 'li3_ka2', 2, 3, 1, 0};
% run, variants, points ('fs': mode file, gam grid points of estimation_options2's fs_mc, prior mean; 'sw': mode file,
% prior mean; 'tr': prior mean and a shifted point)
runs = {'fs_lf', V1, 'fs'; 'fs_lf_me', V1, 'fs'; 'fs_lf_mecorr', V1, 'fs'; 'fs_lf_missing', V1, 'fs'; ...
        'sw_lf', V1([1 2 4 8 10], :), 'sw'; ...
        'tr_lf', V3, 'tr'; 'tr_lf_2obs', V3, 'tr'; 'tr_lf_2obs_me', V3, 'tr'; 'tr_lf_2obs_mecorr', V3, 'tr'; ...
        'tr_lf_missing', V3, 'tr'};
if ~isempty(getenv('ONLY')), runs = runs(ismember(runs(:, 1), strsplit(getenv('ONLY'), ',')), :); end
fv = fopen(fullfile(outdir, 'fixtures_values.csv'), 'w');
fi = fopen(fullfile(outdir, 'fixtures_info.csv'), 'w');
fx('header', fv, 'Log likelihood of the Kalman filters, ragged rows without header: run,object,name,values.', 'make_fixtures.m');
fx('header', fi, 'Information on the likelihood_filters fixtures: run,kind,name,value.', 'make_fixtures.m');
fprintf(fi, 'run,kind,name,value\n');
for r = 1:size(runs, 1)
    name = runs{r, 1}; variants = runs{r, 2}; kind = runs{r, 3};
    fx('clear');
    global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
    try
        dynare(name, 'noclearall', 'nograph');
    catch ME
        fprintf(fi, '%s,error,dynare,%s\n', name, strrep(strrep(ME.message, newline, ' '), ',', ';'));
        continue
    end
    pnames = bayestopt_.name;
    for i = 1:numel(pnames), fprintf(fi, '%s,parameter,%d,%s\n', name, i, pnames{i}); end
    fprintf(fi, '%s,option,first_obs,%d\n%s,option,nobs,%d\n', name, options_.first_obs, name, options_.nobs);
    % points
    points = {'prior_mean', bayestopt_.p1};
    switch kind
        case {'fs', 'sw'}
            if strcmp(kind, 'fs'), mf = 'fs2000_rho005_mode.mat'; else, mf = 'usmodel_mode.mat'; end
            m = load(mf);
            if isfield(m, 'parameter_names')
                x = NaN(numel(pnames), 1);
                for i = 1:numel(pnames), x(i) = m.xparam1(strcmp(cellstr(m.parameter_names), pnames{i})); end
            else
                x = m.xparam1(:);   % no names in the file: the order of estimated_params (check_mode_file.m)
            end
            assert(numel(x) == numel(pnames) && ~any(isnan(x)), 'mode file %s does not match', mf);
            points = [{'mode', x}; points];
            if strcmp(kind, 'fs')
                % gam = 8, 9, 10: the grid points 19 to 21 of mode_check in estimation_options2 (fs_mc)
                ig = find(strcmp(pnames, 'gam'));
                grid = read_row('fixtures_values_eo2.csv', 'fs_mc', 'mode_check.grid', ig);
                for k = 19:21
                    y = x; y(ig) = grid(k);
                    points = [points; {sprintf('mode_gam%d', k), y}]; %#ok<AGROW>
                end
            end
        case 'tr'
            sd = bayestopt_.p2; sd(~isfinite(sd)) = bayestopt_.p1(~isfinite(sd));   % inv_gamma with an infinite std
            points = [points; {'shifted', bayestopt_.p1 + 0.3 * sd .* (-1) .^ (1:numel(pnames))'}];
    end
    for p = 1:size(points, 1), fx('row', fv, sprintf('%s,point,%s', name, points{p, 1}), points{p, 2}); end
    opts0 = options_;
    for v = 1:size(variants, 1)
        vname = variants{v, 1};
        o = opts0;
        o.riccati_tol = -1;
        o.kalman_algo = variants{v, 2};
        o.lik_init = variants{v, 3};
        o.use_univariate_filters_if_singularity_is_detected = variants{v, 4};
        o.presample = variants{v, 5};
        for p = 1:size(points, 1)
            tag = sprintf('%s/%s', vname, points{p, 1});
            try
                [fval, info, lprior, dlik] = eval_lik(points{p, 2}, M_, estim_params_, oo_, o, bayestopt_);
            catch ME
                fprintf(fi, '%s,error,%s,%s\n', name, tag, strrep(strrep(ME.message, newline, ' '), ',', ';'));
                continue
            end
            info4 = 0; if numel(info) >= 4, info4 = info(4); end
            fprintf(fi, '%s,info,%s,%d %.17g\n', name, tag, info(1), info4);
            if info(1) == 0
                fx('row', fv, sprintf('%s,loglik,%s', name, tag), -fval - lprior);
                fx('row', fv, sprintf('%s,dlik,%s', name, tag), dlik(2:end));
                fprintf(fi, '%s,size,%s,%d\n', name, tag, numel(dlik) - 1);
            end
        end
    end
end
fclose(fv); fclose(fi);
fprintf('make_fixtures: done\n');

function [fval, info, lprior, dlik] = eval_lik(x, M_, estim_params_, oo_, options_, bayestopt_)
% dsge_likelihood at x as the objective of dynare_estimation_1.m (as ../sw2007/eval_point.m), with its DLIK output:
% [-log prior; minus the log density of each period (of each observation with the univariate filters)].
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
[~, ~, ~, lb, ub] = set_prior(estim_params_, M_, options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
bounds.lb = max(bounds.lb, lb);
bounds.ub = min(bounds.ub, ub);
[fval, info, ~, dlik] = dsge_likelihood(x, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                                        oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
lprior = priordens(x, bayestopt_.pshape, bayestopt_.p6, bayestopt_.p7, bayestopt_.p3, bayestopt_.p4);
end

function v = read_row(file, run, object, i)
% the values of the row run,object,i of a ragged fixture file
v = [];
fid = fopen(file, 'r');
prefix = sprintf('%s,%s,%d,', run, object, i);
l = fgetl(fid);
while ischar(l)
    if startsWith(l, prefix)
        v = str2double(strsplit(l(numel(prefix)+1:end), ','));
        break
    end
    l = fgetl(fid);
end
fclose(fid);
assert(~isempty(v), 'row %s not found in %s', prefix, file);
end
