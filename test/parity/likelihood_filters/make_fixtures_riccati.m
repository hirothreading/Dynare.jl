% MATLAB Dynare 7.2 reference fixtures for the switch of the Kalman filters of the likelihood to the steady-state
% filter (options_.riccati_tol; README.md, section "Steady-state filter"): the log likelihood, its per-period
% (per-observation with the univariate filters) contributions and the first period of the steady-state filter at
% fixed parameter points, with riccati_tol = 1e-6 (MATLAB's default) and 1e-4 (SW2007: also 1e-3 and 1e-2), for the filters that switch
% (kalman_filter.m, missing_observations_kalman_filter.m, univariate_kalman_filter.m, also after the diffuse filters
% and after the rerun of the univariate filter). Run through run_matlab.sh (run_matlab.sh make_fixtures_riccati).
% Uses MATLAB Dynare 7.2 routines only (dsge_likelihood, as the objective of dynare_estimation_1.m); no expected value
% is typed in here. The fixtures of make_fixtures.m (riccati_tol = -1) are not touched.
%
% Two passes per evaluation:
%   1. dsge_likelihood as installed: the log likelihood and DLIK written to the fixtures;
%   2. the same call with kalman_filter_ss.m and univariate_kalman_filter_ss.m shadowed by wrappers (folder
%      riccati_probe, created here and on the path for this pass only) that record their argument `start` (the first
%      period of the steady-state filter) and call unchanged copies of the installed files (renamed *_orig); the pass
%      must give the same fval and DLIK bit for bit (asserted).
%
% Output (OUT_DIR):
%   fs2000_data_missing_early.csv   input: fs2000_data.csv with NaN in the first 20 rows only (below)
%   fixtures_riccati_values.csv   ragged rows, no header: run,object,name,v1,... (%.17g)
%                         point,<point>              the parameter vector (MATLAB's order, names in info)
%                         loglik,<variant>/<point>   log likelihood (-fval - log prior), info(1) == 0 only
%                         dlik,<variant>/<point>     DLIK(2:end) of dsge_likelihood (as make_fixtures.m)
%   fixtures_riccati_info.csv     run,kind,name,value: parameter names, info(1) and info(4) of each evaluation,
%                         errors, sizes, and `switch`: the steady-state filters called in pass 2, as
%                         `<m|u><start>` separated by spaces (m: kalman_filter_ss.m, u: univariate_kalman_filter_ss.m),
%                         or `none`
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ oo_ options_ estim_params_ bayestopt_
global RICCATI_SWITCH

% the inputs of make_fixtures.m with missing observations (the same code; written here only, not to OUT_DIR)
d = readtable('fs2000_data.csv');
d.gy_obs([1 10 100]) = NaN;
d.gp_obs([50 51 100]) = NaN;
writetable(d, 'fs2000_data_missing.csv');
d = readtable('data.csv');
d.infl([2 3 60]) = NaN;
d.y([40 60]) = NaN;
writetable(d, 'tr_data_missing.csv');
% missing observations in the first 20 periods only: no_more_missing_observations = 21, so that the switch period
% can move with riccati_tol
d = readtable('fs2000_data.csv');
d.gy_obs([2 9]) = NaN;
d.gp_obs([5 20]) = NaN;
writetable(d, fullfile(outdir, 'fs2000_data_missing_early.csv')); writetable(d, 'fs2000_data_missing_early.csv');

% the probe: wrappers of the steady-state filters and renamed copies of the installed files
dynare_ref = fileparts(which('dynare'));
probe = fullfile(pwd, 'riccati_probe');
if ~exist(probe, 'dir'), mkdir(probe); end
make_probe(probe, dynare_ref, 'kalman_filter_ss', 'm');
make_probe(probe, dynare_ref, 'univariate_kalman_filter_ss', 'u');

% option variants: name, kalman_algo, lik_init, use_univariate_filters_if_singularity_is_detected, presample
B = {'ka0', 0, 1, 1, 0; 'ka0_nouni', 0, 1, 0, 0; 'ka2', 2, 1, 1, 0; 'ka2_pre4', 2, 1, 1, 4; ...
     'li3_ka0', 0, 3, 1, 0; 'li3_ka3', 3, 3, 1, 0; 'li3_ka4', 4, 3, 1, 0; 'li3_ka3_pre1', 3, 3, 1, 1; ...
     'li3_ka4_pre3', 4, 3, 1, 3};
sel = @(names) B(ismember(B(:, 1), names), :);
FS = sel({'ka0', 'ka0_nouni', 'ka2', 'ka2_pre4', 'li3_ka3', 'li3_ka4'});
FSME = sel({'ka0', 'ka2', 'li3_ka3', 'li3_ka4'});
SW = sel({'ka0', 'ka2', 'li3_ka0', 'li3_ka4'});
TR = sel({'li3_ka0', 'li3_ka3', 'li3_ka4', 'li3_ka3_pre1', 'li3_ka4_pre3'});
% riccati_tol values and the suffix of the variant names (SW2007 doesn't switch within its 230 periods with 1e-6
% or 1e-4: also 1e-3 and 1e-2 there)
RT = {1e-6, 'r6'; 1e-4, 'r4'};
RTSW = [RT; {1e-3, 'r3'; 1e-2, 'r2'}];
runs = {'fs_lf', FS, 'fs', RT; 'fs_lf_me', FSME, 'fs', RT; 'fs_lf_mecorr', FSME, 'fs', RT; 'fs_lf_missing', FSME, 'fs', RT; ...
        'fs_lf_missing_early', FS, 'fs', RT; 'sw_lf', SW, 'sw', RTSW; ...
        'tr_lf', TR, 'tr', RT; 'tr_lf_2obs', TR, 'tr', RT; 'tr_lf_2obs_me', TR, 'tr', RT; 'tr_lf_2obs_mecorr', TR, 'tr', RT; ...
        'tr_lf_missing', TR, 'tr', RT};
if ~isempty(getenv('ONLY')), runs = runs(ismember(runs(:, 1), strsplit(getenv('ONLY'), ',')), :); end
fv = fopen(fullfile(outdir, 'fixtures_riccati_values.csv'), 'w');
fi = fopen(fullfile(outdir, 'fixtures_riccati_info.csv'), 'w');
fx('header', fv, 'Log likelihood with the steady-state Kalman filter (riccati_tol), ragged rows without header: run,object,name,values.', 'make_fixtures_riccati.m');
fx('header', fi, 'Information on the likelihood_filters riccati_tol fixtures: run,kind,name,value.', 'make_fixtures_riccati.m');
fprintf(fi, 'run,kind,name,value\n');
for r = 1:size(runs, 1)
    name = runs{r, 1}; variants = runs{r, 2}; kind = runs{r, 3}; RT = runs{r, 4};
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
    % points (as make_fixtures.m)
    points = {'prior_mean', bayestopt_.p1};
    switch kind
        case {'fs', 'sw'}
            if strcmp(kind, 'fs'), mf = 'fs2000_rho005_mode.mat'; else, mf = 'usmodel_mode.mat'; end
            m = load(mf);
            if isfield(m, 'parameter_names')
                x = NaN(numel(pnames), 1);
                for i = 1:numel(pnames), x(i) = m.xparam1(strcmp(cellstr(m.parameter_names), pnames{i})); end
            else
                x = m.xparam1(:);
            end
            assert(numel(x) == numel(pnames) && ~any(isnan(x)), 'mode file %s does not match', mf);
            points = [{'mode', x}; points];
            if strcmp(kind, 'fs')
                ig = find(strcmp(pnames, 'gam'));
                grid = read_row('fixtures_values_eo2.csv', 'fs_mc', 'mode_check.grid', ig);
                for k = 19:21
                    y = x; y(ig) = grid(k);
                    points = [points; {sprintf('mode_gam%d', k), y}]; %#ok<AGROW>
                end
            end
        case 'tr'
            sd = bayestopt_.p2; sd(~isfinite(sd)) = bayestopt_.p1(~isfinite(sd));
            points = [points; {'shifted', bayestopt_.p1 + 0.3 * sd .* (-1) .^ (1:numel(pnames))'}];
    end
    for p = 1:size(points, 1), fx('row', fv, sprintf('%s,point,%s', name, points{p, 1}), points{p, 2}); end
    opts0 = options_;
    for v = 1:size(variants, 1)
        for k = 1:size(RT, 1)
            vname = sprintf('%s_%s', variants{v, 1}, RT{k, 2});
            o = opts0;
            o.riccati_tol = RT{k, 1};
            o.kalman_algo = variants{v, 2};
            o.lik_init = variants{v, 3};
            o.use_univariate_filters_if_singularity_is_detected = variants{v, 4};
            o.presample = variants{v, 5};
            for p = 1:size(points, 1)
                tag = sprintf('%s/%s', vname, points{p, 1});
                % pass 1: the installed files
                try
                    [fval, info, lprior, dlik] = eval_lik(points{p, 2}, M_, estim_params_, oo_, o, bayestopt_);
                catch ME
                    fprintf(fi, '%s,error,%s,%s\n', name, tag, strrep(strrep(ME.message, newline, ' '), ',', ';'));
                    continue
                end
                % pass 2: the probe
                RICCATI_SWITCH = {};
                addpath(probe, '-begin');
                assert(startsWith(which('kalman_filter_ss'), probe) && startsWith(which('univariate_kalman_filter_ss'), probe), ...
                       'the probe does not shadow the steady-state filters');
                try
                    [fval2, info2, ~, dlik2] = eval_lik(points{p, 2}, M_, estim_params_, oo_, o, bayestopt_);
                catch ME
                    rmpath(probe);
                    rethrow(ME);
                end
                rmpath(probe);
                assert(isequaln(fval2, fval) && isequaln(info2, info) && isequaln(dlik2, dlik), ...
                       'the probe changed the result of %s %s', name, tag);
                if isempty(RICCATI_SWITCH), sw = 'none'; else, sw = strjoin(RICCATI_SWITCH, ' '); end
                info4 = 0; if numel(info) >= 4, info4 = info(4); end
                fprintf(fi, '%s,info,%s,%d %.17g\n', name, tag, info(1), info4);
                fprintf(fi, '%s,switch,%s,%s\n', name, tag, sw);
                if info(1) == 0
                    fx('row', fv, sprintf('%s,loglik,%s', name, tag), -fval - lprior);
                    fx('row', fv, sprintf('%s,dlik,%s', name, tag), dlik(2:end));
                    fprintf(fi, '%s,size,%s,%d\n', name, tag, numel(dlik) - 1);
                end
            end
        end
    end
end
fclose(fv); fclose(fi);
fprintf('make_fixtures_riccati: done\n');

function make_probe(probe, dynare_ref, fname, letter)
% a copy of the installed <fname>.m renamed <fname>_orig, and a wrapper <fname>.m that records its second argument
% (start) in the global RICCATI_SWITCH and calls the copy
src = fileread(fullfile(dynare_ref, 'kalman', 'likelihood', [fname '.m']));
decl = regexp(src, ['function[^\n]*=\s*' fname '\('], 'match', 'once');
assert(~isempty(decl), 'no declaration of %s found', fname);
fid = fopen(fullfile(probe, [fname '_orig.m']), 'w');
fwrite(fid, strrep(src, decl, strrep(decl, [fname '('], [fname '_orig('])));
fclose(fid);
fid = fopen(fullfile(probe, [fname '.m']), 'w');
fprintf(fid, 'function varargout = %s(varargin)\n', fname);
fprintf(fid, '%% probe of make_fixtures_riccati.m: records the first period of the steady-state filter\n');
fprintf(fid, 'global RICCATI_SWITCH\n');
fprintf(fid, 'RICCATI_SWITCH{end+1} = sprintf(''%s%%d'', varargin{2});\n', letter);
fprintf(fid, '[varargout{1:nargout}] = %s_orig(varargin{:});\n', fname);
fprintf(fid, 'end\n');
fclose(fid);
end

function [fval, info, lprior, dlik] = eval_lik(x, M_, estim_params_, oo_, options_, bayestopt_)
% dsge_likelihood at x as the objective of dynare_estimation_1.m (as make_fixtures.m)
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
