% MATLAB Dynare 7.2 reference fixtures for two paths of the switch to the steady-state Kalman filter
% (options_.riccati_tol) that make_fixtures_riccati.m doesn't reach (README.md, section "Steady-state filter:
% lik_init = 2 and a badly scaled forecast error variance"):
%   1. lik_init = 2 (Harvey_scale_factor * I as the initial variance, dsge_likelihood.m) with the switch, for the
%      multivariate (kalman_algo 0) and univariate (2) filters on fs2000 (also the full filter, riccati_tol = -1,
%      suffix _rf) and SW2007;
%   2. fs_lf_scaled.mod: fs2000 with gy_obs scaled by 1e7, so that rcond(F) < 1e-10 (kalman_filter.m then inverts F
%      rescaled by its diagonal) while F rescaled is well conditioned; the multivariate (kalman_algo 0) and univariate
%      (2) filters with the full filter (_rf) and the switch (1e-6, 1e-4), at the five fs2000 points.
% Same code, formats and two-pass probe as make_fixtures_riccati.m (whose fixtures are not touched); written to
% fixtures_riccati2_values.csv and fixtures_riccati2_info.csv. Run through run_matlab.sh
% (run_matlab.sh make_fixtures_riccati2). Uses MATLAB Dynare 7.2 routines only; no expected value is typed in here.
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ oo_ options_ estim_params_ bayestopt_
global RICCATI_SWITCH

% the input of fs_lf_scaled.mod: fs2000_data.csv with gy_obs multiplied by 1e7
d = readtable('fs2000_data.csv');
d.gy_obs = 1e7 * d.gy_obs;
writetable(d, fullfile(outdir, 'fs2000_data_scaled.csv')); writetable(d, 'fs2000_data_scaled.csv');

% the probe: wrappers of the steady-state filters and renamed copies of the installed files
dynare_ref = fileparts(which('dynare'));
probe = fullfile(pwd, 'riccati_probe');
if ~exist(probe, 'dir'), mkdir(probe); end
make_probe(probe, dynare_ref, 'kalman_filter_ss', 'm');
make_probe(probe, dynare_ref, 'univariate_kalman_filter_ss', 'u');

% option variants: name, kalman_algo, lik_init, use_univariate_filters_if_singularity_is_detected, presample
B = {'ka0', 0, 1, 1, 0; 'ka2', 2, 1, 1, 0; 'li2_ka0', 0, 2, 1, 0; 'li2_ka2', 2, 2, 1, 0};
sel = @(names) B(ismember(B(:, 1), names), :);
LI2 = sel({'li2_ka0', 'li2_ka2'});
SC = sel({'ka0', 'ka2'});
% riccati_tol values and the suffix of the variant names (SW2007 switches only with 1e-3 or 1e-2 at lik_init = 1)
RT = {1e-6, 'r6'; 1e-4, 'r4'};
RTSW = [RT; {1e-3, 'r3'; 1e-2, 'r2'}];
RTF = [{-1, 'rf'}; RT];
% run, variants, kind of points, riccati_tol values, points kept ({}: all)
runs = {'fs_lf', LI2, 'fs', RTF, {}; 'sw_lf', LI2, 'sw', RTSW, {}; 'fs_lf_scaled', SC, 'fs', RTF, {}};
if ~isempty(getenv('ONLY')), runs = runs(ismember(runs(:, 1), strsplit(getenv('ONLY'), ',')), :); end
fv = fopen(fullfile(outdir, 'fixtures_riccati2_values.csv'), 'w');
fi = fopen(fullfile(outdir, 'fixtures_riccati2_info.csv'), 'w');
fx('header', fv, 'Log likelihood with the steady-state Kalman filter (riccati_tol): lik_init = 2 and a badly scaled F; ragged rows without header: run,object,name,values.', 'make_fixtures_riccati2.m');
fx('header', fi, 'Information on the likelihood_filters riccati_tol fixtures (lik_init = 2, badly scaled F): run,kind,name,value.', 'make_fixtures_riccati2.m');
fprintf(fi, 'run,kind,name,value\n');
for r = 1:size(runs, 1)
    name = runs{r, 1}; variants = runs{r, 2}; kind = runs{r, 3}; RT = runs{r, 4}; keep = runs{r, 5};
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
    if ~isempty(keep), points = points(ismember(points(:, 1), keep), :); end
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
fprintf('make_fixtures_riccati2: done\n');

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
fprintf(fid, '%% probe of make_fixtures_riccati2.m: records the first period of the steady-state filter\n');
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
