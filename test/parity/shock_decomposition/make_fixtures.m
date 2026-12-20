% MATLAB Dynare 7.2 reference fixtures for the historical shock decomposition commands (README.md): shock_decomposition,
% realtime_shock_decomposition, initial_condition_decomposition, squeeze_shock_decomposition (and the grouping step of
% plot_shock_decomposition) on Smets and Wouters (2007) and fs2000, after estimation with a mode file (mode_compute=0)
% or at the calibration. Run through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no expected value is typed in.
%
% Output (OUT_DIR):
%   fixtures_sd_values.csv   ragged rows, no header: run,object,variable,component,v1,...,vT   (T periods; values %.17g)
%   fixtures_sd_labels.csv   run,kind,index,name,value : orders of M_.endo_names and M_.exo_names, array sizes, options, groups
%   sd_checks.txt            per run: array sizes, max |smoothed - sum of the other columns|, times
% Thinning (size): the arrays are 40x9xT for SW2007; the values file holds the variables listed below (10 of 40 for SW2007, 8 of 15 for fs2000, 2 or 3 in the variants) for each run
%  plus, for every object, the sum over
% time of every (variable, component) of the full array ('.sum_over_time' objects: a fingerprint of all 40 variables).
addpath(pwd);
outdir = getenv('OUT_DIR');
global M_ oo_ options_ estim_params_ bayestopt_
t_total = tic;
SW10 = {'dy', 'dc', 'dinve', 'labobs', 'pinfobs', 'dw', 'robs', 'y', 'c', 'inve'};
FS = {'P', 'c', 'k', 'n', 'gy_obs', 'gp_obs', 'y', 'dA'};
runs = {
 % run name,            variables written
 'sw_sd_original',      SW10
 'sw_sd_default',       {'y', 'c'}
 'sw_sd_nobs60',        {'y', 'c'}
 'sw_sd_window',        {'y', 'c', 'inve'}
 'sw_sd_init_state',    {'y', 'c'}
 'sw_sd_calibration',   {'y', 'c'}
 'sw_sd_groups',        {'y', 'c'}
 'sw_sd_groups_default', {'y', 'c'}
 'sw_sd_squeeze',       {'y', 'c'}
 'sw_sd_squeeze_list',  {'y', 'pinf'}
 'sw_icd',              {'y', 'c'}
 'sw_rt',               {'y', 'c'}
 'sw_rt_presample',     {'y', 'c'}
 'sw_rt_fast',          {'y', 'c'}
 'sw_rt_noforecast',    {'y', 'c'}
 'fs_sd',               FS
 'fs_sd_list',          {'y', 'gy_obs'}
 'fs_sd_calibration',   {'y'}
 'fs_sd_prior_mean',    {'y'}
 'fs_sd_window',        {'y'}
 'fs_sd_init_state',    {'y'}
 'fs_sd_groups',        {'y'}
 'fs_sd_prefilter',     {'y'}
 'fs_sd_epilogue',      {'y', 'ly', 'lc'}
 'fs_icd',              {'y'}
 'fs_rt',               {'y'}
 'fs_rt_fast',          {'y'}
 'fs_squeeze',          {'y', 'gy_obs'}
};
if ~isempty(getenv('ONLY')), runs = runs(ismember(runs(:, 1), strsplit(getenv('ONLY'), ','))', :); end
fv = fopen(fullfile(outdir, 'fixtures_sd_values.csv'), 'w');
fl = fopen(fullfile(outdir, 'fixtures_sd_labels.csv'), 'w');
fc = fopen(fullfile(outdir, 'sd_checks.txt'), 'w');
fx('header', fv, 'Shock decomposition fixtures, ragged rows without header: run,object,variable,component,value for periods 1..T. See README.md for the objects, the layout and the thinning.', 'make_fixtures.m');
fx('header', fl, 'Labels of the shock decomposition fixtures: run,kind,index,name,value (kinds: endo, exo, size, option, info, group, member, error).', 'make_fixtures.m');
fprintf(fl, 'run,kind,index,name,value\n');
fx('header', fc, 'Checks of the shock decomposition fixtures: sizes, the identity smoothed = sum of the other columns, run times.', 'make_fixtures.m');
for r = 1:size(runs, 1)
    name = runs{r, 1}; sel = runs{r, 2};
    fx('clear');
    global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
    t0 = tic;
    try
        dynare(name, 'noclearall', 'nograph');
    catch ME
        msg = strrep(strrep(ME.message, newline, ' '), ',', ';');
        fprintf(fl, '%s,error,0,dynare,%s\n', name, msg);
        fprintf(fc, '%s: ERROR %s\n', name, msg);
        continue
    end
    el = toc(t0);
    nm_endo = cellstr(M_.endo_names); nm_exo = cellstr(M_.exo_names);
    names_all = nm_endo;
    if isfield(oo_, 'shock_decomposition_info') && isfield(oo_.shock_decomposition_info, 'epilogue_steady_state')
        names_all = [nm_endo; cellstr(M_.epilogue_names)];
    end
    for i = 1:numel(nm_endo), fprintf(fl, '%s,endo,%d,%s,\n', name, i, nm_endo{i}); end
    for i = 1:numel(nm_exo), fprintf(fl, '%s,exo,%d,%s,\n', name, i, nm_exo{i}); end
    if isfield(M_, 'epilogue_names') && ~isempty(M_.epilogue_names)
        for i = 1:numel(M_.epilogue_names), fprintf(fl, '%s,epilogue,%d,%s,\n', name, i, M_.epilogue_names{i}); end
    end
    % options of the command and info stored
    if isfield(options_, 'shock_decomp')
        o = options_.shock_decomp; f = fieldnames(o);
        for i = 1:numel(f)
            v = o.(f{i});
            if isnumeric(v) || islogical(v), s = strtrim(sprintf('%g ', v)); elseif ischar(v), s = v; else, s = '<other>'; end
            fprintf(fl, '%s,option,%d,shock_decomp.%s,%s\n', name, i, f{i}, strrep(s, ',', ' '));
        end
    end
    fprintf(fl, '%s,option,0,first_obs,%d\n%s,option,0,nobs,%s\n', name, options_.first_obs, name, strtrim(sprintf('%d ', options_.nobs)));
    fprintf(fl, '%s,option,0,presample,%d\n', name, options_.presample);
    fprintf(fl, '%s,option,0,parameter_set,%s\n', name, options_.parameter_set);
    if isfield(oo_, 'shock_decomposition_info')
        inf_ = oo_.shock_decomposition_info; f = fieldnames(inf_);
        for i = 1:numel(f)
            v = inf_.(f{i});
            if isstruct(v)
                g = fieldnames(v);
                for j = 1:numel(g)
                    w = v.(g{j}); if ischar(w), s = w; else, s = strtrim(sprintf('%.17g ', w)); end
                    fprintf(fl, '%s,info,%d,shock_decomposition_info.%s.%s,%s\n', name, i, f{i}, g{j}, s);
                end
            elseif ischar(v), fprintf(fl, '%s,info,%d,shock_decomposition_info.%s,%s\n', name, i, f{i}, v);
            else, fprintf(fl, '%s,info,%d,shock_decomposition_info.%s,%s\n', name, i, f{i}, strtrim(sprintf('%.17g ', v)));
            end
        end
    end
    if isfield(oo_, 'plot_shock_decomposition_info') && isfield(oo_.plot_shock_decomposition_info, 'i_var')
        fprintf(fl, '%s,info,0,plot_shock_decomposition_info.i_var,%s\n', name, strtrim(sprintf('%d ', oo_.plot_shock_decomposition_info.i_var)));
    end
    if isfield(M_, 'shock_groups')
        gn = fieldnames(M_.shock_groups);
        for i = 1:numel(gn)
            gg = M_.shock_groups.(gn{i}); gf = fieldnames(gg);
            for j = 1:numel(gf)
                fprintf(fl, '%s,group,%d,%s.%s,%s\n', name, j, gn{i}, gf{j}, strrep(gg.(gf{j}).label, ',', ' '));
                fprintf(fl, '%s,member,%d,%s.%s,%s\n', name, j, gn{i}, gf{j}, strjoin(gg.(gf{j}).shocks, ' '));
            end
        end
    end
    fprintf(fc, '%s: dynare run %.1f s\n', name, el);
    % the arrays
    objs = {'shock_decomposition', 'forecast_shock_decomposition', 'realtime_shock_decomposition', 'conditional_shock_decomposition', ...
            'realtime_forecast_shock_decomposition', 'realtime_conditional_shock_decomposition', 'initval_decomposition'};
    for q = 1:numel(objs)
        if ~isfield(oo_, objs{q}), continue, end
        dump(name, objs{q}, oo_.(objs{q}), objs{q}, nm_endo, nm_exo, names_all, sel, oo_, fv, fl, fc);
    end
    % derived grouping (the grouping step of plot_shock_decomposition.m, make_the_groups), for the groups runs
    if isfield(options_, 'plot_shock_decomp') && isfield(options_.plot_shock_decomp, 'use_shock_groups') && ~isempty(options_.plot_shock_decomp.use_shock_groups) ...
            && ischar(options_.plot_shock_decomp.use_shock_groups) && isfield(oo_, 'shock_decomposition')
        gname = options_.plot_shock_decomp.use_shock_groups;
        z = oo_.shock_decomposition; ns = numel(nm_exo);
        sg = M_.shock_groups.(gname); gi = fieldnames(sg); ng = numel(gi);
        zz = zeros(size(z, 1), ng + 2, size(z, 3)); used = [];
        for i = 1:ng
            for j = 1:numel(sg.(gi{i}).shocks)
                k = find(strcmp(sg.(gi{i}).shocks{j}, nm_exo));
                zz(:, i, :) = zz(:, i, :) + z(:, k, :); z(:, k, :) = 0; used(end+1) = k; %#ok<AGROW>
            end
        end
        zz(:, ng+1, :) = sum(z(:, 1:ns+1, :), 2); zz(:, ng+2, :) = z(:, ns+2, :);
        labels = [cellfun(@(g) sg.(g).label, gi, 'UniformOutput', false)', {'Others + Initial Values', 'smoothed'}];
        fprintf(fl, '%s,info,0,group_used,%s\n', name, gname);
        dump_array(name, ['derived_groups.' gname], zz, nm_endo, labels, sel, fv, fc);
    end
end
fprintf(fc, 'total time %.1f s\n', toc(t_total));
fclose(fv); fclose(fl); fclose(fc);
fprintf('make_fixtures: done\n');

function dump(run, label, s, path, nm_endo, nm_exo, names_all, sel, oo, fv, fl, fc)
if isstruct(s)
    f = fieldnames(s);
    for i = 1:numel(f), dump(run, label, s.(f{i}), [path '.' f{i}], nm_endo, nm_exo, names_all, sel, oo, fv, fl, fc); end
    return
end
ne = numel(nm_endo);
if contains(path, 'initval_decomposition'), comps = [nm_endo; {'shocks'; 'smoothed'}];
else, comps = [nm_exo; {'initial_values'; 'smoothed'}]; end
rows = names_all;
if isfield(oo, 'shock_decomposition_info') && isfield(oo.shock_decomposition_info, 'i_var') && size(s, 1) ~= numel(names_all)
    rows = names_all(oo.shock_decomposition_info.i_var);
end
if size(s, 1) ~= numel(rows)
    fprintf(fc, '%s %s: array has %d rows, %d names: labels not written\n', run, path, size(s, 1), numel(rows));
    rows = arrayfun(@(i) sprintf('row%d', i), 1:size(s, 1), 'UniformOutput', false)';
end
dump_array(run, path, s, rows, comps, sel, fv, fc);
fprintf(fl, '%s,size,0,%s,%s\n', run, path, strtrim(sprintf('%d ', size(s))));
end

function dump_array(run, path, s, rows, comps, sel, fv, fc)
T = size(s, 3);
% check: smoothed (last column) minus the sum of the others, all rows
d = max(abs(squeeze(s(:, end, :)) - squeeze(sum(s(:, 1:end-1, :), 2))), [], 'all');
fprintf(fc, '%s %s: size %s, max |smoothed - sum of the other columns| = %.3g\n', run, path, strtrim(sprintf('%dx', size(s))), d);
for i = 1:numel(rows)
    if ~ismember(rows{i}, sel), continue, end
    for k = 1:size(s, 2)
        fx('row', fv, sprintf('%s,%s,%s,%s', run, path, rows{i}, comps{k}), squeeze(s(i, k, :)));
    end
end
% fingerprint of all variables: sum over time (not for the saved vintages 'time_*', nor for the repeated set-ups and the 40x42 initial-condition array of SW2007)
if contains(path, '.time_') || endsWith(run, '_presample') || endsWith(run, '_fast') || endsWith(run, '_noforecast') || strcmp(run, 'sw_icd') || startsWith(run, 'sw_sd_groups') || contains(path, 'derived_groups'), return, end
for i = 1:numel(rows)
    for k = 1:size(s, 2)
        fx('row', fv, sprintf('%s,%s.sum_over_time,%s,%s', run, path, rows{i}, comps{k}), sum(s(i, k, :)));
    end
end
end
