% MATLAB Dynare 7.2 reference fixtures of parity/sw2007_coverage, second round (README.md, "Command variants"):
% variants of forecast, calib_smoother, mode_check, shock_decomposition, conditional_forecast and
% plot_conditional_forecast on Smets and Wouters (2007). Run through run_matlab_commands.sh (ONLY=run1,run2 selects
% runs; the fixtures are then partial). Uses MATLAB Dynare 7.2 routines only; no expected value is typed in here.
%
% Two copies of Dynare routines are written into the (temporary) current folder, which MATLAB then uses instead of
% the originals: dyn_saveas.m, which first records what the figure holds (../posterior_graphs2/pg2_record_figure.m),
% and +conditional_forecasts/run.m, in which randn is ../conditional_forecast/cf_randn.m (records the draws and
% consumes the stream exactly as randn does).
%
% Output (OUT_DIR):
%   commands_fixtures_values.csv  ragged rows without header: run,object,name,values (%.17g)
%   commands_fixtures_info.csv    run,kind,name,value
%   commands_cf_draws.csv         key,loop,replication,values: randn(exo_nbr,periods), column-major
addpath(pwd);
stock_status = use_stock_dynare72();
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
dynare_config();
dynroot = fileparts(which('dynare'));
global M_ oo_ options_ estim_params_ bayestopt_ CFDRAWS PG2_REC PG2_FIGS PG2_GRIDPOS %#ok<NUSED>
t_total = tic;

make_copy(fullfile(dynroot, 'dyn_saveas.m'), ...
          {sprintf('if any(strcmp(''eps'',cellstr(graph_format)))\n    if isoctave'), ...
           sprintf(['global PG2_REC PG2_FIGS\n' ...
                    'if isequal(PG2_REC, true), PG2_FIGS{end+1} = pg2_record_figure(h, fname, nodisplay, graph_format); end\n' ...
                    'if any(strcmp(''eps'',cellstr(graph_format)))\n    if isoctave'])});
copyfile(fullfile(dynroot, '+conditional_forecasts'), fullfile(pwd, '+conditional_forecasts'));
t = fileread(fullfile(pwd, '+conditional_forecasts', 'run.m'));
assert(numel(strfind(t, 'randn(ExoSize,options_cond_fcst.periods)')) == 2);
t = strrep(t, 'randn(ExoSize,options_cond_fcst.periods)', 'cf_randn(ExoSize,options_cond_fcst.periods)');
fid = fopen(fullfile(pwd, '+conditional_forecasts', 'run.m'), 'w'); fprintf(fid, '%s', t); fclose(fid);
clear functions
rehash path
assert(startsWith(which('dyn_saveas'), pwd), 'the copy of dyn_saveas is not used');
assert(startsWith(which('conditional_forecasts.run'), pwd), 'the copy of conditional_forecasts.run is not used');

% the axes positions MATLAB's subplot gives for each grid the forecast graphs use
grids = [1 1; 2 1; 3 1; 2 2; 3 2; 3 3; 3 4];
PG2_GRIDPOS = {};
hf = figure('visible', 'off');
for g = 1:size(grids, 1)
    for p = 1:prod(grids(g, :))
        clf(hf);
        ax = subplot(grids(g, 1), grids(g, 2), p);
        PG2_GRIDPOS{end+1} = struct('r', grids(g, 1), 'c', grids(g, 2), 'p', p, 'pos', ax.Position); %#ok<SAGROW>
    end
end
close(hf);

fv = fopen(fullfile(outdir, 'commands_fixtures_values.csv'), 'w');
fi = fopen(fullfile(outdir, 'commands_fixtures_info.csv'), 'w');
fd = fopen(fullfile(outdir, 'commands_cf_draws.csv'), 'w');
fx('header', fv, 'Smets and Wouters (2007) command variants, ragged rows without header: run,object,name,values.', 'make_fixtures_commands.m', stock_status);
fx('header', fi, 'Information on the command-variant fixtures: run,kind,name,value.', 'make_fixtures_commands.m', stock_status);
fprintf(fi, 'run,kind,name,value\n');
fx('header', fd, 'Standard normal draws of conditional_forecast, one row per replication: key,loop,replication,values (randn(exo_nbr,periods) column-major). Seed 5 (set_dynare_seed(5)).', 'make_fixtures_commands.m', stock_status);

% run, what is recorded ('fc', 'cs', 'mc', 'sd', 'cf'), regular expression of the figures recorded ('' = no graphs)
runs = {'sw_cmd_fc_histval', 'fc', ''; 'sw_cmd_est_fc_conf', 'fc', ''; 'sw_cmd_est_fc_nosmoother', 'fc', ''; ...
        'sw_cmd_fc_me', 'fc', '^forcst'; 'sw_cmd_est_fc_me', 'fc', '^forcst'; ...
        'sw_cmd_cs_ka2', 'cs', ''; 'sw_cmd_cs_ka3', 'cs', ''; 'sw_cmd_cs_ka4', 'cs', ''; 'sw_cmd_cs_covdec', 'cs', ''; ...
        'sw_cmd_cs_window', 'cs', ''; 'sw_cmd_cs_initstate', 'cs', ''; 'sw_cmd_cs_prior_mean', 'cs', ''; ...
        'sw_cmd_cs_prior_mode', 'cs', ''; 'sw_cmd_cs_prefilter', 'cs', ''; 'sw_cmd_cs_nobs_range', 'cs', ''; ...
        'sw_cmd_mc', 'mc', ''; 'sw_cmd_sd_prior_mean', 'sd', ''; 'sw_cmd_sd_epilogue', 'sd', ''; ...
        'sw_cmd_cf_conf', 'cf', '^Conditional_forecast'; 'sw_cmd_cf_default', 'cf', '^Conditional_forecast'; ...
        'sw_cmd_cf_histval', 'cf', ''; 'sw_cmd_cf_calib', 'cf', ''};
if ~isempty(getenv('ONLY')), runs = runs(ismember(runs(:, 1), strsplit(getenv('ONLY'), ',')), :); end

CSV = {'y', 'c', 'inve', 'dy', 'robs', 'pinfobs'};   % calib_smoother: variables written
SEL = {'y', 'c', 'inve', 'pinf', 'w', 'r', 'lab', 'dy', 'dc', 'dinve', 'labobs', 'pinfobs', 'dw', 'robs'};
seen = containers.Map();
% the calib_smoother runs at the calibration of sw2007_common.inc (crhoa = .9977, crhog = .9957: the smoother's initial
% variance is large), whose points are compared with the measured-noise criterion (../measured_noise.jl)
NOISE_RUNS = {'sw_cmd_cs_ka2', 'sw_cmd_cs_ka3', 'sw_cmd_cs_ka4', 'sw_cmd_cs_covdec', 'sw_cmd_cs_window', 'sw_cmd_cs_initstate'};
base_series = struct();
for r = 1:size(runs, 1)
    name = runs{r, 1}; what = runs{r, 2}; pattern = runs{r, 3};
    fx('clear');
    global M_ oo_ options_ estim_params_ bayestopt_ CFDRAWS PG2_REC PG2_FIGS %#ok<REDEFGL>
    close all force
    CFDRAWS = {}; PG2_FIGS = {}; PG2_REC = ~isempty(pattern);
    t0 = tic;
    try
        if isempty(pattern)
            dynare(name, 'noclearall', 'nograph');
        else
            dynare(name, 'noclearall');
        end
    catch ME
        PG2_REC = false;
        msg = strrep(strrep(ME.message, newline, ' '), ',', ';');
        fprintf(fi, '%s,error,dynare,%s\n', name, msg);
        fprintf('%s: ERROR %s\n', name, msg);
        continue
    end
    PG2_REC = false;
    fprintf('TIMING: %s %.1f s\n', name, toc(t0));
    nm = cellstr(M_.endo_names); nx = cellstr(M_.exo_names);
    switch what
        case 'fc'
            fprintf(fi, '%s,option,conf_sig,%.17g\n%s,option,forecast,%d\n%s,option,periods,%d\n', ...
                    name, options_.forecasts.conf_sig, name, options_.forecast, name, options_.periods);
            F = oo_.forecast; mom = fieldnames(F);
            for a = 1:numel(mom)
                vn = fieldnames(F.(mom{a}));
                for b = 1:numel(vn)
                    fx('row', fv, sprintf('%s,%s,%s', name, mom{a}, vn{b}), F.(mom{a}).(vn{b}));
                end
                fprintf(fi, '%s,field,%s,%s\n', name, mom{a}, strjoin(vn', ' '));
            end
        case 'cs'
            fprintf(fi, '%s,option,nobs,%d\n%s,option,first_obs,%d\n%s,option,kalman_algo,%d\n%s,option,lik_init,%d\n', ...
                    name, options_.nobs, name, options_.first_obs, name, options_.kalman_algo, name, options_.lik_init);
            fprintf(fi, '%s,option,filtered_vars,%d\n%s,option,parameter_set,%s\n', name, options_.filtered_vars, name, options_.parameter_set);
            for f = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables', 'SmoothedShocks', ...
                     'FilteredVariablesKStepAheadVariances', 'FilteredVariablesShockDecomposition'}
                fprintf(fi, '%s,present,%s,%d\n', name, f{1}, isfield(oo_, f{1}));
            end
            for f = {'FilteredVariablesKStepAhead', 'FilteredVariablesKStepAheadVariances', 'FilteredVariablesShockDecomposition'}
                if isfield(oo_, f{1}), fprintf(fi, '%s,size,%s,%s\n', name, f{1}, strtrim(sprintf('%d ', size(oo_.(f{1}))))); end
            end
            present = isfield(oo_, 'Smoother') && isfield(oo_.Smoother, 'Variance');
            fprintf(fi, '%s,present,Smoother.Variance,%d\n', name, present);
            if present, fprintf(fi, '%s,size,Smoother.Variance,%s\n', name, strtrim(sprintf('%d ', size(oo_.Smoother.Variance)))); end
            series = cs_series(oo_, options_, M_, CSV);
            for i = 1:size(series, 1)
                fx('row', fv, sprintf('%s,%s,%s', name, series{i, 1}, series{i, 2}), series{i, 3});
            end
            if any(strcmp(name, NOISE_RUNS)), base_series.(name) = series; end
        case 'mc'
            f = fullfile(M_.dname, 'graphs', [M_.fname '_check_plot_data.mat']);
            mc = load(f); mc = mc.mcheck;
            cn = fieldnames(mc.cross);
            pnames = bayestopt_.name;
            assert(numel(cn) == numel(pnames), 'one mode_check field per parameter expected');
            for i = 1:numel(cn)
                c = mc.cross.(cn{i});
                fprintf(fi, '%s,parameter,%d,%s\n', name, i, pnames{i});
                fprintf(fi, '%s,points,%d,%d\n', name, i, size(c, 1));
                fx('row', fv, sprintf('%s,mode_check.grid,%d', name, i), c(:, 1));
                fx('row', fv, sprintf('%s,mode_check.logpost,%d', name, i), c(:, 2));
                if size(c, 2) > 2, fx('row', fv, sprintf('%s,mode_check.loglik_kernel,%d', name, i), c(:, 3)); end
                fx('row', fv, sprintf('%s,mode_check.mode,%d', name, i), mc.emode.(cn{i}));
            end
        case 'sd'
            z = oo_.shock_decomposition;
            rows = nm;
            if isfield(M_, 'epilogue_names') && size(z, 1) == numel(nm) + numel(M_.epilogue_names)
                rows = [nm; cellstr(M_.epilogue_names)];
            end
            comps = [nx; {'initial_values'; 'smoothed'}];
            fprintf(fi, '%s,size,shock_decomposition,%s\n', name, strtrim(sprintf('%d ', size(z))));
            fprintf(fi, '%s,names,rows,%s\n', name, strjoin(rows', ' '));
            fprintf(fi, '%s,names,components,%s\n', name, strjoin(comps', ' '));
            if isfield(oo_, 'shock_decomposition_info') && isfield(oo_.shock_decomposition_info, 'i_var')
                fprintf(fi, '%s,info,i_var,%s\n', name, strtrim(sprintf('%d ', oo_.shock_decomposition_info.i_var)));
            end
            sel = intersect({'y', 'c', 'pinf', 'pinf4', 'ygap'}, rows, 'stable');
            for i = 1:numel(rows)
                for k = 1:numel(comps)
                    if ismember(rows{i}, sel)
                        fx('row', fv, sprintf('%s,sd.%s,%s', name, rows{i}, comps{k}), squeeze(z(i, k, :)));
                    end
                    fx('row', fv, sprintf('%s,sdsum.%s,%s', name, rows{i}, comps{k}), sum(z(i, k, :)));
                end
            end
        case 'cf'
            C = oo_.conditional_forecast;
            oc = evalin('base', 'options_cond_fcst_');
            for f = {'periods', 'replic'}
                fprintf(fi, '%s,option,%s,%d\n', name, f{1}, oc.(f{1}));
            end
            fprintf(fi, '%s,instruments,names,%s\n', name, strjoin(C.instruments(:)', ' '));
            fprintf(fi, '%s,graph,title,%s\n', name, C.graph.title);
            for part = {'cond', 'uncond'}
                for v = 1:numel(SEL)
                    fx('row', fv, sprintf('%s,%s.Mean,%s', name, part{1}, SEL{v}), C.(part{1}).Mean.(SEL{v}));
                    ci = C.(part{1}).ci.(SEL{v});
                    fx('row', fv, sprintf('%s,%s.ci_lo,%s', name, part{1}, SEL{v}), ci(1, :));
                    fx('row', fv, sprintf('%s,%s.ci_hi,%s', name, part{1}, SEL{v}), ci(2, :));
                end
            end
            sh = fieldnames(C.controlled_exo_variables.Mean);
            for v = 1:numel(sh)
                fx('row', fv, sprintf('%s,controlled_exo.Mean,%s', name, sh{v}), C.controlled_exo_variables.Mean.(sh{v}));
                ci = C.controlled_exo_variables.ci.(sh{v});
                fx('row', fv, sprintf('%s,controlled_exo.ci_lo,%s', name, sh{v}), ci(1, :));
                fx('row', fv, sprintf('%s,controlled_exo.ci_hi,%s', name, sh{v}), ci(2, :));
            end
            assert(numel(CFDRAWS) == 2 * oc.replic, 'unexpected number of recorded draws');
            key = sprintf('%dx%dx%d', M_.exo_nbr, oc.periods, oc.replic);
            fprintf(fi, '%s,draws,key,%s\n', name, key);
            if ~isKey(seen, key)
                seen(key) = CFDRAWS;
                for k = 1:2*oc.replic
                    fx('row', fd, sprintf('%s,%d,%d', key, 1 + (k > oc.replic), mod(k - 1, oc.replic) + 1), CFDRAWS{k}(:));
                end
            else
                assert(isequal(seen(key), CFDRAWS), 'the draws differ between runs with the same dimensions');
            end
    end
    % the recorded figures
    k = 0;
    for q = 1:numel(PG2_FIGS)
        rec = PG2_FIGS{q};
        base = regexprep(rec.file, ['^' name '_'], '');
        if isempty(regexp(base, pattern, 'once')), continue, end
        k = k + 1;
        fprintf(fi, '%s,figure,%d,%s|%s|%s\n', name, k, rec.folder, rec.file, rec.name);
        fprintf(fi, '%s,axes_nbr,%d,%d\n', name, k, numel(rec.axes));
        for a = 1:numel(rec.axes)
            ax = rec.axes{a};
            fprintf(fi, '%s,panel,%d.%d,%s|%s\n', name, k, a, strtrim(sprintf('%g ', ax.grid)), ax.title);
            fprintf(fi, '%s,limits,%d.%d,%.17g %.17g %d %.17g %.17g %d\n', name, k, a, ax.xlim, ax.xauto, ax.ylim, ax.yauto);
            fprintf(fi, '%s,objects,%d.%d,%d\n', name, k, a, numel(ax.objs));
            for o = 1:numel(ax.objs)
                s = ax.objs{o};
                fprintf(fi, '%s,object,%d.%d.%d,%s %s %.17g\n', name, k, a, o, s.type, s.style, s.width);
                fx('row', fv, sprintf('%s,graph.x,%d.%d.%d', name, k, a, o), s.x);
                fx('row', fv, sprintf('%s,graph.y,%d.%d.%d', name, k, a, o), s.y);
            end
        end
    end
    fprintf(fi, '%s,figures,number,%d\n', name, k);
end
fclose(fv); fclose(fi); fclose(fd);

%% MATLAB's own movement at the points of the NOISE_RUNS (the measured-noise criterion, ../measured_noise.jl):
% each run again, once unchanged (must reproduce the fixture bit for bit) and 4 times with every parameter p replaced
% by p*(1 + 1e-13*s) (1e-13*s if p = 0) and every shock standard deviation by sigma*(1 + 1e-13*s), s = +-1
noise_runs = NOISE_RUNS(isfield(base_series, NOISE_RUNS));
if ~isempty(noise_runs)
    SEED = 20261225;
    fn = fopen(fullfile(outdir, 'commands_fixtures_noise.csv'), 'w');
    fx('header', fn, sprintf('Measured noise of MATLAB''s calib_smoother (../measured_noise.jl): ragged rows without header: run,object.move,name,values. 4 runs, parameters and shock standard deviations times (1 + 1e-13 s), s = +-1 from RandStream(''mt19937ar'', ''Seed'', %d), a new stream for each run of this file.', SEED), 'make_fixtures_commands.m', stock_status);
    for r = 1:numel(noise_runs)
        name = noise_runs{r};
        src = fileread([name '.mod']);
        k = strfind(src, 'calib_smoother(');
        assert(numel(k) == 1);
        base = base_series.(name);
        move = cellfun(@(v) zeros(numel(v), 1), base(:, 3), 'UniformOutput', false);
        stream = RandStream('mt19937ar', 'Seed', SEED);
        for q = 0:4
            fx('clear');
            global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
            if q == 0
                pert = '';
            else
                % 100 signs for the parameters, 20 for the shocks: more than the model has
                S = 2 * (rand(stream, 120, 1) > 0.5) - 1;
                fprintf(fn, '# %s: signs of run %d: %s\n', name, q, sprintf('%d ', S));
                pert = sprintf(['verbatim;\n' ...
                    's_ = [%s]'';\n' ...
                    'n_ = numel(M_.params);\n' ...
                    'M_.params = M_.params .* (1 + 1e-13 * s_(1:n_)) + (M_.params == 0) .* (1e-13 * s_(1:n_));\n' ...
                    'd_ = diag(1 + 1e-13 * s_(100 + (1:M_.exo_nbr)));\n' ...
                    'M_.Sigma_e = d_ * M_.Sigma_e * d_;\n' ...
                    'end;\n'], sprintf('%d ', S));
            end
            copy = sprintf('%s_noise%d', name, q);
            fid = fopen([copy '.mod'], 'w'); fprintf(fid, '%s', [src(1:k-1) pert src(k:end)]); fclose(fid);
            dynare(copy, 'noclearall', 'nograph');
            assert(numel(M_.params) <= 100 && M_.exo_nbr <= 20);
            series = cs_series(oo_, options_, M_, CSV);
            assert(isequal(series(:, 1:2), base(:, 1:2)));
            for i = 1:size(series, 1)
                if q == 0
                    assert(isequaln(series{i, 3}, base{i, 3}), '%s: the run is not reproduced (%s %s)', name, series{i, 1}, series{i, 2});
                else
                    d = abs(series{i, 3}(:) - base{i, 3}(:));
                    d(isnan(series{i, 3}(:)) & isnan(base{i, 3}(:))) = 0;
                    move{i}(~(d <= move{i})) = d(~(d <= move{i}));   % NaN (one side only) stays
                end
            end
        end
        for i = 1:size(base, 1)
            fx('row', fn, sprintf('%s,%s.move,%s', name, base{i, 1}, base{i, 2}), move{i});
        end
    end
    fclose(fn);
end
fprintf('TIMING: total %.1f s\n', toc(t_total));
fprintf('make_fixtures_commands: done\n');

function series = cs_series(oo_, options_, M_, CSV)
% the calib_smoother results compared by the test: {object, variable, values}
nm = cellstr(M_.endo_names);
idx = @(v) find(strcmp(nm, v));
series = cell(0, 3);
for f = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables', 'SmoothedShocks'}
    if ~isfield(oo_, f{1}), continue, end
    s = oo_.(f{1});
    if strcmp(f{1}, 'SmoothedShocks'), pick = fieldnames(s)'; else, pick = CSV; end
    for i = 1:numel(pick), series(end+1, :) = {f{1}, pick{i}, s.(pick{i})(:)}; end %#ok<AGROW>
end
if isfield(oo_, 'Smoother')
    if isfield(oo_.Smoother, 'Constant')
        for i = 1:numel(CSV), series(end+1, :) = {'Smoother.Constant', CSV{i}, oo_.Smoother.Constant.(CSV{i})(1)}; end %#ok<AGROW>
    end
    if isfield(oo_.Smoother, 'SteadyState'), series(end+1, :) = {'Smoother.SteadyState', 'all', oo_.Smoother.SteadyState(:)}; end
    if isfield(oo_.Smoother, 'Variance')
        V = oo_.Smoother.Variance;
        for i = 1:numel(CSV), j = idx(CSV{i}); series(end+1, :) = {'Smoother.Variance.diag', CSV{i}, squeeze(V(j, j, :))}; end %#ok<AGROW>
        series(end+1, :) = {'Smoother.Variance.cov', 'y_c', squeeze(V(idx('y'), idx('c'), :))};
    end
end
if isfield(oo_, 'FilteredVariablesKStepAhead')
    K = oo_.FilteredVariablesKStepAhead;
    for s = 1:size(K, 1)
        for i = 1:numel(CSV)
            series(end+1, :) = {sprintf('FilteredVariablesKStepAhead.step%d', options_.filter_step_ahead(s)), CSV{i}, squeeze(K(s, idx(CSV{i}), :))}; %#ok<AGROW>
        end
    end
end
if isfield(oo_, 'FilteredVariablesKStepAheadVariances')
    K = oo_.FilteredVariablesKStepAheadVariances;
    for s = 1:size(K, 1)
        for i = 1:numel(CSV)
            j = idx(CSV{i});
            series(end+1, :) = {sprintf('FilteredVariablesKStepAheadVariances.step%d.diag', options_.filter_step_ahead(s)), CSV{i}, squeeze(K(s, j, j, :))}; %#ok<AGROW>
        end
    end
end
if isfield(oo_, 'FilteredVariablesShockDecomposition')
    K = oo_.FilteredVariablesShockDecomposition;
    for v = {'y', 'pinfobs'}
        for s = 1:size(K, 1)
            for q = 1:size(K, 3)
                series(end+1, :) = {sprintf('FilteredVariablesShockDecomposition.step%d.component%d', options_.filter_step_ahead(s), q), v{1}, squeeze(K(s, idx(v{1}), q, :))}; %#ok<AGROW>
            end
        end
    end
end
end

function make_copy(original, varargin)
% a copy of a Dynare routine in the current folder, with each {anchor, replacement} applied once
src = fileread(original);
for k = 1:numel(varargin)
    anchor = varargin{k}{1};
    assert(numel(strfind(src, anchor)) == 1, 'anchor %d not found once in %s', k, original);
    src = strrep(src, anchor, varargin{k}{2});
end
[~, n, e] = fileparts(original);
fid = fopen(fullfile(pwd, [n e]), 'w'); fwrite(fid, src); fclose(fid);
end
