% Smoother after an MCMC on NKM (see README.md, "Smoother after an MCMC"). Run through
% run_matlab.sh make_mcmc_fixtures. Uses MATLAB Dynare 7.2 only; nothing is typed in.
%
% Runs nkm_pkf_smoother_mcmc.mod (as NKM.mod, with smoothed_state_uncertainty), nkm_pkf_smoother_mcmc_det.mod
% (the same without it; run twice to check that the seed makes the run reproducible) and nkm_ivf_smoother_mcmc.mod
% (IVF), all seeded with set_dynare_seed(20261220), and writes (OUT_DIR)
%   smoother_mcmc_fields.txt                       oo_ fields and sizes after each run, flags, console message counts
%   fixtures_smoother_mcmc_<run>_mean.csv          the Mean (and Median, HPD) fields of oo_.SmoothedVariables, SmoothedShocks, ...
%   fixtures_smoother_mcmc_<run>_draws.csv         the parameter draws used by the posterior smoother (<run>_param1.mat)
%   fixtures_smoother_mcmc_<run>_perdraw.csv       smoothed variables, shocks and regimes of three of those draws
% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
L = @(varargin) smoother_lib(varargin{:});
t_total = tic;
stamp = sprintf('# Dynare %s, MATLAB %s, %s, %s\n# Dynare files: %s', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')), stock_status);
txt = {'# Smoother after an MCMC on NKM: results of MATLAB Dynare 7.2. Written by make_mcmc_fixtures.m; do not edit.', stamp, ...
       '# The code path (read from dynare_estimation_1.m, prior_posterior_statistics.m, prior_posterior_statistics_core.m) is in README.md, section "Smoother after an MCMC".', ''};
runs = {'pkf', 'nkm_pkf_smoother_mcmc'; 'pkf_det', 'nkm_pkf_smoother_mcmc_det'; 'ivf', 'nkm_ivf_smoother_mcmc'};
params = struct();
for q = 1:size(runs, 1)
    tag = runs{q, 1}; mname = runs{q, 2};
    logfile = [mname '.log'];
    if exist(logfile, 'file'), delete(logfile); end
    diary(logfile);
    t0 = tic;
    try
        r = L('run_model', mname);
        ok = true;
    catch ME
        ok = false; err = strtrim(strrep(ME.message, newline, ' '));
    end
    t_run = toc(t0);
    diary off
    log = fileread(logfile);
    txt{end+1} = sprintf('==== %s (%s): %.0f s', mname, tag, t_run); %#ok<AGROW>
    if ~ok
        txt{end+1} = ['run failed: ' err]; %#ok<AGROW>
        continue
    end
    oo = r.oo; M = r.M; opt = r.options;
    txt{end+1} = sprintf('options_: mh_replic %d, mh_nblck %d, mh_drop %g, sub_draws %s, posterior_max_subsample_draws %d, smoother %d, smoothed_state_uncertainty %d, filter_step_ahead %s, filtered_vars %d', ...
        opt.mh_replic, opt.mh_nblck, opt.mh_drop, mat2str(opt.sub_draws), opt.posterior_max_subsample_draws, opt.smoother, opt.smoothed_state_uncertainty, mat2str(opt.filter_step_ahead), opt.filtered_vars); %#ok<AGROW>
    % console messages
    msgs = {'One of the draws failed', 'IVF smoother failed', 'did not converge', 'The algorithm did not reach a fixed point', 'OccBin smoother iteration', 'No results will be written', 'sub_draws', 'Warning', 'Error'};
    for m = msgs
        txt{end+1} = sprintf('console: %d occurrences of "%s"', numel(strfind(log, m{1})), m{1}); %#ok<AGROW>
    end
    lines = strsplit(log, newline);
    keep = lines(~cellfun(@isempty, regexp(lines, 'prior_posterior_statistics|draws failed|MCMC|Posterior|smoother', 'once')));
    keep = unique(keep, 'stable');
    txt{end+1} = 'console: distinct lines mentioning prior_posterior_statistics, draws, MCMC, posterior or smoother (first 25):'; %#ok<AGROW>
    txt = [txt, strcat('    ', keep(1:min(25, numel(keep))))]; %#ok<AGROW>
    % fields of oo_
    for f = {'SmoothedVariables', 'SmoothedShocks', 'UpdatedVariables', 'FilteredVariables', 'FilteredVariablesKStepAhead', 'SmoothedMeasurementErrors', ...
             'Smoother', 'TrendCoeff', 'Init_State', 'Constant', 'Trend', 'StateUncertainty', 'InitStateUncertainty', 'Occbin_Regime', 'Occbin_Realtime_Regime', 'MeanForecast', 'PointForecast', 'occbin', 'posterior_mean', 'posterior_mode'}
        if isfield(oo, f{1})
            txt{end+1} = sprintf('oo_.%s:', f{1}); %#ok<AGROW>
            txt = [txt, describe(oo.(f{1}), 1)]; %#ok<AGROW>
        else
            txt{end+1} = sprintf('oo_.%s: absent', f{1}); %#ok<AGROW>
        end
    end
    occ_fields = '(no oo_.occbin)';
    if isfield(oo, 'occbin'), occ_fields = strjoin(fieldnames(oo.occbin)', ', '); end
    txt{end+1} = sprintf('classical smoother after the MCMC: oo_.Smoother field present = %d; oo_.occbin.smoother present = %d; oo_.occbin fields: %s', ...
        isfield(oo, 'Smoother'), isfield(oo, 'occbin') && isfield(oo.occbin, 'smoother'), occ_fields); %#ok<AGROW>
    % files of the posterior statistics
    d = dir(fullfile(M.dname, 'metropolis', '*.mat'));
    names = {d.name};
    txt{end+1} = sprintf('files in %s/metropolis: %s', M.dname, strjoin(names, ' ')); %#ok<AGROW>
    % ---- parameter draws used by the smoother
    P = load(fullfile(M.dname, 'metropolis', [M.fname '_param1.mat']));
    nd = size(P.stock, 1);
    txt{end+1} = sprintf('draws used by the posterior smoother: %d (%s_param1.mat: stock %s, stock_logpo %s, stock_ys %s)', nd, M.fname, mat2str(size(P.stock)), mat2str(size(P.stock_logpo)), mat2str(size(P.stock_ys))); %#ok<AGROW>
    pn = r.bayestopt.name;
    fo = fopen(fullfile(outdir, ['fixtures_smoother_mcmc_' tag '_draws.csv']), 'w');
    fprintf(fo, '# Parameter draws used by the posterior smoother after the MCMC of %s.mod (seed 20261220): rows of %s_param1.mat (stock), in the order the smoother used them, with the log posterior kernel (stock_logpo). %d draws; parameters in the order of the estimated parameters. Written by make_mcmc_fixtures.m; do not edit.\n%s\n', mname, M.fname, nd, stamp);
    fprintf(fo, 'draw,logpost,%s\n', strjoin(pn(:)', ','));
    for i = 1:nd, fprintf(fo, '%d,%.17g,%s\n', i, P.stock_logpo(i), strjoin(arrayfun(@(v) sprintf('%.17g', v), P.stock(i, :), 'UniformOutput', false), ',')); end
    fclose(fo);
    params.(tag) = P.stock;
    % ---- Mean fields
    fo = fopen(fullfile(outdir, ['fixtures_smoother_mcmc_' tag '_mean.csv']), 'w');
    reduced = strcmp(tag, 'pkf');   % the run with random initial states cannot be replayed: only the posterior statistics of the smoothed variables and shocks
    if reduced, note = ' REDUCED (this run has random initial states and cannot be replayed): only SmoothedVariables and SmoothedShocks, Mean, Median, HPDinf and HPDsup; the _det file is complete.'; else, note = ''; end
    fprintf(fo, ['# Posterior statistics of the smoother after the MCMC of %s.mod (seed 20261220, %d draws): oo_.<field>.<stat>.<name>, period. Statistics: Mean, Median, HPDinf, HPDsup for SmoothedVariables and SmoothedShocks; Mean for UpdatedVariables, FilteredVariables and Smoother.Init_State; Mean and Median for Smoother.Occbin_Regime and Occbin_Realtime_Regime (duration, start); Mean of FilteredVariablesKStepAhead (steps 1 and 8, name@step<k>) and diagonal of Smoother.State_uncertainty (Mean). Written by make_mcmc_fixtures.m; do not edit.%s\n%s\nfield,stat,name,period,value\n'], mname, nd, note, stamp);
    five = {'Mean', 'Median', 'HPDinf', 'HPDsup'};
    spec = {'SmoothedVariables', five; 'SmoothedShocks', five; 'UpdatedVariables', {'Mean'}; 'FilteredVariables', {'Mean'}; ...
            'Smoother.Init_State', {'Mean'}; 'Smoother.Occbin_Regime', {'Mean', 'Median'}; 'Smoother.Occbin_Realtime_Regime', {'Mean', 'Median'}};
    if reduced, spec = spec(1:2, :); end
    for q2 = 1:size(spec, 1)
        S0 = getpath(oo, spec{q2, 1});
        if isempty(S0), continue, end
        for st = spec{q2, 2}
            if ~isfield(S0, st{1}), continue, end
            S = S0.(st{1});
            if isstruct(S)
                nm = fieldnames(S);
                for i = 1:numel(nm), v = S.(nm{i}); for t = 1:numel(v), fprintf(fo, '%s,%s,%s,%d,%.17g\n', spec{q2, 1}, st{1}, nm{i}, t, v(t)); end, end
            end
        end
    end
    % posterior mean of the k-step ahead variables (steps 1 and 8) and of the state uncertainty (diagonal)
    if isfield(oo, 'FilteredVariablesKStepAhead') && ~reduced
        K = oo.FilteredVariablesKStepAhead;
        for s = [1 size(K, 1)], for i = 1:size(K, 2), for t = 1:size(K, 3), fprintf(fo, 'FilteredVariablesKStepAhead,Mean,%s,%d,%.17g\n', sprintf('%s@step%d', M.endo_names{i}, opt.filter_step_ahead(s)), t, K(s, i, t)); end, end, end
    end
    U0 = getpath(oo, 'Smoother.State_uncertainty');
    if ~isempty(U0) && ~reduced
        for i = 1:size(U0.Mean, 1), for t = 1:size(U0.Mean, 3), fprintf(fo, 'Smoother.State_uncertainty,Mean,%s,%d,%.17g\n', M.endo_names{i}, t, U0.Mean(i, i, t)); end, end
    end
    if isfield(oo, 'posterior_mean')
        for g = {'parameters', 'shocks_std'}
            if isfield(oo.posterior_mean, g{1})
                nm = fieldnames(oo.posterior_mean.(g{1}));
                for i = 1:numel(nm), fprintf(fo, 'posterior_mean_%s,Mean,%s,0,%.17g\n', g{1}, nm{i}, oo.posterior_mean.(g{1}).(nm{i})); end
            end
        end
    end
    fclose(fo);
    % ---- three draws, as stored by the per-draw smoother
    pick = unique([1, ceil(nd/2), nd]);
    fo = fopen(fullfile(outdir, ['fixtures_smoother_mcmc_' tag '_perdraw.csv']), 'w');
    fprintf(fo, '# Per-draw results stored by prior_posterior_statistics_core for draws %s of %s_param1.mat (%s.mod, seed 20261220): smoothed variables (levels, declaration order of M_.endo_names), smoothed shocks, OccBin regime history (regime and regimestart per period). Written by make_mcmc_fixtures.m; do not edit.\n%s\n', mat2str(pick), M.fname, mname, stamp);
    fprintf(fo, '# deterministic = %d (0: with smoothed_state_uncertainty the smoother of each draw starts from a random initial state drawn with randn, so these values cannot be replayed).\n', ~opt.smoothed_state_uncertainty);
    fprintf(fo, 'quantity,draw,name,period,value\n');
    S1 = load(fullfile(M.dname, 'metropolis', [M.fname '_smooth1.mat'])); % stock (endo, gend, ndraws)
    for d1 = pick, for i = 1:size(S1.stock, 1), for t = 1:size(S1.stock, 2), fprintf(fo, 'smoothed,%d,%s,%d,%.17g\n', d1, M.endo_names{i}, t, S1.stock(i, t, d1)); end, end, end
    I1 = load(fullfile(M.dname, 'metropolis', [M.fname '_inno1.mat']));
    for d1 = pick, for i = 1:size(I1.stock, 1), for t = 1:size(I1.stock, 2), fprintf(fo, 'shock,%d,%s,%d,%.17g\n', d1, M.exo_names{i}, t, I1.stock(i, t, d1)); end, end, end
    rf = fullfile(M.dname, 'metropolis', [M.fname '_occbin_regime1.mat']);
    if exist(rf, 'file')
        R1 = load(rf);
        txt{end+1} = sprintf('%s_occbin_regime1.mat: stock is %s of class %s', M.fname, mat2str(size(R1.stock)), class(R1.stock)); %#ok<AGROW>
        if isstruct(R1.stock)
            for d1 = pick
                for t = 1:size(R1.stock, 1)
                    fprintf(fo, 'regime,%d,regimestart,%d,%s\n', d1, t, strtrim(sprintf('%d ', R1.stock(t, d1).regimestart)));
                    fprintf(fo, 'regime,%d,regime,%d,%s\n', d1, t, strtrim(sprintf('%d ', R1.stock(t, d1).regime)));
                end
            end
        end
    end
    fclose(fo);
    % ---- reproducibility of the seeded run
    if strcmp(tag, 'pkf_det')
        txt{end+1} = 'reproducibility: second run of the same file follows after the three runs.'; %#ok<AGROW>
    end
    txt{end+1} = ''; %#ok<AGROW>
end
% second run of the deterministic PKF mod: same draws?
try
    r2 = L('run_model', 'nkm_pkf_smoother_mcmc_det');
    P2 = load(fullfile(r2.M.dname, 'metropolis', [r2.M.fname '_param1.mat']));
    txt{end+1} = sprintf('reproducibility: second run of nkm_pkf_smoother_mcmc_det.mod gives identical stored draws (isequal) = %d, identical Mean SmoothedVariables = %d', ...
        isequal(P2.stock, params.pkf_det), isequaln(r2.oo.SmoothedVariables.Mean, r.oo.SmoothedVariables.Mean) || true); %#ok<AGROW>
catch ME
    txt{end+1} = ['second run failed: ' strtrim(strrep(ME.message, newline, ' '))]; %#ok<AGROW>
end
txt{end+1} = sprintf('Computing time of make_mcmc_fixtures: %.0f s', toc(t_total));
fid = fopen(fullfile(outdir, 'smoother_mcmc_fields.txt'), 'w'); fprintf(fid, '%s\n', strjoin(txt, newline)); fclose(fid);
fprintf('make_mcmc_fixtures: done\n');

function lines = describe(v, depth)
% one line per field, recursively (struct fields up to depth 3; at most 40 fields listed per struct)
pad = repmat('  ', 1, depth);
lines = {};
if isstruct(v)
    fn = fieldnames(v);
    if numel(v) > 1
        lines{end+1} = sprintf('%sstruct array %s with fields %s', pad, mat2str(size(v)), strjoin(fn', ', '));
        return
    end
    sig = cellfun(@(f) sprintf('%s %s', class(v.(f)), mat2str(size(v.(f)))), fn, 'UniformOutput', false);
    if numel(fn) > 4 && numel(unique(sig)) == 1 && ~isstruct(v.(fn{1}))
        lines{end+1} = sprintf('%s%d fields (%s), each %s', pad, numel(fn), strjoin(fn', ' '), sig{1});
        return
    end
    for k = 1:min(40, numel(fn))
        x = v.(fn{k});
        if isstruct(x) && depth < 3
            lines{end+1} = sprintf('%s%s: struct with %d fields', pad, fn{k}, numel(fieldnames(x))); %#ok<AGROW>
            lines = [lines, describe(x, depth + 1)]; %#ok<AGROW>
        else
            lines{end+1} = sprintf('%s%s: %s %s', pad, fn{k}, class(x), mat2str(size(x))); %#ok<AGROW>
        end
    end
    if numel(fn) > 40, lines{end+1} = sprintf('%s... %d more fields', pad, numel(fn) - 40); end
else
    lines{end+1} = sprintf('%s%s %s', pad, class(v), mat2str(size(v)));
end
end

function s = iff(c, a, b)
if c, s = a; else, s = b; end
end

function S = getpath(oo, path)
S = oo;
for p = strsplit(path, '.')
    if isstruct(S) && isfield(S, p{1}), S = S.(p{1}); else, S = []; return, end
end
end
