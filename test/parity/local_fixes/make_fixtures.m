% Fixtures of the three local patches of the Dynare 7.2 install (PORTING_STATUS.md, "Local patches
% in the Dynare 7.2 installs"), each side run with ../_common/use_stock_dynare72.m: the stock files
% (the .orig-72 copies) and the install as it is (with the local patches). Run it through
% run_matlab.sh make_fixtures. No expected values are typed in here: the points are inputs
% (the mode-file point of ../occbin_nkm and that point with one shock standard deviation times
% 0.001).
%
% Writes:
% - fixtures_trap.csv: the PKF objective of nkm_pkf.mod (dsge_likelihood: fval, info(1), info(4),
%   exit_flag) at the points, with the stock files and with the local patch of dsge_likelihood.m
%   (|likelihood| > 1e7 under the OccBin likelihood is a rejection);
% - fixtures_solver_flag.csv: occbin.solver's out.error_flag when resol fails (gbar set to NaN, so
%   that the steady state fails), with the stock solver.m (the vector, with a NaN) and with the
%   local patch (its first element), and whether `if out.error_flag` (as kalman_update_engine.m
%   tests it) raises an error;
% - stock_switch_check.txt: the evidence that use_stock_dynare72 selects what it says (which
%   files MATLAB loaded, and the results flipping from stock to patched and back).

outdir = getenv('OUT_DIR');
cfid = fopen(fullfile(outdir, 'stock_switch_check.txt'), 'w');
fprintf(cfid, '# Written by make_fixtures.m; do not edit. Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
sides = {'stock', 'patched', 'stock_again'};
mode_point = readtable('nkm_mode_file_point.csv', 'TextType', 'string');
rows_trap = {};
rows_flag = {};
for s = 1:numel(sides)
    side = sides{s};
    if strcmp(side, 'patched')
        status = use_stock_dynare72('off');
    else
        status = use_stock_dynare72();
    end
    fprintf(cfid, '%s: use_stock_dynare72 says "%s"\n', side, status);
    fx('clear');
    dynare('nkm_pkf', 'noclearall', 'nograph')
    [dataset_, dataset_info] = makedataset(options_);
    options_ = select_qz_criterium_value(options_);
    bounds = prior_bounds(bayestopt_, options_.prior_trunc);
    x0 = zeros(numel(bayestopt_.name), 1);
    for i = 1:numel(x0)
        x0(i) = mode_point.value(mode_point.name == bayestopt_.name{i});
    end
    points = {'mode_file_point', x0};
    for name = {'sigz', 'sigs', 'sigi'}
        x = x0;
        k = find(strcmp(bayestopt_.name, name{1}));
        x(k) = x(k) * 0.001;
        points(end+1, :) = {[name{1} '_x0.001'], x}; %#ok<SAGROW>
    end
    for p = 1:size(points, 1)
        x = points{p, 2};
        [fval, info, exit_flag] = dsge_likelihood(x, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                                                  oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
        info = [info(:)' zeros(1, 4)];
        if s == 1
            for i = 1:numel(x)
                rows_trap(end+1, :) = {points{p, 1}, 'param', bayestopt_.name{i}, x(i)}; %#ok<SAGROW>
            end
            rows_trap(end+1, :) = {points{p, 1}, 'in_bounds', '', double(all(x >= bounds.lb & x <= bounds.ub))}; %#ok<SAGROW>
        end
        if ~strcmp(side, 'stock_again')
            rows_trap(end+1, :) = {points{p, 1}, [side '_fval'], '', fval}; %#ok<SAGROW>
            rows_trap(end+1, :) = {points{p, 1}, [side '_info1'], '', info(1)}; %#ok<SAGROW>
            rows_trap(end+1, :) = {points{p, 1}, [side '_info4'], '', info(4)}; %#ok<SAGROW>
            rows_trap(end+1, :) = {points{p, 1}, [side '_exit_flag'], '', exit_flag}; %#ok<SAGROW>
        end
        fprintf(cfid, '%s: %s: fval %.17g, info(1) %d, info(4) %g, exit_flag %d\n', side, points{p, 1}, fval, info(1), info(4), exit_flag);
    end
    % occbin.solver when resol fails (the local patch of +occbin/solver.m)
    Mx = M_;
    Mx.params(strcmp(cellstr(M_.param_names), 'gbar')) = NaN;
    ox = options_;
    ox.noprint = true;   % as in the PKF (else print_info raises the error itself)
    [~, out] = occbin.solver(Mx, ox, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    err = '';
    try
        if out.error_flag
        end
    catch ME
        err = ME.message;
    end
    if ~strcmp(side, 'stock_again')
        rows_flag(end+1, :) = {side, 'error_flag_length', numel(out.error_flag)}; %#ok<SAGROW>
        for i = 1:numel(out.error_flag)
            rows_flag(end+1, :) = {side, sprintf('error_flag_%d', i), out.error_flag(i)}; %#ok<SAGROW>
        end
        rows_flag(end+1, :) = {side, 'if_error_flag_raises', double(~isempty(err))}; %#ok<SAGROW>
    end
    fprintf(cfid, '%s: occbin.solver with gbar = NaN: out.error_flag = [%s]; `if out.error_flag`: %s\n', side, ...
            num2str(out.error_flag), ifelse_text(isempty(err), 'no error', ['error "' err '"']));
    % a short MCMC (posterior_sampler_core.m), then the files MATLAB has loaded
    if ~strcmp(side, 'stock_again')
        fx('clear');
        dynare('nkm_pkf_mh', 'noclearall', 'nograph')
    end
    loaded = inmem('-completenames');
    for name = {'solver.m', 'dsge_likelihood.m', 'posterior_sampler_core.m'}
        hit = loaded(endsWith(loaded, [filesep name{1}]));
        for h = 1:numel(hit)
            fprintf(cfid, '%s: in memory: %s\n', side, hit{h});
        end
    end
end
fclose(cfid);

fid = fopen(fullfile(outdir, 'fixtures_trap.csv'), 'w');
fx('header', fid, ['PKF objective of nkm_pkf.mod (dsge_likelihood) with the stock files (stock_*: use_stock_dynare72, the .orig-72 copies) ' ...
                   'and with the local patch of dsge_likelihood.m (patched_*: the install as it is); points: the mode-file point, ' ...
                   'and that point with sigz, sigs or sigi times 0.001'], 'make_fixtures.m');
fprintf(fid, 'point,quantity,name,value\n');
for r = 1:size(rows_trap, 1)
    fprintf(fid, '%s,%s,%s,%.17g\n', rows_trap{r, :});
end
fclose(fid);
fid = fopen(fullfile(outdir, 'fixtures_solver_flag.csv'), 'w');
fx('header', fid, ['occbin.solver(M_ with gbar = NaN) on nkm_pkf.mod: out.error_flag with the stock solver.m (stock) and with the ' ...
                   'local patch of +occbin/solver.m (patched), and whether `if out.error_flag` raises an error (1) or not (0)'], 'make_fixtures.m');
fprintf(fid, 'side,quantity,value\n');
for r = 1:size(rows_flag, 1)
    fprintf(fid, '%s,%s,%.17g\n', rows_flag{r, :});
end
fclose(fid);
fprintf('make_fixtures: done\n');

function t = ifelse_text(c, a, b)
if c
    t = a;
else
    t = b;
end
end
