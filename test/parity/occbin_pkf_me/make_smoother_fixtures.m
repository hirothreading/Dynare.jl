% Smoother fixtures of the OccBin PKF with measurement errors (see README.md, "Smoother fixtures").
% Run it through run_matlab.sh make_smoother_fixtures. Uses MATLAB Dynare 7.2 routines only.
%
% For nkm_pkf_me_smoother.mod (calibrated measurement errors) and nkm_pkf_me_est_smoother.mod (estimated
% measurement error on yg), at the mode-file point of ../occbin_nkm/nkm_mode_file_point.csv (the estimated
% measurement error at 0.002, first in the parameter vector): writes the mode files (xparam1, with an identity
% hh as placeholder), and through smoother_fixture_set.m the fixtures
% fixtures_smoother_<model>{,_regimes,_trace,_trace_regimes,_point}.csv and smoother_checks.txt.
% If smoother_branch_scan.csv (scan_smoother_branches.m, SCAN_MOD=nkm_pkf_me_smoother) is present, also the
% first draw of the scan whose smoother converges after a loop with no warning ("loop") and the first with
% periodic regimes ("periodic"), model nkm_pkf_me_smoother.

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
L = @(varargin) smoother_lib(varargin{:});
t_total = tic;
mfp = readtable('nkm_mode_file_point.csv', 'TextType', 'string');
chk = {'# Checks of the OccBin smoother fixtures with measurement errors. Written by make_smoother_fixtures.m; do not edit.', ...
       sprintf('# Dynare %s, MATLAB %s, %s, %s', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd'))), ...
       sprintf('# Dynare files: %s', stock_status), ''};
models = {'nkm_pkf_me', 'nkm_pkf_me_est'};
for m = 1:2
    plain = models{m};
    r0 = L('run_model', plain);
    names = r0.bayestopt.name(:);
    if m == 1
        x = mfp.value; assert(isequal(string(names), mfp.name));
    else
        x = [0.002; mfp.value]; assert(isequal(string(names(2:end)), mfp.name) && numel(names) == 10);
    end
    xparam1 = x; parameter_names = names; hh = eye(numel(x)); fval = 0; %#ok<NASGU>
    save(fullfile(outdir, [plain '_mode.mat']), 'xparam1', 'hh', 'parameter_names', 'fval');
    copyfile(fullfile(outdir, [plain '_mode.mat']), [plain '_mode.mat']);
    sm = [plain '_smoother'];
    S = L('prepare_state', L('run_model', sm));
    cfg = struct('mod', sm, 'modefile', [plain '_mode'], 'label', 'mode_file_point', 'x', x, 'names', {names}, ...
                 'prefix', ['fixtures_smoother_' strrep(plain, 'nkm_', '')], 'outdir', outdir, 'steps', [1 4], 'S', S, ...
                 'what', ['nkm_' strrep(plain, 'nkm_', '') '_smoother.mod'], 'stock_status', stock_status);
    info = smoother_fixture_set(cfg);
    chk{end+1} = ['(' plain ') ' info.line]; %#ok<AGROW>
    % flags of the smoother at other points of this folder's likelihood fixtures (direct call; checks only)
    extra = {'prior_mean', r0.bayestopt.p1(:)};
    if m == 2
        for se = [0.0005 0.004], extra(end+1, :) = {sprintf('mode_file_point_se_%g', se), [se; mfp.value]}; end %#ok<AGROW>
    end
    smoother_instrument(fileparts(which('dynare')), pwd);
    for q = 1:size(extra, 1)
        [oo_q, Tq] = L('direct_call', extra{q, 2}, S);
        spq = oo_q.occbin.smoother;
        chk{end+1} = sprintf('  (%s) direct call at %s: error_flag %d, warning_flag %d, loop_counter %d, is_periodic %d, conditional ran %d converged %d, fallback %d', ...
            plain, extra{q, 1}, spq.error_flag(1), spq.warning_flag, Tq.loop_end.iter, Tq.loop_end.is_periodic, isfield(Tq, 'conditional_ran'), ...
            isfield(Tq, 'conditional_converged') && Tq.conditional_converged, isfield(Tq, 'fallback_ran')); %#ok<AGROW>
    end
    smoother_uninstrument(pwd);
    if m == 1 && exist('smoother_branch_scan.csv', 'file')
        scan = readtable('smoother_branch_scan.csv', 'CommentStyle', '#', 'TextType', 'string');
        scan.draw = string(scan.draw);
        pathv = cellstr(scan.path);
        picks = {'periodic', find(startsWith(pathv, 'warning_321'), 1); ...      % periodic regimes (warning 321)
                 'iter5_320', find(scan.iter == max(scan.iter) & startsWith(pathv, 'warning_320'), 1); ...   % most loop passes, converged to another regime (warning 320)
                 'fallback', find(startsWith(pathv, 'warning_322'), 1); ...      % realtime fallback (warning 322)
                 'error322', find(scan.error_flag == 322, 1); ...                % error 322: nothing stored
                 'clean_loop', find(scan.iter > 1 & scan.warning_flag == 0 & scan.error_flag == 0, 1)};   % none expected
        for q = 1:size(picks, 1)
            k = picks{q, 2};
            if isempty(k)
                chk{end+1} = sprintf('scan: no point for "%s"', picks{q, 1}); %#ok<AGROW>
                continue
            end
            c2 = cfg; c2.label = char(scan.draw(k)); c2.x = scan{k, 2:10}'; c2.mod_variant = true; c2.slim = true;
            c2.prefix = [cfg.prefix '_' picks{q, 1}];
            chk{end+1} = sprintf('scan point %s chosen for "%s": path %s', c2.label, picks{q, 1}, scan.path(k)); %#ok<AGROW>
            info = smoother_fixture_set(c2);
            chk{end+1} = info.line; %#ok<AGROW>
        end
    end
end
chk{end+1} = '';
chk{end+1} = sprintf('Computing time of make_smoother_fixtures: %.0f s', toc(t_total));
fid = fopen(fullfile(outdir, 'smoother_checks.txt'), 'w');
fprintf(fid, '%s\n', strjoin(chk, newline));
fclose(fid);
fprintf('%s\n', strjoin(chk, newline));
fprintf('make_smoother_fixtures: done\n');
