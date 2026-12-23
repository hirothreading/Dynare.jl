% Smoother fixtures of the OccBin PKF with missing observations (see README.md, "Smoother fixtures").
% Run it through run_matlab.sh make_smoother_fixtures. Uses MATLAB Dynare 7.2 routines only.
%
% For nkm_pkf_missing_smoother.mod at the mode-file point of ../occbin_nkm/nkm_mode_file_point.csv: writes the
% mode file nkm_pkf_missing_mode.mat (xparam1, with an identity hh as placeholder) and, through
% smoother_fixture_set.m, fixtures_smoother_pkf_missing{,_regimes,_trace,_trace_regimes,_point}.csv and
% smoother_checks.txt.

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
L = @(varargin) smoother_lib(varargin{:});
t_total = tic;
mfp = readtable('nkm_mode_file_point.csv', 'TextType', 'string');
r0 = L('run_model', 'nkm_pkf_missing');
names = r0.bayestopt.name(:);
assert(isequal(string(names), mfp.name));
xparam1 = mfp.value; parameter_names = names; hh = eye(numel(xparam1)); fval = 0; %#ok<NASGU>
save(fullfile(outdir, 'nkm_pkf_missing_mode.mat'), 'xparam1', 'hh', 'parameter_names', 'fval');
copyfile(fullfile(outdir, 'nkm_pkf_missing_mode.mat'), 'nkm_pkf_missing_mode.mat');
S = L('prepare_state', L('run_model', 'nkm_pkf_missing_smoother'));
[mr, mc] = find(isnan(S.dataset.data));
assert(numel(mr) == 10, 'expected 10 missing observations');
cfg = struct('mod', 'nkm_pkf_missing_smoother', 'modefile', 'nkm_pkf_missing_mode', 'label', 'mode_file_point', 'x', mfp.value, 'names', {names}, ...
             'prefix', 'fixtures_smoother_pkf_missing', 'outdir', outdir, 'steps', [1 4], 'S', S, 'what', 'nkm_pkf_missing_smoother.mod', 'stock_status', stock_status);
info = smoother_fixture_set(cfg);
chk = {'# Checks of the OccBin smoother fixtures with missing observations. Written by make_smoother_fixtures.m; do not edit.', ...
       sprintf('# Dynare %s, MATLAB %s, %s, %s', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd'))), ...
       sprintf('# Dynare files: %s', stock_status), '', ...
       sprintf('Missing observations reaching the smoother as NaN (period:variable): %s', strjoin(arrayfun(@(k) sprintf('%d:%s', mr(k), S.options.varobs{mc(k)}), 1:numel(mr), 'UniformOutput', false), ' ')), ...
       info.line, '', sprintf('Computing time of make_smoother_fixtures: %.0f s', toc(t_total))};
fid = fopen(fullfile(outdir, 'smoother_checks.txt'), 'w');
fprintf(fid, '%s\n', strjoin(chk, newline));
fclose(fid);
fprintf('%s\n', strjoin(chk, newline));
fprintf('make_smoother_fixtures: done\n');
