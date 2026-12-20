% Fixtures for stoch_simul at order 1, 2 and 3 (see README.md): decision rules, theoretical and
% simulated moments, simulations with given shocks, IRFs, options. Run it through
% run_matlab.sh <model> (one MATLAB session per model). Uses MATLAB Dynare 7.2 routines only (the
% model files are run through the `dynare` command); no values are typed in here.
%
% Environment: OUT_DIR (where the fixtures are written), MODEL (example1, example2, caldara2012),
% DYNARE_ROOT (<REF>/matlab), optionally ONLY (comma-separated case names, for debugging; the
% fixtures that need other cases are then incomplete and the checks fail: do not commit such output).
%
% Cases: ss_cases.m. The instrumented copy of irf.m: ss_instrument.m.

addpath(pwd);
outdir = getenv('OUT_DIR');
model = getenv('MODEL');
dynroot = getenv('DYNARE_ROOT');
only = getenv('ONLY');
assert(~isempty(outdir) && ~isempty(model) && ~isempty(dynroot), 'OUT_DIR, MODEL and DYNARE_ROOT must be set');
global M_ options_ oo_ IRFTRACE SSCHK
SSCHK = {};
T0 = tic;
cases = ss_cases(model);
if ~isempty(only)
    cases = cases(ismember({cases.name}, strsplit(only, ',')));
end
write_mods(cases);
ss_instrument(dynroot, pwd);
fprintf('which irf: %s\n', which('irf'));

%% run the cases (in a function: dynare evaluates its driver in the base workspace and may overwrite variables there)
[R, status] = ss_run_cases(cases);
cd_names = {cases.name};
chk('INFO', 'cases that failed', strjoin(cd_names(cellfun(@(n) ~strcmp(status.(n), 'ok'), cd_names)), ' '));

%% printed output of a few cases
if any([cases.keep_log])
    fid = open_fixture(fullfile(outdir, sprintf('printed_%s.txt', model)), sprintf('What stoch_simul prints (MATLAB command window, dynare %s) for some cases of %s. Written by make_fixtures.m.', 'noclearall nograph', model), '#');
    for k = 1:numel(cases)
        if cases(k).keep_log && exist(sprintf('printed_%s.txt', cases(k).name), 'file')
            fprintf(fid, '\n######## case %s: stoch_simul(%s)\n', cases(k).name, cases(k).opts);
            fprintf(fid, '%s', fileread(sprintf('printed_%s.txt', cases(k).name)));
        end
    end
    fclose(fid);
end

%% the case index
fid = open_fixture(fullfile(outdir, model, 'cases.csv'), sprintf('%s: the cases (one .mod file each: common.inc + stoch_simul(options)), the kind (a theoretical moments, b simulation, c IRF, d option) and whether the run worked (see README.md).', model));
fprintf(fid, 'case,kind,order,pruning,status,seconds,options\n');
for k = 1:numel(cases)
    c = cases(k);
    sec = NaN;
    if ~isempty(R.(c.name)), sec = R.(c.name).sec; end
    fprintf(fid, '%s,%s,%d,%d,%s,%.1f,"%s"\n', c.name, c.kind, c.order, c.pruning, status.(c.name), sec, c.opts);
end
fclose(fid);

ref = [];
for nm = {'a_o3', 'a_o2', 'a_o1'}
    if isfield(R, nm{1}) && ~isempty(R.(nm{1})), ref = R.(nm{1}); break; end
end
assert(~isempty(ref), 'none of a_o1, a_o2, a_o3 ran');
M = ref.M;
endo = M.endo_names(:);
orig = endo(1:M.orig_endo_nbr);
exo = M.exo_names(:);
nexo = M.exo_nbr;

%% model: names, orders, parameters, steady state
try, write_model(fullfile(outdir, sprintf('fixtures_%s_model.csv', model)), model, ref); catch ME, chk('FAIL', 'write_model', ss_where(ME)); end

%% decision rules (+ labels)
try, write_dr(fullfile(outdir, sprintf('fixtures_%s_dr.csv', model)), fullfile(outdir, sprintf('fixtures_%s_dr_labels.csv', model)), model, R); catch ME, chk('FAIL', 'write_dr', ss_where(ME)); end

%% moments (theoretical and simulated) and decompositions
try, write_moments(outdir, model, cases, R, orig, exo); catch ME, chk('FAIL', 'write_moments', ss_where(ME)); end

%% simulations with given shocks: simult_
T_sim = 60;
sh_stream = RandStream('mt19937ar', 'Seed', 20261221);
Sigma = M.Sigma_e;
ivar = setdiff(1:nexo, find(diag(Sigma) == 0));
shocks = zeros(T_sim, nexo);
shocks(:, ivar) = transpose(randn(sh_stream, numel(ivar), T_sim)) * chol(Sigma(ivar, ivar));
fid = open_fixture(fullfile(outdir, sprintf('shocks_%s.csv', model)), sprintf('%s: %d periods of shocks for simult_ (fixtures_%s_simult.csv): transpose(randn(nxs, T))*chol(Sigma_e) with RandStream(''mt19937ar'', ''Seed'', 20261221), i.e. the shocks as simult.m forms them (after the Cholesky factor).', model, T_sim, model));
fprintf(fid, 'period,%s\n', strjoin(exo, ','));
for t = 1:T_sim
    wrow(fid, {sprintf('%d', t)}, shocks(t, :));
end
fclose(fid);
sim_rows = {};   % {case, y_ (n x (T+1)), names}
tags = {'o1', 'o2', 'o2p', 'o3', 'o3p'};
ys_path = struct();
for v = 1:numel(tags)
    tag = tags{v};
    nm = ['a_' tag];
    if ~isfield(R, nm) || isempty(R.(nm)), continue; end
    Ra = R.(nm);
    ordr = Ra.opt.order;
    n = Ra.M.endo_nbr;
    ys = Ra.oo.dr.ys(:);
    y0b = ys + 0.01 * cos((1:n)');
    for variant = 1:2
        if variant == 1, y0 = ys; suffix = ''; else, y0 = y0b; suffix = '_y0'; end
        try
            yy = simult_(Ra.M, Ra.opt, y0, Ra.oo.dr, shocks, ordr);
            sim_rows(end+1, :) = {['simult_' tag suffix], yy', (0:size(yy, 2)-1)'}; %#ok<SAGROW>
            ys_path.(['simult_' tag suffix]) = yy;
        catch ME
            chk('FAIL', ['simult_ ' tag suffix], ME.message);
        end
    end
end
write_paths(fullfile(outdir, sprintf('fixtures_%s_simult.csv', model)), sprintf('%s: paths of simult_ (the routine of stoch_simul) fed with shocks_%s.csv: period 0 is the initial value y0 (the deterministic steady state oo_.dr.ys, or for the cases ending in _y0 the steady state plus 0.01*cos(1:n)), periods 1..%d follow. All endogenous variables in declaration order (auxiliary variables last). Case simult_<o1|o2|o2p|o3|o3p>: order 1, 2, 2 with pruning, 3 (no pruning: k_order_simul), 3 with pruning.', model, model, T_sim), ...
    'case', endo, sim_rows);

%% simulations by stoch_simul (periods > 0): shocks and paths
b2_rows = {};
for v = 1:numel(tags)
    nm = ['b2_' tags{v}];
    if ~isfield(R, nm) || isempty(R.(nm)), continue; end
    Rb = R.(nm);
    b2_rows(end+1, :) = {nm, [Rb.oo.exo_simul, Rb.oo.endo_simul'], (1:size(Rb.oo.exo_simul, 1))'}; %#ok<SAGROW>
end
write_paths(fullfile(outdir, sprintf('fixtures_%s_stoch_simul_paths.csv', model)), sprintf('%s: oo_.exo_simul (the shocks stoch_simul drew, after the Cholesky factor: transpose(randn(nxs, periods))*chol(Sigma_e), see simult.m) and oo_.endo_simul (all endogenous variables in declaration order) of stoch_simul(order=k, periods=100, drop=30) for the five cases b2_o1 .. b2_o3p. Period t of the shocks is the shock of period t; the initial value (oo_.dr.ys) is not in oo_.endo_simul. The moments of fixtures_%s_moments.csv drop the first 30 periods (drop=30).', model, model), ...
    'case', [exo; endo], b2_rows);

%% IRFs
try, write_irfs(outdir, model, cases, R, orig, exo); catch ME, chk('FAIL', 'write_irfs', ss_where(ME)); end

%% fields present in oo_ (which options switch which results on)
try, write_fields(fullfile(outdir, sprintf('fixtures_%s_fields.csv', model)), model, cases, R); catch ME, chk('FAIL', 'write_fields', ss_where(ME)); end

%% spectral density
if isfield(R, 'd_o1_sd') && ~isempty(R.d_o1_sd) && isfield(R.d_o1_sd.oo, 'SpectralDensity')
    sd = R.d_o1_sd.oo.SpectralDensity;
    fid = open_fixture(fullfile(outdir, sprintf('fixtures_%s_spectral_density.csv', model)), sprintf('%s: oo_.SpectralDensity (freqs, density) of stoch_simul(order=1, spectral_density, filtered_theoretical_moments_grid=64): one row per frequency, one column per variable (the stationary variables of var_list).', model));
    fprintf(fid, 'freq,%s\n', strjoin(orig(1:size(sd.density, 1)), ','));
    for i = 1:numel(sd.freqs)
        wrow(fid, {sprintf('%.17g', sd.freqs(i))}, sd.density(:, i)');
    end
    fclose(fid);
end

%% checks
try, run_checks(outdir, model, cases, R, ref, shocks, ys_path); catch ME, chk('FAIL', 'run_checks', ss_where(ME)); end
fid = fopen(fullfile(outdir, sprintf('checks_%s.txt', model)), 'w');
fprintf(fid, '# Internal consistency checks of make_fixtures.m for %s (PASS/FAIL: must hold; INFO: recorded, see README.md). Dynare %s, MATLAB %s, %s, %s\n', model, dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
for i = 1:numel(SSCHK), fprintf(fid, '%s\n', SSCHK{i}); end
fclose(fid);

fprintf('TIMING: total %.1f s\n', toc(T0));
fprintf('make_fixtures: done\n');

%% =============================================================================================
function [R, status] = ss_run_cases(cases)
global IRFTRACE
R = struct();
status = struct();
for ss_k = 1:numel(cases)
    ss_c = cases(ss_k);
    fprintf('\n=== CASE %s: stoch_simul(%s) ===\n', ss_c.name, ss_c.opts);
    IRFTRACE = struct('calls', {{}}, 'record_draws', ss_c.record_draws);
    ss_t0 = tic;
    ss_logfile = sprintf('printed_%s.txt', ss_c.name);
    if ss_c.keep_log, diary(ss_logfile); end
    try
        % dynare with noclearall keeps M_ and oo_ of the previous run (the driver only resets options_): clear them
        clear global M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info estimation_info
        dynare(ss_c.name, 'noclearall', 'nograph');
        global M_ oo_ options_
        diary off
        assert(contains(which('irf'), pwd), 'irf.m is not the instrumented copy');
        R.(ss_c.name) = struct('M', M_, 'oo', oo_, 'opt', options_, 'trace', IRFTRACE, 'sec', toc(ss_t0));
        status.(ss_c.name) = 'ok';
    catch ME
        diary off
        R.(ss_c.name) = [];
        status.(ss_c.name) = ['failed: ' strrep(strrep(ME.message, newline, ' '), ',', ';')];
        fprintf('CASE %s FAILED: %s\n', ss_c.name, ME.message);
    end
    fprintf('TIMING: case %s %.1f s\n', ss_c.name, toc(ss_t0));
end
end

function chk(kind, label, msg)
% kind: PASS, FAIL (a check that should hold and does not), INFO
global SSCHK
SSCHK{end+1} = sprintf('%-4s %s: %s', kind, label, msg);
fprintf('CHECK %s\n', SSCHK{end});
end

function write_mods(cases)
for k = 1:numel(cases)
    fid = fopen([cases(k).name '.mod'], 'w');
    fprintf(fid, '// Written by make_fixtures.m from ss_cases.m; do not edit.\n@#include "common.inc"\n\nstoch_simul(%s);\n', cases(k).opts);
    fclose(fid);
end
% the generated mod files go to the repository folder of the model (OUT_DIR/<model>/)
d = fullfile(getenv('OUT_DIR'), getenv('MODEL'));
if ~exist(d, 'dir'), mkdir(d); end
for k = 1:numel(cases)
    copyfile([cases(k).name '.mod'], d);
end
end

function fid = open_fixture(file, what, cc)
if nargin < 3, cc = '#'; end
fid = fopen(file, 'w');
if what(end) ~= '.', what = [what '.']; end
fprintf(fid, '%s %s Written by make_fixtures.m; do not edit.\n', cc, what);
fprintf(fid, '%s Dynare %s, MATLAB %s, %s, %s\n', cc, dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
end

function wrow(fid, prefix, vals, pad)
% one CSV row: the strings of prefix, then the numbers of vals (%.17g), then pad empty fields
if nargin < 4, pad = 0; end
fprintf(fid, '%s', strjoin(prefix, ','));
if ~isempty(vals)
    fprintf(fid, [repmat(',%.17g', 1, numel(vals))], vals);
end
fprintf(fid, '%s\n', repmat(',', 1, pad));
end

function write_model(file, model, ref)
M = ref.M; oo = ref.oo; dr = oo.dr;
fid = open_fixture(file, sprintf(['%s: names and orderings, parameters (after the steady state computation: a steady_state_model block may change parameters), standard errors, covariance matrix of the shocks, the steady state oo_.dr.ys and the first-order eigenvalues. ' ...
    'Columns: quantity, name, name2, index, value. See README.md.'], model));
fprintf(fid, 'quantity,name,name2,index,value\n');
w = @(q, n, n2, idx, v) fprintf(fid, '%s,%s,%s,%d,%.17g\n', q, n, n2, idx, v);
for i = 1:M.endo_nbr
    w('endo_is_auxiliary', M.endo_names{i}, '', i, double(i > M.orig_endo_nbr));
end
for i = 1:M.exo_nbr
    w('exo', M.exo_names{i}, '', i, i);
end
cnt = {'endo_nbr', M.endo_nbr; 'orig_endo_nbr', M.orig_endo_nbr; 'exo_nbr', M.exo_nbr; 'nstatic', M.nstatic; 'npred', M.npred; 'nboth', M.nboth; 'nfwrd', M.nfwrd; ...
       'nspred', M.nspred; 'nsfwrd', M.nsfwrd; 'ndynamic', M.ndynamic; 'maximum_lag', M.maximum_lag; 'maximum_lead', M.maximum_lead};
for i = 1:size(cnt, 1)
    w('count', cnt{i, 1}, '', 0, cnt{i, 2});
end
for i = 1:M.endo_nbr
    w('order_var', M.endo_names{dr.order_var(i)}, '', i, dr.order_var(i));
end
sv = dr.order_var(M.nstatic + (1:M.nspred));   % the state variables (predetermined: purely backward and mixed) in decision-rule order, as declaration indices
for i = 1:numel(sv)
    w('state_var', M.endo_names{sv(i)}, '', i, sv(i));
end
for i = 1:M.param_nbr
    w('param', M.param_names{i}, '', 0, M.params(i));
end
for i = 1:M.exo_nbr
    w('stderr', M.exo_names{i}, '', 0, sqrt(M.Sigma_e(i, i)));
end
for i = 1:M.exo_nbr
    for j = 1:M.exo_nbr
        w('Sigma_e', M.exo_names{i}, M.exo_names{j}, 0, M.Sigma_e(i, j));
    end
end
for i = 1:M.endo_nbr
    w('steady_state', M.endo_names{i}, '', 0, dr.ys(i));
end
if isfield(dr, 'eigval')
    for i = 1:numel(dr.eigval)
        w('eigval_real', '', '', i, real(dr.eigval(i)));
        w('eigval_imag', '', '', i, imag(dr.eigval(i)));
    end
end
fclose(fid);
end

function tuples = col_tuples(field, ns, nx)
% the index tuples of the columns of a decision rule array (ns states, nx shocks); a tuple entry is an index
% into the state vector (1..ns) or, for the g_i arrays, into z = [states; shocks] (1..ns+nx)
% S = state, X = shock: letters give what each position of the tuple refers to
tuples = {};
switch field
  case 'ghx', for j = 1:ns, tuples{end+1} = {'S', j}; end
  case 'ghu', for j = 1:nx, tuples{end+1} = {'X', j}; end
  case 'ghxx', for j1 = 1:ns, for j2 = 1:ns, tuples{end+1} = {'S', j1, 'S', j2}; end, end
  case 'ghxu', for j1 = 1:ns, for k = 1:nx, tuples{end+1} = {'S', j1, 'X', k}; end, end
  case 'ghuu', for k1 = 1:nx, for k2 = 1:nx, tuples{end+1} = {'X', k1, 'X', k2}; end, end
  case 'ghxxx', for j1 = 1:ns, for j2 = 1:ns, for j3 = 1:ns, tuples{end+1} = {'S', j1, 'S', j2, 'S', j3}; end, end, end
  case 'ghxxu', for j1 = 1:ns, for j2 = 1:ns, for k = 1:nx, tuples{end+1} = {'S', j1, 'S', j2, 'X', k}; end, end, end
  case 'ghxuu', for j1 = 1:ns, for k1 = 1:nx, for k2 = 1:nx, tuples{end+1} = {'S', j1, 'X', k1, 'X', k2}; end, end, end
  case 'ghuuu', for k1 = 1:nx, for k2 = 1:nx, for k3 = 1:nx, tuples{end+1} = {'X', k1, 'X', k2, 'X', k3}; end, end, end
  case 'ghxss', for j = 1:ns, tuples{end+1} = {'S', j}; end
  case 'ghuss', for j = 1:nx, tuples{end+1} = {'X', j}; end
  case 'g_1', for j = 1:ns+nx, tuples{end+1} = {'Z', j}; end
  case 'g_2', for i1 = 1:ns+nx, for i2 = i1:ns+nx, tuples{end+1} = {'Z', i1, 'Z', i2}; end, end
  case 'g_3', for i1 = 1:ns+nx, for i2 = i1:ns+nx, for i3 = i2:ns+nx, tuples{end+1} = {'Z', i1, 'Z', i2, 'Z', i3}; end, end, end
  otherwise, tuples = {};   % ghs2, g_0: one column
end
end

function lab = tuple_label(t, snames, xnames)
parts = {};
for p = 1:2:numel(t)
    switch t{p}
      case 'S', parts{end+1} = snames{t{p+1}}; %#ok<AGROW>
      case 'X', parts{end+1} = xnames{t{p+1}}; %#ok<AGROW>
      case 'Z', zn = [snames(:); xnames(:)]; parts{end+1} = zn{t{p+1}}; %#ok<AGROW>
    end
end
lab = strjoin(parts, '*');
end

function write_dr(file, labfile, model, R)
fields = {'ghx', 'ghu', 'ghxx', 'ghxu', 'ghuu', 'ghs2', 'ghxxx', 'ghxxu', 'ghxuu', 'ghuuu', 'ghxss', 'ghuss', 'g_0', 'g_1', 'g_2', 'g_3'};
sel = {'a_o1', 'o1'; 'a_o2', 'o2'; 'a_o3', 'o3'; 'd_o2_kord', 'o2k'};
blocks = {};
ref = [];
for s = 1:size(sel, 1)
    if ~isfield(R, sel{s, 1}) || isempty(R.(sel{s, 1})), continue; end
    dr = R.(sel{s, 1}).oo.dr;
    if isempty(ref), ref = R.(sel{s, 1}); end
    for f = 1:numel(fields)
        if isfield(dr, fields{f}) && ~isempty(dr.(fields{f}))
            blocks(end+1, :) = {sel{s, 2}, fields{f}, dr.(fields{f})}; %#ok<AGROW>
        end
    end
end
M = ref.M; dr = ref.oo.dr;
K = max(cellfun(@(b) size(b, 2), blocks(:, 3)));
rows = M.endo_names(dr.order_var);
fid = open_fixture(file, sprintf(['%s: the decision rule arrays of oo_.dr as MATLAB stores them (rows in decision-rule order: the row name is the variable; columns c1, c2, ... as in the MATLAB array, see fixtures_%s_dr_labels.csv for what a column is; empty fields pad rows). ' ...
    'Cases: o1 = stoch_simul(order=1) (a_o1), o2 = order 2 (a_o2), o3 = order 3 (a_o3), o2k = order 2 with k_order_solver (d_o2_kord, fields g_0, g_1, g_2 of the k-order solver). ' ...
    'Fields: ghx ghu | ghxx ghxu ghuu ghs2 | ghxxx ghxxu ghxuu ghuuu ghxss ghuss | g_0 g_1 g_2 g_3 (folded, see README.md)'], model, model));
fprintf(fid, 'case,field,i,row,%s\n', strjoin(arrayfun(@(k) sprintf('c%d', k), 1:K, 'UniformOutput', false), ','));
for b = 1:size(blocks, 1)
    A = blocks{b, 3};
    for i = 1:size(A, 1)
        wrow(fid, {blocks{b, 1}, blocks{b, 2}, sprintf('%d', i), rows{i}}, A(i, :), K - size(A, 2));
    end
end
fclose(fid);
% labels of the columns
snames = M.endo_names(dr.order_var(M.nstatic + (1:M.nspred)));
xnames = M.exo_names;
ns = M.nspred; nx = M.exo_nbr;
fid = open_fixture(labfile, sprintf(['%s: what the columns of the decision rule arrays are. Columns: field, column (c<column>), kind-index pairs of the tuple (S = state variable number, in the decision-rule order of the states, ' ...
    'X = shock number, Z = element of z = [states; shocks]), label (names joined by *). Rows are always the endogenous variables in decision-rule order (fixtures_%s_model.csv, quantity order_var). ghs2, g_0: one column.'], model, model));
fprintf(fid, 'field,column,tuple,label\n');
for f = 1:numel(fields)
    if ~any(strcmp(blocks(:, 2), fields{f})), continue; end
    t = col_tuples(fields{f}, ns, nx);
    if isempty(t)
        fprintf(fid, '%s,1,,\n', fields{f});
        continue
    end
    for c = 1:numel(t)
        tt = t{c};
        ts = '';
        for p = 1:2:numel(tt), ts = [ts sprintf('%s%d ', tt{p}, tt{p+1})]; end %#ok<AGROW>
        fprintf(fid, '%s,%d,%s,%s\n', fields{f}, c, strtrim(ts), tuple_label(tt, snames, xnames));
    end
end
fclose(fid);
end

function write_moments(outdir, model, cases, R, orig, exo)
n = numel(orig);
fm = open_fixture(fullfile(outdir, sprintf('fixtures_%s_moments.csv', model)), sprintf(['%s: moments stored by stoch_simul, variables of var_list (all non-auxiliary endogenous, declaration order). Theoretical (periods=0: cases a_*, d_o1_ar8, d_o1_hp, d_o1_bp; the other d_* cases give the numbers of a_o1 and are not repeated, see checks) or simulated (periods=100, drop=30: b2_*, d_b2_*). ' ...
    'Columns: case, quantity, index, name, then one column per variable. Quantities: mean, skewness, kurtosis (excess), mean_correction (oo_.gamma_y{ar+3}, order 2 without pruning) = one row; ' ...
    'var, contemporaneous_correlation = n rows (name = row variable, columns = column variable), autocorr = n rows per lag (index = lag; row variable at t, column variable at t-lag). NaN where MATLAB gives NaN. See README.md.'], model));
fprintf(fm, 'case,quantity,index,name,%s\n', strjoin(orig, ','));
fd = open_fixture(fullfile(outdir, sprintf('fixtures_%s_decomp.csv', model)), sprintf(['%s: variance decompositions stored by stoch_simul. Columns: case, quantity, index, name (row variable), then one column per shock. ' ...
    'variance_decomposition (index 0): oo_.variance_decomposition in percent (theoretical when periods=0; simulated, one shock at a time, otherwise; rows sum to 100 only for the theoretical ones at order 1); conditional_variance_decomposition (index = horizon): oo_.conditional_variance_decomposition(:, h, :) as shares that sum to 1 (not percent). See README.md.'], model));
fprintf(fd, 'case,quantity,index,name,%s\n', strjoin(exo, ','));
for k = 1:numel(cases)
    c = cases(k);
    if ~ismember(c.kind, {'a', 'b', 'd'}) || ~isfield(R, c.name) || isempty(R.(c.name)), continue; end
    % option cases that only change the solver or what is printed give the moments of a_o1: not repeated
    if c.kind == 'd' && ~ismember(c.name, {'d_o1_ar8', 'd_o1_hp', 'd_o1_bp', 'd_b2_o1_hp', 'd_b2_o1_ohp', 'd_b2_o1_bp', 'd_b2_o2p_hp'}), continue; end
    oo = R.(c.name).oo; opt = R.(c.name).opt;
    cn = c.name;
    vec = @(q, v) wrow(fm, {cn, q, '0', ''}, v(:)');
    if isfield(oo, 'mean'), vec('mean', oo.mean); end
    if isfield(oo, 'skewness'), vec('skewness', oo.skewness); end
    if isfield(oo, 'kurtosis'), vec('kurtosis', oo.kurtosis); end
    if isfield(oo, 'gamma_y') && numel(oo.gamma_y) >= opt.ar + 3 && ~isempty(oo.gamma_y{opt.ar+3})
        vec('mean_correction', oo.gamma_y{opt.ar+3});
    end
    if isfield(oo, 'var')
        for i = 1:n, wrow(fm, {cn, 'var', '0', orig{i}}, oo.var(i, :)); end
    end
    if isfield(oo, 'contemporaneous_correlation')
        for i = 1:n, wrow(fm, {cn, 'contemporaneous_correlation', '0', orig{i}}, oo.contemporaneous_correlation(i, :)); end
    end
    if isfield(oo, 'autocorr')
        for l = 1:numel(oo.autocorr)
            for i = 1:n, wrow(fm, {cn, 'autocorr', sprintf('%d', l), orig{i}}, oo.autocorr{l}(i, :)); end
        end
    end
    if isfield(oo, 'variance_decomposition')
        for i = 1:n, wrow(fd, {cn, 'variance_decomposition', '0', orig{i}}, oo.variance_decomposition(i, :)); end
    end
    if isfield(oo, 'conditional_variance_decomposition')
        cv = oo.conditional_variance_decomposition;
        steps = opt.conditional_variance_decomposition;
        for h = 1:numel(steps)
            for i = 1:n
                wrow(fd, {cn, 'conditional_variance_decomposition', sprintf('%d', steps(h)), orig{i}}, squeeze(cv(i, h, :))');
            end
        end
    end
end
fclose(fm);
fclose(fd);
end

function write_paths(file, what, casecol, colnames, rows)
% rows: {case, matrix (periods x columns), periods}
fid = open_fixture(file, what);
fprintf(fid, '%s,period,%s\n', casecol, strjoin(colnames, ','));
for r = 1:size(rows, 1)
    Y = rows{r, 2};
    for t = 1:size(Y, 1)
        wrow(fid, {rows{r, 1}, sprintf('%d', rows{r, 3}(t))}, Y(t, :));
    end
end
fclose(fid);
end

function idx = irf_shock_indices(Rc)
M = Rc.M; opt = Rc.opt;
cs = get_lower_cholesky_covariance(M.Sigma_e, opt.add_tiny_number_to_cholesky);
idx = getIrfShocksIndx(M, opt);
idx = idx(arrayfun(@(i) cs(i, i) > 5e-7, idx));
end

function write_irfs(outdir, model, cases, R, orig, exo)
n = numel(orig);
fi = open_fixture(fullfile(outdir, sprintf('fixtures_%s_irf.csv', model)), sprintf(['%s: oo_.irfs of the cases c_*. One row per shock and period (period 1 = the period of the shock), one column per variable of var_list. ' ...
    'Order 1: deterministic. Order >= 2 (c_o2, c_o2p, c_o3, c_o3p, c_o2_rel, c_o2_shocks, c_o3p_rel): irf=20, replic=20, drop=20, the average of 20 simulated differences; the 20 draws of each shock are in fixtures_%s_irf_draws.csv. See README.md.'], model, model));
fprintf(fi, 'case,shock,period,%s\n', strjoin(orig, ','));
fs = open_fixture(fullfile(outdir, sprintf('fixtures_%s_irf_stat.csv', model)), sprintf(['%s: statistical IRF references: cases c_stat_*: stoch_simul(order=k, [pruning], irf=30, replic=1000) with the default drop=100; cases c_default_*: stoch_simul(order=k, pruning, irf=30) with the default replic=50 and drop=100. Rows: case, quantity (mean = oo_.irfs, se = Monte Carlo standard error of the mean over the replications = sqrt(sample variance/replic) of the differences y2-y1), shock, period, then one column per variable of var_list.'], model));
fprintf(fs, 'case,quantity,shock,period,%s\n', strjoin(orig, ','));
fe = open_fixture(fullfile(outdir, sprintf('fixtures_%s_irf_e1.csv', model)), sprintf('%s: the shock vector e1 added in the shock period of the IRF (argument e1 of irf.m: column i of the lower Cholesky factor of Sigma_e, divided by its i-th element and by 100 with relative_irf at order >= 2), one row per case and shock, and the arguments of irf.m.', model));
fprintf(fe, 'case,shock,long,drop,replic,iorder,%s\n', strjoin(exo, ','));
fdr = open_fixture(fullfile(outdir, sprintf('fixtures_%s_irf_draws.csv', model)), sprintf(['%s: the random shocks used by irf.m (argument ex1 after the Cholesky factor, (long+drop) x exo_nbr per replication) for the cases c_o2 .. c_o3p_rel with replic=20 and drop=20: one row per shock of the IRF, replication and period. ' ...
    'Other cases with the same draws are not repeated (see checks); a case with different draws is added.'], model));
fprintf(fdr, 'case,shock,replic,period,%s\n', strjoin(exo, ','));
ref_draws = [];
for k = 1:numel(cases)
    c = cases(k);
    if c.kind ~= 'c' || ~isfield(R, c.name) || isempty(R.(c.name)), continue; end
    Rc = R.(c.name); oo = Rc.oo;
    if ~isfield(oo, 'irfs'), chk('FAIL', ['irf ' c.name], 'oo_.irfs is missing'); continue; end
    idx = irf_shock_indices(Rc);
    calls = Rc.trace.calls;
    if numel(calls) ~= numel(idx), chk('FAIL', ['irf calls ' c.name], sprintf('%d calls of irf.m for %d shocks', numel(calls), numel(idx))); continue; end
    for q = 1:numel(idx)
        i = idx(q);
        Y = NaN(calls{q}.long, n);
        for j = 1:n
            fn = [orig{j} '_' exo{i}];
            if isfield(oo.irfs, fn), Y(:, j) = oo.irfs.(fn)(:); end
        end
        if startsWith(c.name, 'c_stat_') || startsWith(c.name, 'c_default_')
            replic = calls{q}.replic;
            mu = calls{q}.s1 / replic;
            vr = (calls{q}.s2 - replic * mu.^2) / (replic - 1);
            se = sqrt(max(vr, 0) / replic);
            chk('INFO', ['irf stat ' c.name ' ' exo{i}], sprintf('max |mean of differences - oo_.irfs| = %.3g', max(max(abs(mu(1:n, :)' - Y)))));
            for t = 1:size(Y, 1)
                wrow(fs, {c.name, 'mean', exo{i}, sprintf('%d', t)}, Y(t, :));
            end
            for t = 1:size(Y, 1)
                wrow(fs, {c.name, 'se', exo{i}, sprintf('%d', t)}, se(1:n, t)');
            end
        else
            for t = 1:size(Y, 1)
                wrow(fi, {c.name, exo{i}, sprintf('%d', t)}, Y(t, :));
            end
        end
        wrow(fe, {c.name, exo{i}, sprintf('%d', calls{q}.long), sprintf('%d', calls{q}.drop), sprintf('%d', calls{q}.replic), sprintf('%d', calls{q}.iorder)}, calls{q}.e1);
        if c.record_draws && ~isempty(calls{q}.draws)
            dd = cat(3, calls{q}.draws{:});    % (long+drop) x exo x replic
            key = sprintf('%d_%d', q, i);
            if isempty(ref_draws) || ~isfield(ref_draws, ['k' key]) || ~isequal(ref_draws.(['k' key]), dd)
                if isempty(ref_draws), ref_draws = struct(); end
                if ~isfield(ref_draws, ['k' key]), ref_draws.(['k' key]) = dd; end
                for j = 1:size(dd, 3)
                    for t = 1:size(dd, 1)
                        wrow(fdr, {c.name, exo{i}, sprintf('%d', j), sprintf('%d', t)}, dd(t, :, j));
                    end
                end
            end
        end
    end
end
fclose(fi); fclose(fs); fclose(fe); fclose(fdr);
end

function write_fields(file, model, cases, R)
flds = {'mean', 'var', 'gamma_y', 'autocorr', 'variance_decomposition', 'conditional_variance_decomposition', 'contemporaneous_correlation', 'skewness', 'kurtosis', 'endo_simul', 'exo_simul', 'irfs', 'SpectralDensity'};
drf = {'ghx', 'ghu', 'ghxx', 'ghxu', 'ghuu', 'ghs2', 'ghxxx', 'g_0', 'g_1', 'g_2', 'g_3'};
fid = open_fixture(file, sprintf('%s: which results stoch_simul leaves in oo_ (1) and in oo_.dr (dr.<field>), for each case', model));
fprintf(fid, 'case,field,present\n');
for k = 1:numel(cases)
    if ~isfield(R, cases(k).name) || isempty(R.(cases(k).name)), continue; end
    if ~ismember(cases(k).kind, {'a', 'd'}) && ~ismember(cases(k).name, {'b2_o1', 'b2_o2p', 'c_o1', 'c_o2p'}), continue; end
    oo = R.(cases(k).name).oo;
    for f = flds
        fprintf(fid, '%s,%s,%d\n', cases(k).name, f{1}, isfield(oo, f{1}));
    end
    for f = drf
        fprintf(fid, '%s,dr.%s,%d\n', cases(k).name, f{1}, isfield(oo.dr, f{1}) && ~isempty(oo.dr.(f{1})));
    end
end
fclose(fid);
end

%% ---------------------------------------------------------------------------------------------
function run_checks(outdir, model, cases, R, ref, shocks, ys_path)
global SSCHK
has = @(nm) isfield(R, nm) && ~isempty(R.(nm));
tol = 1e-10;
M = ref.M;
ns = M.nspred; nx = M.exo_nbr; n = M.endo_nbr;
%% 1. order-1 decision rule: the same in all runs
try
if has('a_o1')
    d1 = R.a_o1.oo.dr;
    for k = 1:numel(cases)
        nm = cases(k).name;
        if ~has(nm) || strcmp(nm, 'a_o1'), continue; end
        dd = R.(nm).oo.dr;
        if ~isfield(dd, 'ghx'), continue; end
        e = max([maxabs(dd.ghx - d1.ghx), maxabs(dd.ghu - d1.ghu), maxabs(dd.ys - d1.ys)]);
        if any(strcmp(nm, {'d_o1_cr', 'd_o1_lr', 'd_o1_aim'})) || contains(nm, 'loglinear')
            chk('INFO', ['order-1 dr of ' nm ' (other solver or loglinear) vs a_o1'], sprintf('max abs diff of ghx, ghu, ys = %.3g', e));
        elseif e <= tol
            chk('PASS', ['order-1 dr of ' nm ' = a_o1'], sprintf('max abs diff %.3g', e));
        else
            chk('FAIL', ['order-1 dr of ' nm ' vs a_o1'], sprintf('max abs diff %.3g', e));
        end
    end
end
catch ME
    chk('FAIL', 'section 1', [ME.message ' (' ME.stack(1).name ' line ' num2str(ME.stack(1).line) ')']);
end
%% 2. pruning does not change the decision rules
try
for pr = {'a_o2', 'a_o2p'; 'a_o3', 'a_o3p'}'
    if has(pr{1}) && has(pr{2})
        e = dr_diff(R.(pr{1}).oo.dr, R.(pr{2}).oo.dr);
        if e <= tol, chk('PASS', ['dr of ' pr{2} ' = dr of ' pr{1}], sprintf('max abs diff over all ghx*/g_* fields %.3g', e));
        else, chk('FAIL', ['dr of ' pr{2} ' vs ' pr{1}], sprintf('max abs diff %.3g', e)); end
    end
end
catch ME
    chk('FAIL', 'section 2', [ME.message ' (' ME.stack(1).name ' line ' num2str(ME.stack(1).line) ')']);
end
%% 3. k_order_solver at order 2, and the order-2 part of the order-3 solution
try
if has('a_o2') && has('d_o2_kord')
    e = dr_diff(R.a_o2.oo.dr, R.d_o2_kord.oo.dr);
    chk('INFO', 'dr of d_o2_kord (k_order_solver, order 2) vs a_o2 (default solver)', sprintf('max abs diff over the fields both have (ghx, ghu, ghxx, ghxu, ghuu, ghs2) %.3g', e));
end
if has('a_o2') && has('a_o3')
    e = dr_diff(R.a_o2.oo.dr, R.a_o3.oo.dr);
    chk('INFO', 'dr of a_o3 vs a_o2 (second-order terms)', sprintf('max abs diff over ghx, ghu, ghxx, ghxu, ghuu, ghs2: %.3g (ghs2 may differ at order 3: the third-order solution includes the variance terms)', e));
end
catch ME
    chk('FAIL', 'section 3', [ME.message ' (' ME.stack(1).name ' line ' num2str(ME.stack(1).line) ')']);
end
%% 4. layout of the g_i arrays against the ghxx... arrays (random point)
try
rng(7, 'twister');
for nm = {'a_o3', 'd_o2_kord'}
    if ~has(nm{1}), continue; end
    dr = R.(nm{1}).oo.dr;
    if ~isfield(dr, 'g_2'), continue; end
    ordr = R.(nm{1}).opt.order;
    yh = 0.1 * randn(ns, 1); u = 0.1 * randn(nx, 1);
    yg = eval_g(dr, yh, u, ordr);
    if isfield(dr, 'ghxx')
        yp = eval_gh(dr, yh, u, ordr);
        chk(passfail(maxabs(yg - yp) <= 1e-12), ['layout of g_i vs gh*** (' nm{1} ')'], sprintf('max abs diff of the polynomials built from g_0..g_%d (folded, multiplicities as in the manual) and from ghx, ghu, ghxx, ..., ghs2, ghxss, ghuss (unfolded, simult_ formulas): %.3g', ordr, maxabs(yg - yp)));
    end
    chk('INFO', ['g_1 vs [ghx ghu] (' nm{1} ')'], sprintf('max abs diff %.3g', maxabs(dr.g_1 - [dr.ghx dr.ghu])));
    if isfield(dr, 'ghxss')
        chk('INFO', ['g_1 vs [ghx+ghxss/2 ghu+ghuss/2] (' nm{1} ')'], sprintf('max abs diff %.3g', maxabs(dr.g_1 - [dr.ghx + dr.ghxss/2, dr.ghu + dr.ghuss/2])));
    end
    chk('INFO', ['g_0 vs ghs2/2 (' nm{1} ')'], sprintf('max abs diff %.3g', maxabs(dr.g_0(:) - dr.ghs2(:)/2)));
end
catch ME
    chk('FAIL', 'section 4', [ME.message ' (' ME.stack(1).name ' line ' num2str(ME.stack(1).line) ')']);
end
%% 5. simult_ with oo_.exo_simul reproduces oo_.endo_simul (stoch_simul with periods)
try
for tag = {'o1', 'o2', 'o2p', 'o3', 'o3p'}
    nm = ['b2_' tag{1}];
    if ~has(nm), continue; end
    Rb = R.(nm);
    yy = simult_(Rb.M, Rb.opt, Rb.oo.dr.ys, Rb.oo.dr, Rb.oo.exo_simul, Rb.opt.order);
    e = maxabs(yy(:, 2:end) - Rb.oo.endo_simul);
    chk(passfail(e <= 1e-12 || isnan(e)), ['simult_(exo_simul) = endo_simul (' nm ')'], sprintf('max abs diff %.3g', e));
    e2 = maxabs(Rb.oo.exo_simul - R.b2_o1.oo.exo_simul);
    if strcmp(nm, 'b2_o1'), continue; end
    chk('INFO', ['exo_simul of ' nm ' vs b2_o1'], sprintf('max abs diff %.3g (0 = the seed is reset to the same default at each dynare run)', e2));
end
for nm = {'d_b2_o1_hp', 'd_b2_o1_ohp', 'd_b2_o1_bp'}
    if has(nm{1}) && has('b2_o1')
        chk('INFO', ['exo_simul and endo_simul of ' nm{1} ' vs b2_o1 (the filter only changes the moments)'], sprintf('max abs diff %.3g, %.3g', maxabs(R.(nm{1}).oo.exo_simul - R.b2_o1.oo.exo_simul), maxabs(R.(nm{1}).oo.endo_simul - R.b2_o1.oo.endo_simul)));
    end
end
if has('d_b2_o2p_hp') && has('b2_o2p')
    chk('INFO', 'exo_simul and endo_simul of d_b2_o2p_hp vs b2_o2p', sprintf('max abs diff %.3g, %.3g', maxabs(R.d_b2_o2p_hp.oo.exo_simul - R.b2_o2p.oo.exo_simul), maxabs(R.d_b2_o2p_hp.oo.endo_simul - R.b2_o2p.oo.endo_simul)));
end
if has('b2_o1')
    Rb = R.b2_o1;
    s0 = RandStream('mt19937ar', 'Seed', 0);
    Sg = Rb.M.Sigma_e; iv = setdiff(1:Rb.M.exo_nbr, find(diag(Sg) == 0));
    ex = zeros(100, Rb.M.exo_nbr);
    ex(:, iv) = transpose(randn(s0, numel(iv), 100)) * chol(Sg(iv, iv));
    chk('INFO', 'exo_simul = transpose(randn(nxs,periods))*chol(Sigma_e) with mt19937ar seed 0', sprintf('max abs diff %.3g (0 = Dynare''s default stream is exactly this; the Julia side cannot reproduce MATLAB draws: replay exo_simul from the file)', maxabs(ex - Rb.oo.exo_simul)));
end
catch ME
    chk('FAIL', 'section 5', [ME.message ' (' ME.stack(1).name ' line ' num2str(ME.stack(1).line) ')']);
end
%% 6. zero shocks: the stochastic steady state; closed form for the pruned systems
try
zs = zeros(1000, nx);
for tag = {'o1', 'o2', 'o2p', 'o3', 'o3p'}
    nm = ['a_' tag{1}];
    if ~has(nm), continue; end
    Ra = R.(nm);
    dr = Ra.oo.dr;
    yy = simult_(Ra.M, Ra.opt, dr.ys(:), dr, zs, Ra.opt.order);
    last = yy(:, end);
    chg = maxabs(yy(:, end) - yy(:, end-1));
    if strcmp(tag{1}, 'o1')
        chk(passfail(maxabs(yy - dr.ys(:)) <= 1e-12), 'order 1, zero shocks stays at the steady state', sprintf('max abs deviation %.3g', maxabs(yy - dr.ys(:))));
    else
        ordv = dr.order_var; sp = Ra.M.nstatic + (1:Ra.M.nspred);
        x2 = (eye(Ra.M.nspred) - dr.ghx(sp, :)) \ (0.5 * dr.ghs2(sp));
        yc = zeros(Ra.M.endo_nbr, 1);
        yc(ordv) = dr.ys(ordv) + dr.ghx * x2 + 0.5 * dr.ghs2;
        if endsWith(tag{1}, 'p')
            chk(passfail(maxabs(last - yc) <= 1e-10), ['pruned, ' nm ': zero shocks converge to the closed form ys + ghx*x2 + ghs2/2, x2 = (I-ghx_s)^-1 ghs2_s/2'], sprintf('max abs diff %.3g after 1000 periods (last change %.3g)', maxabs(last - yc), chg));
        else
            chk('INFO', ['no pruning, ' nm ': zero shocks, 1000 periods from the steady state'], sprintf('last change %.3g; max abs diff to the pruned closed form %.3g', chg, maxabs(last - yc)));
        end
    end
end
catch ME
    chk('FAIL', 'section 6', [ME.message ' (' ME.stack(1).name ' line ' num2str(ME.stack(1).line) ')']);
end
%% 7. IRF replay from the draws read back from the CSV file
try
dfile = fullfile(outdir, sprintf('fixtures_%s_irf_draws.csv', model));
efile = fullfile(outdir, sprintf('fixtures_%s_irf_e1.csv', model));
if exist(dfile, 'file')
    Td = readtable(dfile, 'CommentStyle', '#', 'TextType', 'string', 'VariableNamingRule', 'preserve');
    Te = readtable(efile, 'CommentStyle', '#', 'TextType', 'string', 'VariableNamingRule', 'preserve');
    for k = 1:numel(cases)
        c = cases(k);
        if c.kind ~= 'c' || ~c.record_draws || ~has(c.name), continue; end
        Rc = R.(c.name);
        idx = irf_shock_indices(Rc);
        M2 = Rc.M; exn = M2.exo_names;
        worst = 0; ok = true;
        for q = 1:numel(idx)
            i = idx(q);
            sel = Te.('case') == c.name & Te.shock == exn{i};
            long = Te.long(sel); drop = Te.drop(sel); replic = Te.replic(sel);
            e1 = table2array(Te(sel, exn))';
            dsel = Td.shock == exn{i};
            % draws of this case, else of the first case with draws
            cs_ = unique(Td.('case')(dsel), 'stable');
            if any(cs_ == c.name), dcase = c.name; else, dcase = cs_(1); end
            Dd = Td(Td.('case') == dcase & Td.shock == exn{i}, :);
            y = 0;
            temps = repmat(Rc.oo.dr.ys, 1, M2.maximum_lag);
            for j = 1:replic
                Dj = table2array(Dd(Dd.replic == j, exn));   % (long+drop) x exo, in period order
                ex1 = Dj; ex2 = Dj; ex2(drop+1, :) = ex2(drop+1, :) + e1';
                y1 = simult_(M2, Rc.opt, temps, Rc.oo.dr, ex1, Rc.opt.order);
                y2 = simult_(M2, Rc.opt, temps, Rc.oo.dr, ex2, Rc.opt.order);
                y = y + (y2(:, M2.maximum_lag+drop+1:end) - y1(:, M2.maximum_lag+drop+1:end));
            end
            y = y / replic;
            for j = 1:M2.orig_endo_nbr
                fn = [M2.endo_names{j} '_' exn{i}];
                worst = max(worst, maxabs(y(j, :)' - Rc.oo.irfs.(fn)(:)));
            end
            cs2 = get_lower_cholesky_covariance(M2.Sigma_e, Rc.opt.add_tiny_number_to_cholesky);
            if Rc.opt.relative_irf, ee = cs2(:, i) / cs2(i, i) / 100; else, ee = cs2(:, i); end
            if maxabs(ee - e1) > 1e-15, ok = false; end
        end
        chk(passfail(worst <= 1e-12 && ok), ['IRF of ' c.name ' replayed from the CSV draws and e1'], sprintf('max abs diff to oo_.irfs %.3g; e1 equals the (scaled) Cholesky column: %d', worst, ok));
    end
end
catch ME
    chk('FAIL', 'section 7', [ME.message ' (' ME.stack(1).name ' line ' num2str(ME.stack(1).line) ')']);
end
%% 8. draws equal across cases
try
refname = '';
for k = 1:numel(cases)
    c = cases(k);
    if c.kind ~= 'c' || ~c.record_draws || ~has(c.name), continue; end
    cl = R.(c.name).trace.calls;
    if isempty(refname)
        refname = c.name; refcalls = cl; continue
    end
    same = true;
    for q = 1:min(numel(cl), numel(refcalls))
        same = same && isequal(cl{q}.draws, refcalls{q}.draws);
    end
    chk('INFO', ['draws of irf.m in ' c.name ' identical to those of ' refname ' (for the shocks both compute)'], sprintf('%d (calls %d vs %d)', same, numel(cl), numel(refcalls)));
end
catch ME
    chk('FAIL', 'section 8', [ME.message ' (' ME.stack(1).name ' line ' num2str(ME.stack(1).line) ')']);
end
%% 9. order-1 IRFs against the recursion with ghx, ghu
try
for nm = {'c_o1', 'c_o1_rel', 'c_o1_shocks'}
    if ~has(nm{1}), continue; end
    Rc = R.(nm{1}); dr = Rc.oo.dr; M2 = Rc.M;
    cs = get_lower_cholesky_covariance(M2.Sigma_e, Rc.opt.add_tiny_number_to_cholesky);
    idx = irf_shock_indices(Rc);
    st = dr.order_var(M2.nstatic + (1:M2.nspred));
    worst = 0; scale = 0;
    for i = idx
        long = Rc.opt.irf;
        yv = zeros(M2.endo_nbr, long);
        yv(dr.order_var, 1) = dr.ghu * cs(:, i);
        for t = 2:long
            yv(dr.order_var, t) = dr.ghx * yv(st, t-1);
        end
        if Rc.opt.relative_irf, yv = 100 * yv / cs(i, i); end
        for j = 1:M2.orig_endo_nbr
            worst = max(worst, maxabs(yv(j, :)' - Rc.oo.irfs.([M2.endo_names{j} '_' M2.exo_names{i}])(:)));
            scale = max(scale, maxabs(yv(j, :)));
        end
    end
    chk(passfail(worst <= 1e-12 * max(1, scale)), ['order-1 IRF of ' nm{1} ' = recursion with ghx, ghu (relative_irf: times 100/cs(i,i))'], sprintf('max abs diff %.3g (largest value %.3g)', worst, scale));
end
if has('c_o1') && has('c_o1_rel')
    Rc = R.c_o1; cs = get_lower_cholesky_covariance(Rc.M.Sigma_e, Rc.opt.add_tiny_number_to_cholesky);
    worst = 0;
    for i = 1:Rc.M.exo_nbr
        for j = 1:Rc.M.orig_endo_nbr
            fn = [Rc.M.endo_names{j} '_' Rc.M.exo_names{i}];
            worst = max(worst, maxabs(100 * Rc.oo.irfs.(fn) / cs(i, i) - R.c_o1_rel.oo.irfs.(fn)));
        end
    end
    chk(passfail(worst <= 1e-12), 'c_o1_rel = 100*c_o1/cs(i,i)', sprintf('max abs diff %.3g', worst));
end
if has('c_o1') && has('c_o1_shocks')
    f = fieldnames(R.c_o1_shocks.oo.irfs);
    worst = 0;
    for j = 1:numel(f), worst = max(worst, maxabs(R.c_o1_shocks.oo.irfs.(f{j}) - R.c_o1.oo.irfs.(f{j}))); end
    chk(passfail(worst <= 1e-15 && numel(f) == R.c_o1.M.orig_endo_nbr), 'c_o1_shocks (irf_shocks=(e)): only the series to the first shock, equal to those of c_o1', sprintf('%d series, max abs diff %.3g; c_o1 has %d series', numel(f), worst, numel(fieldnames(R.c_o1.oo.irfs))));
end
catch ME
    chk('FAIL', 'section 9', [ME.message ' (' ME.stack(1).name ' line ' num2str(ME.stack(1).line) ')']);
end
%% 10. variance decompositions sum to 100; conditional ones
try
for nm = {'a_o1', 'a_o2', 'a_o2p', 'b2_o1', 'b2_o2p'}
    if has(nm{1}) && isfield(R.(nm{1}).oo, 'variance_decomposition')
        s = sum(R.(nm{1}).oo.variance_decomposition, 2);
        chk('INFO', ['row sums of the variance decomposition of ' nm{1}], sprintf('min %.10g max %.10g', min(s), max(s)));
    end
end
for nm = {'a_o1', 'a_o2', 'a_o2p'}
    if has(nm{1}) && isfield(R.(nm{1}).oo, 'conditional_variance_decomposition')
        cv = R.(nm{1}).oo.conditional_variance_decomposition;
        chk('INFO', ['conditional variance decomposition of ' nm{1}], sprintf('size %s; sum over shocks: min %.10g max %.10g (units of the stored array)', mat2str(size(cv)), min(min(sum(cv, 3))), max(max(sum(cv, 3)))));
    end
end
catch ME
    chk('FAIL', 'section 10', [ME.message ' (' ME.stack(1).name ' line ' num2str(ME.stack(1).line) ')']);
end
%% 11. theoretical moments against a long simulation (INFO)
try
Tlong = 400000;
for tag = {'o1', 'o2p', 'o3p'}
    nm = ['a_' tag{1}];
    if ~has(nm) || ~isfield(R.(nm).oo, 'mean'), continue; end
    Ra = R.(nm); dr = Ra.oo.dr;
    st = RandStream('mt19937ar', 'Seed', 99);
    Sg = Ra.M.Sigma_e; iv = setdiff(1:nx, find(diag(Sg) == 0));
    ex = zeros(Tlong, nx);
    ex(:, iv) = transpose(randn(st, numel(iv), Tlong)) * chol(Sg(iv, iv));
    t0 = tic;
    yy = simult_(Ra.M, Ra.opt, dr.ys(:), dr, ex, Ra.opt.order);
    yy = yy(1:Ra.M.orig_endo_nbr, 1001:end)';
    mu = mean(yy)'; v = var(yy)';
    thm = Ra.oo.mean(:); thv = diag(Ra.oo.var);
    ok = thv > 1e-14;
    sdv = sqrt(thv);
    chk('INFO', ['theoretical moments of ' nm ' vs a simulation of ' num2str(Tlong) ' periods (' sprintf('%.0f s', toc(t0)) ')'], ...
        sprintf('max |mean diff|/std %.3g, max relative variance diff %.3g, max relative std diff %.3g (sampling error of the order of 1%% for persistent variables)', max(abs(mu(ok) - thm(ok)) ./ sdv(ok)), max(abs(v(ok) - thv(ok)) ./ thv(ok)), max(abs(sqrt(v(ok)) - sdv(ok)) ./ sdv(ok))));
end
catch ME
    chk('FAIL', 'section 11', [ME.message ' (' ME.stack(1).name ' line ' num2str(ME.stack(1).line) ')']);
end
%% 12. moments in the options runs
try
if has('a_o1') && has('d_o1_ar8')
    chk('INFO', 'd_o1_ar8: autocorr cells and a_o1 autocorr 1..5 equal', sprintf('numel(autocorr) = %d vs %d; max abs diff lags 1..5 = %.3g', numel(R.d_o1_ar8.oo.autocorr), numel(R.a_o1.oo.autocorr), max(cellfun(@(a, b) maxabs(a - b), R.d_o1_ar8.oo.autocorr(1:5), R.a_o1.oo.autocorr))));
end
catch ME
    chk('FAIL', 'section 12', [ME.message ' (' ME.stack(1).name ' line ' num2str(ME.stack(1).line) ')']);
end
end

function s = ss_where(ME)
s = ME.message;
if ~isempty(ME.stack), s = [s ' (' ME.stack(1).name ' line ' num2str(ME.stack(1).line) ')']; end
end

function s = passfail(b)
if b, s = 'PASS'; else, s = 'FAIL'; end
end

function m = maxabs(A)
m = max(abs(A(:)));
if isempty(m), m = 0; end
end

function e = dr_diff(a, b)
% max abs difference over the decision rule fields both have (and both non-empty)
f = {'ghx', 'ghu', 'ghxx', 'ghxu', 'ghuu', 'ghs2', 'ghxxx', 'ghxxu', 'ghxuu', 'ghuuu', 'ghxss', 'ghuss', 'g_0', 'g_1', 'g_2', 'g_3'};
e = 0;
for i = 1:numel(f)
    if isfield(a, f{i}) && isfield(b, f{i}) && ~isempty(a.(f{i})) && ~isempty(b.(f{i}))
        e = max(e, maxabs(a.(f{i}) - b.(f{i})));
    end
end
end

function y = eval_g(dr, yh, u, order)
% the polynomial of the manual (third-order approximation): y - ys = G0 + G1 z + G2 (z (x) z) + G3 (z (x) z (x) z),
% G2 and G3 stored folded (non-decreasing index tuples, lexicographic order); a stored element stands for
% 1 (all indices equal), 2, 3 or 6 elements of the unfolded array: multiplicity = number of distinct
% permutations of the tuple. Rows in decision-rule order.
z = [yh; u]; nz = numel(z);
y = dr.g_0(:) + dr.g_1 * z;
c = 0;
for i1 = 1:nz
    for i2 = i1:nz
        c = c + 1;
        y = y + (1 + (i1 ~= i2)) * dr.g_2(:, c) * z(i1) * z(i2);
    end
end
if order >= 3
    c = 0;
    for i1 = 1:nz
        for i2 = i1:nz
            for i3 = i2:nz
                c = c + 1;
                t = [i1 i2 i3];
                mult = factorial(3) / prod(factorial(histcounts(t, 0.5:1:nz+0.5)));
                y = y + mult * dr.g_3(:, c) * z(i1) * z(i2) * z(i3);
            end
        end
    end
end
end

function y = eval_gh(dr, yh, u, order)
% the same polynomial from ghx, ghu, ... as simult_.m (order 3) / the manual (order 2) writes it
y = dr.ghx * yh + dr.ghu * u + 0.5 * (dr.ghxx * kron(yh, yh) + dr.ghuu * kron(u, u) + 2 * dr.ghxu * kron(yh, u) + dr.ghs2);
if order >= 3
    y = y + (1/6) * (dr.ghxxx * kron(kron(yh, yh), yh) + dr.ghuuu * kron(kron(u, u), u) + 3 * (dr.ghxxu * kron(kron(yh, yh), u) + dr.ghxuu * kron(kron(yh, u), u) + dr.ghxss * yh + dr.ghuss * u));
end
end
