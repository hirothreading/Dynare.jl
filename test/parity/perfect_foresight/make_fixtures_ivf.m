% make_fixtures_ivf.m -- MATLAB Dynare 7.2 reference fixtures for initval_file followed by
% perfect_foresight_setup / perfect_foresight_solver (README.md, section "initval_file cases").
% Run through run_matlab.sh:
%   ./run_matlab.sh make_fixtures_ivf
% It writes new files only (the fixtures of make_fixtures.m and make_fixtures_p4.m are not
% touched): cases_ivf.csv, setup_ivf.csv, paths_ivf.csv, the two data files variants/ivf_data.csv
% and variants/ivf_data_dates.csv (and variants/ivf_data_missing.csv), and the .mod of every case
% in variants/.
%
% The data files are built here from the steady state of pf_rbc.mod (A = 1): 30 observations,
% endogenous variable i at period t = ss_i*(1 + 0.01*i*cos(0.5*t)) (a and b, whose steady state is
% 0: 0.001*sin(0.3*i*t)), e = 0.001*sin(0.7*t), u = 0, A = 1 + 0.002*cos(t).
% For every case: cases_ivf.csv (status, message, oo_.deterministic_simulation, options_.periods
% after the run), setup_ivf.csv (oo_.endo_simul and oo_.exo_simul right after
% perfect_foresight_setup: the same .mod without the solver call), paths_ivf.csv (oo_.endo_simul
% after perfect_foresight_solver).
% A function, not a script: dynare evaluates the driver in the base workspace, where the variables
% of a script would shadow functions (a variable `dates` broke the dates() calls of the driver).

function make_fixtures_ivf()
addpath(pwd);
outdir = getenv('OUT_DIR');
if isempty(outdir), outdir = pwd; end
if ~exist(fullfile(outdir, 'variants'), 'dir'), mkdir(fullfile(outdir, 'variants')); end
global M_ oo_ options_

machine = sprintf('%s, %s, MATLAB %s', 'Apple M4 arm64', computer, version);
hdr = {sprintf('# MATLAB Dynare 7.2 reference fixtures for perfect foresight (initval_file); machine: %s', machine), ...
       '# written by make_fixtures_ivf.m; see README.md (initval_file cases) for the tolerances'};

BASE = fileread('pf_rbc.mod');
pre = sprintf('\ninitval;\nA = 1;\nend;\nsteady;\n');

% the data files, from the steady state
fid = fopen('ivf_ss.mod', 'w'); fprintf(fid, '%s', [BASE pre]); fclose(fid);
r = run_case('ivf_ss');
assert(strcmp(r.status, 'ok'), 'the steady state of pf_rbc.mod failed: %s', r.msg);
ss = oo_.steady_state;
names = [M_.endo_names(:)' M_.exo_names(:)'];
nobs = 30;
t = (1:nobs)';
D = zeros(nobs, numel(names));
for i = 1:M_.endo_nbr
    if abs(ss(i)) > 0
        D(:, i) = ss(i) * (1 + 0.01 * i * cos(0.5 * t));
    else
        D(:, i) = 0.001 * sin(0.3 * i * t);
    end
end
D(:, M_.endo_nbr + find(strcmp(M_.exo_names, 'e'))) = 0.001 * sin(0.7 * t);
D(:, M_.endo_nbr + find(strcmp(M_.exo_names, 'u'))) = 0;
D(:, M_.endo_nbr + find(strcmp(M_.exo_names, 'A'))) = 1 + 0.002 * cos(t);
write_data('ivf_data.csv', names, D, {});
qdates = arrayfun(@(k) sprintf('%dQ%d', 2000 + floor((k - 1) / 4), mod(k - 1, 4) + 1), t, 'UniformOutput', false);
write_data('ivf_data_dates.csv', names, D, qdates);
keep = ~strcmp(names, 'h');
write_data('ivf_data_missing.csv', names(keep), D(:, keep), {});
for f = {'ivf_data.csv', 'ivf_data_dates.csv', 'ivf_data_missing.csv'}
    copyfile(f{1}, fullfile(outdir, 'variants', f{1}));
end

solve = sprintf('perfect_foresight_solver;\n');
ivf = @(o) sprintf('initval_file(%s);\n', o);
setup = @(o) sprintf('perfect_foresight_setup(%s);\n', o);
shock = sprintf('shocks;\nvar e;\nperiods 2;\nvalues 0.05;\nend;\n');
hist = sprintf('histval;\nk(0) = %.17g;\nend;\n', 0.95 * ss(strcmp(M_.endo_names, 'k')));
% id, statements after `initval; A = 1; end; steady;`
rows = {
 'v01_datafile',                    [ivf('datafile=''ivf_data.csv''') setup('periods=20') solve]
 'v02_first_obs',                   [ivf('datafile=''ivf_data.csv'', first_obs=3') setup('periods=20') solve]
 'v03_first_last_obs_no_periods',   [ivf('datafile=''ivf_data.csv'', first_obs=3, last_obs=25') 'perfect_foresight_setup;' newline solve]
 'v04_simulation_periods',          [ivf('datafile=''ivf_data.csv'', first_simulation_period=4, last_simulation_period=20') 'perfect_foresight_setup;' newline solve]
 'v05_first_last_obs_nobs',         [ivf('datafile=''ivf_data.csv'', first_obs=2, last_obs=12, nobs=11') 'perfect_foresight_setup;' newline solve]
 'v06_last_obs_only',               [ivf('datafile=''ivf_data.csv'', last_obs=22') setup('periods=15') solve]
 'v07_last_simulation_period',      [ivf('datafile=''ivf_data.csv'', first_obs=2, last_simulation_period=18') 'perfect_foresight_setup;' newline solve]
 'v08_dates',                       [ivf('datafile=''ivf_data_dates.csv'', first_obs=2000Q3, last_obs=2005Q4') 'perfect_foresight_setup;' newline solve]
 'v09_dates_simulation_periods',    [ivf('datafile=''ivf_data_dates.csv'', first_simulation_period=2000Q3, last_simulation_period=2004Q4') 'perfect_foresight_setup;' newline solve]
 'v10_filename',                    [ivf('filename=''ivf_data.csv''') setup('periods=20') solve]
 'v11_shocks_on_top',               [shock ivf('datafile=''ivf_data.csv''') setup('periods=20') solve]
 'v12_histval',                     [hist ivf('datafile=''ivf_data.csv''') setup('periods=20') solve]
 'v13_periods_from_file',           [ivf('datafile=''ivf_data.csv''') 'perfect_foresight_setup;' newline solve]
 'v20_err_nobs_only',               [ivf('datafile=''ivf_data.csv'', nobs=10') setup('periods=5') solve]
 'v21_err_first_obs_nobs',          [ivf('datafile=''ivf_data.csv'', first_obs=2, nobs=10') setup('periods=5') solve]
 'v22_err_inconsistent_nobs',       [ivf('datafile=''ivf_data.csv'', first_obs=2, last_obs=12, nobs=5') setup('periods=5') solve]
 'v23_err_first_obs_too_large',     [ivf('datafile=''ivf_data.csv'', first_obs=40') setup('periods=5') solve]
 'v24_err_last_obs_too_large',      [ivf('datafile=''ivf_data.csv'', last_obs=40') setup('periods=5') solve]
 'v25_err_last_simulation_period',  [ivf('datafile=''ivf_data.csv'', last_simulation_period=30') setup('periods=5') solve]
 'v26_err_missing_variable',        [ivf('datafile=''ivf_data_missing.csv''') setup('periods=5') solve]
 'v27_err_inconsistent_first_sim',  [ivf('datafile=''ivf_data.csv'', first_obs=2, first_simulation_period=5') setup('periods=5') solve]
 'v28_err_no_file',                 [ivf('datafile=''ivf_nofile''') setup('periods=5') solve]
};

CASES = {}; SETUP = {}; PATHS = {};
for ic = 1:size(rows, 1)
    id = rows{ic, 1};
    text = [BASE pre rows{ic, 2}];
    fid = fopen(fullfile(outdir, 'variants', [id '.mod']), 'w'); fprintf(fid, '%s', text); fclose(fid);
    fid = fopen([id '.mod'], 'w'); fprintf(fid, '%s', text); fclose(fid);
    % state right after perfect_foresight_setup: the same file without the solver call
    st = regexprep(text, '^(perfect_foresight_solver(\([^)]*\))?;)[ \t]*$', '', 'lineanchors');
    sname = [id '_setup'];
    fid = fopen([sname '.mod'], 'w'); fprintf(fid, '%s', st); fclose(fid);
    rs = run_case(sname);
    if strcmp(rs.status, 'ok') && isfield(oo_, 'endo_simul') && ~isempty(oo_.endo_simul)
        for iv = 1:M_.endo_nbr
            for c = 1:size(oo_.endo_simul, 2)
                SETUP(end+1, :) = {id, 'endo', M_.endo_names{iv}, c, oo_.endo_simul(iv, c)}; %#ok<SAGROW>
            end
        end
        for ix = 1:M_.exo_nbr
            for c = 1:size(oo_.exo_simul, 1)
                SETUP(end+1, :) = {id, 'exo', M_.exo_names{ix}, c, oo_.exo_simul(c, ix)}; %#ok<SAGROW>
            end
        end
    end
    r = run_case(id);
    fprintf('CASE %s: %s %s\n', id, r.status, r.msg);
    ds = struct('status', NaN, 'error', NaN, 'iter', NaN, 'hom_iter', NaN);
    if isstruct(oo_) && isfield(oo_, 'deterministic_simulation') && isstruct(oo_.deterministic_simulation)
        d = oo_.deterministic_simulation;
        if isfield(d, 'status'), ds.status = double(d.status); end
        if isfield(d, 'error') && ~isempty(d.error), ds.error = d.error(1); end
        if isfield(d, 'iterations') && ~isempty(d.iterations), ds.iter = double(d.iterations(1)); end
        if isfield(d, 'homotopy_iterations') && ~isempty(d.homotopy_iterations), ds.hom_iter = d.homotopy_iterations; end
    end
    periods = NaN; T = NaN;
    if isstruct(options_) && isfield(options_, 'periods'), periods = options_.periods; end
    if strcmp(r.status, 'ok') && isfield(oo_, 'endo_simul') && ~isempty(oo_.endo_simul)
        E = oo_.endo_simul; T = size(E, 2);
        for iv = 1:M_.endo_nbr
            for c = 1:T
                PATHS(end+1, :) = {id, M_.endo_names{iv}, c, E(iv, c)}; %#ok<SAGROW>
            end
        end
    end
    CASES(end+1, :) = {id, strrep(regexprep(rows{ic, 2}, '\s+', ' '), ',', ';'), r.status, regexprep(strrep(r.msg, ',', ';'), '\s+', ' '), ...
                       ds.status, ds.error, ds.iter, ds.hom_iter, periods, T, r.secs}; %#ok<SAGROW>
end

write_csv(fullfile(outdir, 'cases_ivf.csv'), hdr, {'case', 'statements_after_steady', 'run_status', 'message', 'det_sim_status', 'det_sim_error', 'solver_iterations', 'homotopy_iterations', 'periods', 'endo_simul_columns', 'seconds'}, CASES);
write_csv(fullfile(outdir, 'setup_ivf.csv'), hdr, {'case', 'kind', 'variable', 'column', 'value'}, SETUP);
write_csv(fullfile(outdir, 'paths_ivf.csv'), hdr, {'case', 'variable', 'column', 'value'}, PATHS);
fprintf('make_fixtures_ivf finished: %d cases\n', size(rows, 1));
end

% ==========================================================================================
function r = run_case(name)
global M_ oo_ options_
t0 = tic;
r = struct('status', 'ok', 'msg', '', 'secs', NaN);
M_ = []; oo_ = []; options_ = [];
try
    dynare(name, 'noclearall', 'nograph');
catch ME
    r.status = 'error'; r.msg = ME.message;
end
r.secs = toc(t0);
end

function write_data(file, names, D, dates)
fid = fopen(file, 'w');
if isempty(dates)
    fprintf(fid, '%s\n', strjoin(names, ','));
else
    fprintf(fid, 'date,%s\n', strjoin(names, ','));
end
for k = 1:size(D, 1)
    if ~isempty(dates), fprintf(fid, '%s,', dates{k}); end
    fprintf(fid, '%s\n', strjoin(arrayfun(@(v) sprintf('%.17g', v), D(k, :), 'UniformOutput', false), ','));
end
fclose(fid);
end

function write_csv(file, hdr, cols, rows)
fid = fopen(file, 'w');
fprintf(fid, '%s\n%s\n', hdr{1}, hdr{2});
fprintf(fid, '%s\n', strjoin(cols, ','));
for i = 1:size(rows, 1)
    parts = cell(1, size(rows, 2));
    for j = 1:size(rows, 2)
        v = rows{i, j};
        if ischar(v), parts{j} = strrep(v, ',', ';'); else, parts{j} = sprintf('%.17g', v); end
    end
    fprintf(fid, '%s\n', strjoin(parts, ','));
end
fclose(fid);
end
