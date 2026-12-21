% make_fixtures_p4.m -- MATLAB Dynare 7.2 reference fixtures for phase 4 of the port (README.md,
% section "Phase 4 cases"): the stochastic extended path and the options of extended_path, and the
% options of perfect_foresight_with_expectation_errors_setup/_solver. Run through run_matlab.sh:
%   ./run_matlab.sh make_fixtures_p4
% It writes new files only (the fixtures of make_fixtures.m are not touched): cases_p4.csv,
% paths_p4.csv, exo_p4.csv, pfwee_terminal_info_p4.csv, pfwee_shocks_info_p4.csv, and the .mod of
% every case in variants/ (plus the CSV datafile of e05).
%
% Groups of cases (id prefix):
%   x  extended_path on ep_rbc.mod (pf_rbc.mod with A a parameter), ep_lmmcp.mod and pf_rbc.mod
%   e  perfect_foresight_with_expectation_errors_* on pf_rbc.mod
% For every case: cases_p4.csv (status, message, oo_.deterministic_simulation or
% oo_.extended_path.status, seconds), paths_p4.csv (oo_.endo_simul, all variables, when the run
% ends without error), exo_p4.csv (oo_.exo_simul: the shocks drawn by MATLAB, replayed by
% Dynare.jl), sigma_e_p4.csv (M_.Sigma_e of the x cases), pfwee_*_p4.csv (oo_.pfwee of the e cases: terminal_info, and shocks_info for the
% informational periods 1 to 8).

addpath(pwd);
outdir = getenv('OUT_DIR');
if isempty(outdir), outdir = pwd; end
if ~exist(fullfile(outdir, 'variants'), 'dir'), mkdir(fullfile(outdir, 'variants')); end
global M_ oo_ options_

machine = sprintf('%s, %s, MATLAB %s', 'Apple M4 arm64', computer, version);
hdr = {sprintf('# MATLAB Dynare 7.2 reference fixtures for perfect foresight (phase 4: stochastic extended path, expectation errors); machine: %s', machine), ...
       '# written by make_fixtures_p4.m; see README.md (Phase 4 cases) for the tolerances'};

EP = fileread('ep_rbc.mod');
PF = fileread('pf_rbc.mod');
LM = fileread('ep_lmmcp.mod');
xs = sprintf('steady;\nshocks;\nvar e;\nstderr 0.01;\nvar u;\nstderr 0.005;\nend;\n');
xs1 = sprintf('steady;\nshocks;\nvar e;\nstderr 0.01;\nend;\n');
xsc = sprintf('steady;\nshocks;\nvar e;\nstderr 0.01;\nvar u;\nstderr 0.005;\ncorr e, u = 0.5;\nend;\n');
xsbig = sprintf('steady;\nshocks;\nvar e;\nstderr 0.1;\nvar u;\nstderr 0.05;\nend;\n');
% x29: period 2 needs extended_path_homotopy (its first loop fails, the second succeeds), period 3 fails
xsmid = sprintf('steady;\nshocks;\nvar e;\nstderr 0.07;\nvar u;\nstderr 0.04;\nend;\n');
pre1 = sprintf('initval;\nA = 1;\nend;\nsteady;\n');
ep = @(o) sprintf('extended_path(%s);\n', o);

% id, group, base model text, tail
rows = {
 'x04_ep_order0',                 'x', EP, [xs ep('periods=10, solver_periods=40')]
 'x05_ep_order1',                 'x', EP, [xs ep('periods=10, solver_periods=40, order=1')]
 'x06_ep_order1_nodes3',          'x', EP, [xs ep('periods=10, solver_periods=40, order=1, number_of_quadrature_nodes=3')]
 'x07_ep_order1_unscented',       'x', EP, [xs ep('periods=10, solver_periods=40, order=1, integration=unscented')]
 'x08_ep_order1_stroud',          'x', EP, [xs ep('periods=10, solver_periods=40, order=1, integration=stroud')]
 'x09_ep_order1_sparse',          'x', EP, [xs ep('periods=10, solver_periods=40, order=1, tree=sparse')]
 'x10_ep_order2_nodes3',          'x', EP, [xs ep('periods=10, solver_periods=40, order=2, number_of_quadrature_nodes=3')]
 'x11_ep_order2_nodes3_sparse',   'x', EP, [xs ep('periods=10, solver_periods=40, order=2, number_of_quadrature_nodes=3, tree=sparse')]
 'x12_ep_order1_hybrid',          'x', EP, [xs ep('periods=10, solver_periods=40, order=1, hybrid')]
 'x13_ep_order1_first_order_guess','x', EP, [xs ep('periods=10, solver_periods=40, order=1, use_first_order_solution')]
 'x14_ep_order0_first_order_guess','x', EP, [xs ep('periods=10, solver_periods=40, use_first_order_solution')]
 'x15_ep_order1_histval',         'x', EP, [xs sprintf('histval;\nk(0) = 10.5;\nend;\n') ep('periods=10, solver_periods=40, order=1')]
 'x16_ep_order1_corr_nodes3',     'x', EP, [xsc ep('periods=10, solver_periods=40, order=1, number_of_quadrature_nodes=3')]
 'x17_ep_order1_one_shock_stroud','x', EP, [xs1 ep('periods=10, solver_periods=40, order=1, integration=stroud')]
 'x18_ep_order3_nodes3_sparse',   'x', EP, [xs ep('periods=10, solver_periods=40, order=3, number_of_quadrature_nodes=3, tree=sparse')]
 'x19_ep_order3_one_shock',       'x', EP, [xs1 ep('periods=10, solver_periods=40, order=3')]
 'x20_ep_order2_hybrid_sparse',   'x', EP, [xs ep('periods=10, solver_periods=40, order=2, number_of_quadrature_nodes=3, tree=sparse, hybrid')]
 'x21_ep_lmmcp_order0',           'x', LM, ep('periods=10, solver_periods=40, lmmcp')
 'x22_ep_lmmcp_order1',           'x', LM, ep('periods=10, solver_periods=40, order=1, lmmcp')
 'x23_ep_order0_big_shocks',      'x', EP, [xsbig ep('periods=20, solver_periods=40')]
 'x24_ep_order2_nodes5',          'x', EP, [xs ep('periods=4, solver_periods=20, order=2')]
 'x25_ep_order1_nodes4',          'x', EP, [xs ep('periods=10, solver_periods=40, order=1, number_of_quadrature_nodes=4')]
 'x26_ep_order1_big_shocks',      'x', EP, [xsbig ep('periods=20, solver_periods=40, order=1, number_of_quadrature_nodes=3')]
 'x28_ep_one_variable_order1',    'x', LM, ep('periods=10, solver_periods=40, order=1')
 'x29_ep_order0_homotopy',        'x', EP, [xsmid ep('periods=5, solver_periods=40')]
 'x30_ep_order1_lmmcp',           'x', EP, [xs ep('periods=10, solver_periods=40, order=1, lmmcp')]
 'x27_ep_order1_pf_rbc',          'x', PF, [pre1 sprintf('shocks;\nvar e;\nstderr 0.01;\nvar u;\nstderr 0.005;\nend;\n') ep('periods=8, solver_periods=40, order=1, number_of_quadrature_nodes=3')]
};
% expectation errors (pf_rbc.mod)
sol = sprintf('perfect_foresight_with_expectation_errors_solver;\n');
s40 = sprintf('perfect_foresight_with_expectation_errors_setup(periods=40);\n');
e01 = sprintf('shocks(learnt_in=1);\nvar e;\nperiods 1:2;\nvalues 0.01;\nend;\nshocks(learnt_in=3);\nvar e;\nperiods 5;\nvalues 0.03;\nend;\n');
e02 = sprintf('endval(learnt_in=5);\nA = 1.01;\nend;\n');
e03 = sprintf('shocks(learnt_in=1);\nvar u;\nperiods 3;\nvalues 0.02;\nend;\nshocks(learnt_in=2);\nvar u;\nperiods 3;\nadd 0.01;\nend;\nendval(learnt_in=6);\nA = 1.02;\nend;\n');
edates = sprintf('shocks(learnt_in=2020Q3);\nvar e;\nperiods 2020Q4;\nvalues 0.01;\nend;\nendval(learnt_in=2021Q1);\nA = 1.01;\nend;\nshocks(learnt_in=1);\nvar u;\nperiods 2;\nvalues 0.01;\nend;\n');
datesetup = sprintf('perfect_foresight_with_expectation_errors_setup(first_simulation_period=2020Q1, last_simulation_period=2029Q4);\n');
etypes = sprintf(['mshocks(learnt_in=1);\nvar A;\nperiods 2;\nvalues 1.01;\nend;\nmshocks(learnt_in=2);\nvar A;\nperiods 3:4;\nvalues 1.02;\nend;\n' ...
                  'shocks(learnt_in=1);\nvar e;\nperiods 3;\nvalues 0.01;\nend;\nshocks(learnt_in=2);\nvar e;\nperiods 3;\nmultiply 1.5;\nend;\n' ...
                  'endval(learnt_in=3);\nA += 0.01;\nend;\nendval(learnt_in=4);\nA *= 1.01;\nend;\nmshocks(learnt_in=5);\nvar A;\nperiods 6;\nvalues 1.01;\nend;\n']);
erows = {
 'e04_dates',                     'e', PF, [pre1 edates datesetup sol]
 'e05_datafile',                  'e', PF, [pre1 sprintf('perfect_foresight_with_expectation_errors_setup(periods=40, datafile=''pfwee_e05.csv'');\n') sol]
 'e06_constant_length',           'e', PF, [pre1 e01 s40 sprintf('perfect_foresight_with_expectation_errors_solver(constant_simulation_length);\n')]
 'e07_endval_steady_nocheck',     'e', PF, [pre1 e02 sprintf('perfect_foresight_with_expectation_errors_setup(periods=40, endval_steady_nocheck);\n') sol]
 'e08_constant_length_last_period','e', PF, [pre1 edates datesetup sprintf('perfect_foresight_with_expectation_errors_solver(constant_simulation_length);\n')]
 'e09_tight',                     'e', PF, [pre1 e03 s40 sprintf('perfect_foresight_with_expectation_errors_solver(tolf=1e-10);\n')]
 'e10_histval',                   'e', PF, [pre1 sprintf('histval;\nk(0) = 10.5;\nend;\nshocks(learnt_in=2);\nvar e;\nperiods 2;\nvalues 0.01;\nend;\n') s40 sol]
 'e11_learnt_types',              'e', PF, [pre1 etypes s40 sol]
 'e12_dates_without_first_period','e', PF, [pre1 edates s40 sol]
 'e13_constant_length_endval',    'e', PF, [pre1 e02 s40 sprintf('perfect_foresight_with_expectation_errors_solver(constant_simulation_length);\n')]
 'e14_homotopy',                  'e', PF, [pre1 sprintf('endval(learnt_in=3);\nA = 2;\nend;\n') s40 sprintf('perfect_foresight_with_expectation_errors_solver(maxit=3);\n')]
 'e15_tight_dates_constant',      'e', PF, [pre1 e01 sprintf('perfect_foresight_with_expectation_errors_setup(periods=40, first_simulation_period=2020Q1);\n') sprintf('perfect_foresight_with_expectation_errors_solver(constant_simulation_length, tolf=1e-10);\n')]
};
rows = [rows; erows];

% the datafile of e05 (input data, the format of the 7.2 manual): exogenous variables e, u, A;
% information sets: e = 0.01 in period 1 known from period 1; u = 0.02 in period 3 learnt in period 2;
% A = 1.01 from period 5 on (and as terminal condition) learnt in period 5; e = -0.01 in period 7 learnt in period 7
p = 40; names = {'e', 'u', 'A'};
fid = fopen('pfwee_e05.csv', 'w');
line1 = 'Exogenous'; line2 = 'Period (info)';
for s = 1:p, for i = 1:3, line1 = [line1 ',' names{i}]; line2 = [line2 sprintf(',%d', s)]; end, end %#ok<AGROW>
fprintf(fid, '%s\n%s\n', line1, line2);
V = zeros(p+1, 3, p);
for s = 1:p
    V(:, 3, s) = 1;
    if s >= 1, V(1, 1, s) = 0.01; end
    if s >= 2, V(3, 2, s) = 0.02; end
    if s >= 5, V(5:end, 3, s) = 1.01; end
    if s >= 7, V(7, 1, s) = -0.01; end
end
for t = 1:p+1
    if t <= p, lab = sprintf('Period %d (real)', t); else, lab = 'Terminal (real)'; end
    vals = '';
    for s = 1:p, for i = 1:3, vals = [vals sprintf(',%.17g', V(t, i, s))]; end, end %#ok<AGROW>
    fprintf(fid, '%s%s\n', lab, vals);
end
fclose(fid);
copyfile('pfwee_e05.csv', fullfile(outdir, 'variants', 'pfwee_e05.csv'));

CASES = {}; PFWT = {}; PFWS = {}; PATHS = {}; EXO = {}; SIG = {};
for ic = 1:size(rows, 1)
    id = rows{ic, 1}; grp = rows{ic, 2}; text = [rows{ic, 3} sprintf('\n') rows{ic, 4}];
    fid = fopen(fullfile(outdir, 'variants', [id '.mod']), 'w'); fprintf(fid, '%s', text); fclose(fid);
    fid = fopen([id '.mod'], 'w'); fprintf(fid, '%s', text); fclose(fid);
    r = run_case(id);
    fprintf('CASE %s: %s %s (%.1f s)\n', id, r.status, r.msg, r.secs);
    ds = struct('status', NaN, 'error', NaN, 'iter', NaN, 'hom_iter', NaN, 'hom_share', NaN);
    T = NaN;
    if isstruct(oo_) && isfield(oo_, 'deterministic_simulation') && isstruct(oo_.deterministic_simulation)
        d = oo_.deterministic_simulation;
        if isfield(d, 'status'), ds.status = double(d.status); end
        if isfield(d, 'error') && ~isempty(d.error), ds.error = d.error(1); end
        if isfield(d, 'iterations') && ~isempty(d.iterations), ds.iter = double(d.iterations(1)); end
        if isfield(d, 'homotopy_iterations') && ~isempty(d.homotopy_iterations), ds.hom_iter = d.homotopy_iterations; end
        if isfield(d, 'homotopy_completion_share') && ~isempty(d.homotopy_completion_share), ds.hom_share = d.homotopy_completion_share; end
    end
    if isstruct(oo_) && isfield(oo_, 'extended_path') && isfield(oo_.extended_path, 'status'), ds.status = double(oo_.extended_path.status); end
    if strcmp(r.status, 'ok') && isstruct(oo_) && isfield(oo_, 'endo_simul') && ~isempty(oo_.endo_simul) && size(oo_.endo_simul, 1) == M_.endo_nbr
        E = oo_.endo_simul; T = size(E, 2);
        for iv = 1:M_.endo_nbr
            for t = 1:T
                PATHS(end+1, :) = {id, M_.endo_names{iv}, t, E(iv, t)}; %#ok<SAGROW>
            end
        end
        X = oo_.exo_simul;
        for ix = 1:size(X, 2)
            for t = 1:size(X, 1)
                EXO(end+1, :) = {id, M_.exo_names{ix}, t, X(t, ix)}; %#ok<SAGROW>
            end
        end
    end
    if strcmp(grp, 'x') && isstruct(M_) && isfield(M_, 'Sigma_e')
        for i1 = 1:M_.exo_nbr
            for i2 = 1:M_.exo_nbr
                SIG(end+1, :) = {id, M_.exo_names{i1}, M_.exo_names{i2}, M_.Sigma_e(i1, i2)}; %#ok<SAGROW>
            end
        end
    end
    if strcmp(grp, 'e') && isstruct(oo_) && isfield(oo_, 'pfwee')
        ti = oo_.pfwee.terminal_info; si = oo_.pfwee.shocks_info;
        for ix = 1:size(ti, 1)
            for q = 1:size(ti, 2)
                PFWT(end+1, :) = {id, M_.exo_names{ix}, q, ti(ix, q)}; %#ok<SAGROW>
            end
            for ip = 1:min(8, size(si, 3))
                for t = 1:size(si, 2)
                    PFWS(end+1, :) = {id, M_.exo_names{ix}, t, ip, si(ix, t, ip)}; %#ok<SAGROW>
                end
            end
        end
    end
    CASES(end+1, :) = {id, grp, strrep(regexprep(rows{ic, 4}, '\s+', ' '), ',', ';'), r.status, regexprep(strrep(r.msg, ',', ';'), '\s+', ' '), ...
                       ds.status, ds.error, ds.iter, ds.hom_iter, ds.hom_share, T, r.secs}; %#ok<SAGROW>
end

write_csv(fullfile(outdir, 'cases_p4.csv'), hdr, {'case', 'group', 'statements_after_model', 'run_status', 'message', 'status', 'det_sim_error', 'solver_iterations', 'homotopy_iterations', 'homotopy_completion_share', 'endo_simul_columns', 'seconds'}, CASES);
write_csv(fullfile(outdir, 'paths_p4.csv'), hdr, {'case', 'variable', 'column', 'value'}, PATHS);
write_csv(fullfile(outdir, 'exo_p4.csv'), hdr, {'case', 'exogenous', 'row', 'value'}, EXO);
write_csv(fullfile(outdir, 'pfwee_terminal_info_p4.csv'), hdr, {'case', 'exogenous', 'info_period', 'terminal_value'}, PFWT);
write_csv(fullfile(outdir, 'pfwee_shocks_info_p4.csv'), hdr, {'case', 'exogenous', 'real_period', 'info_period', 'value'}, PFWS);
write_csv(fullfile(outdir, 'sigma_e_p4.csv'), hdr, {'case', 'exogenous1', 'exogenous2', 'value'}, SIG);
fprintf('make_fixtures_p4 finished: %d cases\n', size(rows, 1));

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
