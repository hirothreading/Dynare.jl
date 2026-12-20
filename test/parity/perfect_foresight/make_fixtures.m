% make_fixtures.m -- MATLAB Dynare 7.2 reference fixtures for perfect_foresight_setup /
% perfect_foresight_solver / simul (see README.md). Run through run_matlab.sh.
%
% Groups of cases (id prefix):
%   s  scenarios on pf_rbc.mod (shocks, mshocks, endval, histval, initval without steady, datafile, dates, errors)
%   o  solver options on the scenario s01
%   h  homotopy options on a large permanent shock
%   t  tight references: s01, s02, s04, s08, s09, g01-g03 with tolf=1e-10
%   g  the four DSGE_mod models that fail in Dynare.jl without a prior `steady`
%   l  lmmcp on a tiny model
%   e  perfect_foresight_with_expectation_errors (shocks/endval with learnt_in)
%   x  extended_path
% For every case: cases.csv (status, oo_.deterministic_simulation), terminal.csv (first/second/last column of
% oo_.endo_simul and the steady states), paths.csv (oo_.endo_simul; all variables for the converged cases of
% groups s, e, g, l, t, x; k and c only for h; option cases `o` only when they differ from s01 by more than 1e-3,
% otherwise cases.csv has max_abs_diff_vs_s01) and exo.csv (oo_.exo_simul, groups e and x only: the recorded
% shocks).  For s and g cases a second run without the solver gives the state right after
% perfect_foresight_setup (setup_endo.csv, setup_exo.csv).  pfwee_*.csv: oo_.pfwee info of the e cases.

addpath(pwd);
outdir = getenv('OUT_DIR');
if isempty(outdir), outdir = pwd; end
if ~exist(fullfile(outdir, 'variants'), 'dir'), mkdir(fullfile(outdir, 'variants')); end
global M_ oo_ options_

machine = sprintf('%s, %s, MATLAB %s', 'Apple M4 arm64', computer, version);
hdr = {sprintf('# MATLAB Dynare 7.2 reference fixtures for perfect foresight; machine: %s', machine), ...
       '# tolerance guidance: t_* cases and g01, g03 1e-8 absolute; default-option cases 3e-4 (default tolf = 1e-5 stops early; see README.md)'};

BASE = fileread('pf_rbc.mod');
sh01 = sprintf('shocks;\nvar e;\nperiods 1;\nvalues 0.01;\nvar u;\nperiods 2;\nvalues 0.015;\nend;\n');
ss_endval = sprintf('initval;\nA = 1;\nend;\nsteady;\nendval;\nA = 1.01;\nend;\n');
pre1 = sprintf('initval;\nA = 1;\nend;\n');   % exogenous A = 1 (the steady state formulas divide by A)
setup100 = sprintf('perfect_foresight_setup(periods=100);\n');
solver = @(o) sprintf('perfect_foresight_solver%s;\n', ifelse(isempty(o), '', ['(' o ')']));

% placeholders @HIST@ / @INITVAL@ are filled from s01's steady state after that case has run
rows = {
 's01_temp_shocks',        's', '', [pre1 'steady;\n' sh01 setup100 'perfect_foresight_solver;\n']
 's02_multi_period_shocks','s', '', [pre1 'steady;\nshocks;\nvar e;\nperiods 1:3, 10;\nvalues 0.01, -0.02;\nvar u;\nperiods 5;\nvalues 0.02;\nend;\n' setup100 'perfect_foresight_solver;\n']
 's03_mshocks',            's', '', [pre1 'steady;\nmshocks;\nvar A;\nperiods 5;\nvalues 1.05;\nend;\n' setup100 'perfect_foresight_solver;\n']
 's04_permanent_endval_steady','s','', [ss_endval 'steady;\n' setup100 'perfect_foresight_solver;\n']
 's05_endval_no_steady',   's', '', [ss_endval setup100 'perfect_foresight_solver;\n']
 's06_endval_steady_option','s','', [ss_endval 'perfect_foresight_setup(periods=100, endval_steady);\nperfect_foresight_solver;\n']
 's07_endval_steady_nocheck','s','', [ss_endval 'perfect_foresight_setup(periods=100, endval_steady, endval_steady_nocheck);\nperfect_foresight_solver;\n']
 's08_permanent_plus_temporary','s','', [ss_endval 'steady;\nshocks;\nvar e;\nperiods 1;\nvalues 0.01;\nend;\n' setup100 'perfect_foresight_solver;\n']
 's09_histval',            's', '', [pre1 'steady;\n@HIST@' setup100 'perfect_foresight_solver;\n']
 's10_initval_no_steady',  's', '', ['@INITVAL@' setup100 'perfect_foresight_solver;\n']
 's10b_initval_steady_values_no_steady', 's', '', ['@INITVAL1@' sh01 setup100 'perfect_foresight_solver;\n']
 's11_no_initval_no_steady','s','', [pre1 setup100 'perfect_foresight_solver;\n']
 's12_simul_alias',        's', '', [pre1 'steady;\n' sh01 'simul(periods=100);\n']
 's13_datafile',           's', '', [pre1 'steady;\nperfect_foresight_setup(periods=100, datafile=pf_s01_path);\nperfect_foresight_solver;\n']
 's14_dates',              's', '', [pre1 'steady;\nshocks;\nvar e;\nperiods 2020Q2;\nvalues 0.01;\nvar u;\nperiods 2020Q3;\nvalues 0.015;\nend;\nperfect_foresight_setup(first_simulation_period=2020Q1, last_simulation_period=2024Q4);\nperfect_foresight_solver;\n']
 's15_no_periods',         's', '', [pre1 'steady;\n' sh01 'perfect_foresight_setup;\nperfect_foresight_solver;\n']
 's16_shock_after_end',    's', '', [pre1 'steady;\nshocks;\nvar e;\nperiods 101;\nvalues 0.01;\nend;\n' setup100 'perfect_foresight_solver;\n']
 's17_solver_without_setup','s','', [pre1 'steady;\n' sh01 'perfect_foresight_solver;\n']
};
solveropts = {
 'o00_default', '';  'o01_maxit_1', 'maxit=1'; 'o02_maxit_5', 'maxit=5'; 'o03_tolf_1e8', 'tolf=1e-8'; 'o04_tolf_1e2', 'tolf=1e-2';
 'o05_lbj_tolx_1e8', 'stack_solve_algo=1, tolx=1e-8'; 'o06_noprint', 'noprint'; 'o07_print', 'print';
 'o10_ssa0', 'stack_solve_algo=0'; 'o11_ssa1', 'stack_solve_algo=1'; 'o12_ssa2', 'stack_solve_algo=2'; 'o13_ssa3', 'stack_solve_algo=3';
 'o14_ssa4', 'stack_solve_algo=4'; 'o15_ssa5', 'stack_solve_algo=5'; 'o16_ssa6', 'stack_solve_algo=6'; 'o17_ssa7', 'stack_solve_algo=7';
 'o18_ssa8', 'stack_solve_algo=8'; 'o19_ssa9', 'stack_solve_algo=9'; 'o20_ssa10', 'stack_solve_algo=10'; 'o21_ssa11', 'stack_solve_algo=11';
 'o22_ssa7_sa9', 'stack_solve_algo=7, solve_algo=9'; 'o23_ssa7_sa1', 'stack_solve_algo=7, solve_algo=1';
 'o24_ssa7_sa0', 'stack_solve_algo=7, solve_algo=0'; 'o25_ssa7_sa3', 'stack_solve_algo=7, solve_algo=3';
 'o30_robust_lin_solve', 'robust_lin_solve'; 'o31_allow_nonfinite', 'allow_nonfinite_values'; 'o32_check_jacobian_singularity', 'check_jacobian_singularity';
 'o40_ssa2_first_iter_lu', 'stack_solve_algo=2, preconditioner=first_iter_lu'; 'o41_ssa2_block_diagonal_lu', 'stack_solve_algo=2, preconditioner=block_diagonal_lu';
 'o41b_ssa2_bdlu_maxlu300', 'stack_solve_algo=2, preconditioner=block_diagonal_lu, block_diagonal_lu_maxlu=300';
 'o42_ssa2_incomplete_lu', 'stack_solve_algo=2, preconditioner=incomplete_lu'; 'o43_ssa3_first_iter_lu', 'stack_solve_algo=3, preconditioner=first_iter_lu';
 'o44_ssa3_bdlu_nperiods10', 'stack_solve_algo=3, preconditioner=block_diagonal_lu, block_diagonal_lu_nperiods=10';
 'o45_ssa2_iter_options', 'stack_solve_algo=2, iter_tol=1e-6, iter_maxit=100, gmres_restart=20';
 'o50_linear_approximation', 'linear_approximation'; 'o51_endogenous_terminal_period', 'endogenous_terminal_period'; 'o52_lmmcp_no_mcp_model', 'lmmcp';
 'o53_markowitz_minimal_solving', 'markowitz=0.3, minimal_solving_periods=2'; 'o54_no_homotopy', 'no_homotopy';
 'o55_no_homotopy_with_step_size', 'no_homotopy, homotopy_initial_step_size=0.5';
};
for i = 1:size(solveropts, 1)
    rows(end+1, :) = {solveropts{i, 1}, 'o', '', [pre1 'steady;\n' sh01 setup100 solver(solveropts{i, 2})]}; %#ok<SAGROW>
end
rows(end+1, :) = {'o56_steady_options_endval_steady', 'o', '', [ss_endval 'perfect_foresight_setup(periods=100, endval_steady);\nperfect_foresight_solver(steady_solve_algo=1, steady_tolf=1e-10, steady_tolx=1e-12, steady_maxit=20, steady_markowitz=0.3);\n']};
hard = sprintf('initval;\nA = 1;\nend;\nsteady;\nendval;\nA = 2;\nend;\nsteady;\n');
hopts = {
 'h00_direct', ''; 'h01_maxit3', 'maxit=3'; 'h02_maxit3_no_homotopy', 'maxit=3, no_homotopy'; 'h03_initial_step_0_5', 'maxit=3, homotopy_initial_step_size=0.5';
 'h04_min_step_0_1', 'maxit=3, homotopy_min_step_size=0.1'; 'h05_increase_count_0', 'maxit=3, homotopy_step_size_increase_success_count=0';
 'h06_linearization_fallback', 'maxit=3, homotopy_linearization_fallback, homotopy_max_completion_share=0.5';
 'h07_marginal_linearization', 'maxit=3, homotopy_marginal_linearization_fallback, homotopy_max_completion_share=0.5';
 'h08_exclude_varexo', 'maxit=3, homotopy_exclude_varexo=(A)';
 'h09_marginal_0_05', 'maxit=3, homotopy_marginal_linearization_fallback=0.05, homotopy_max_completion_share=0.6';
};
for i = 1:size(hopts, 1)
    rows(end+1, :) = {hopts{i, 1}, 'h', '', [hard 'perfect_foresight_setup(periods=100);\n' sprintf('perfect_foresight_solver%s;\n', ifelse(isempty(hopts{i, 2}), '', ['(' hopts{i, 2} ')']))]}; %#ok<SAGROW>
end

% tight-tolerance references (the default tolf = dynatol.f = 1e-5 leaves errors of about 1e-4 in the paths)
for k = {'s01_temp_shocks', 's02_multi_period_shocks', 's04_permanent_endval_steady', 's08_permanent_plus_temporary', 's09_histval'}
    j = find(strcmp(rows(:, 1), k{1}));
    rows(end+1, :) = {['t_' k{1}], 't', '', strrep(rows{j, 4}, 'perfect_foresight_solver;\n', 'perfect_foresight_solver(tolf=1e-10);\n')}; %#ok<SAGROW>
end
% expectation errors
epre = [pre1 'steady;\n'];
rows(end+1, :) = {'e01_learnt_shocks', 'e', '', [epre 'shocks(learnt_in=1);\nvar e;\nperiods 1:2;\nvalues 0.01;\nend;\nshocks(learnt_in=3);\nvar e;\nperiods 5;\nvalues 0.03;\nend;\nperfect_foresight_with_expectation_errors_setup(periods=40);\nperfect_foresight_with_expectation_errors_solver;\n']};
rows(end+1, :) = {'e02_learnt_endval', 'e', '', [pre1 'steady;\nendval(learnt_in=5);\nA = 1.01;\nend;\nperfect_foresight_with_expectation_errors_setup(periods=40);\nperfect_foresight_with_expectation_errors_solver;\n']};
rows(end+1, :) = {'e03_learnt_shocks_and_endval', 'e', '', [pre1 'steady;\nshocks(learnt_in=1);\nvar u;\nperiods 3;\nvalues 0.02;\nend;\nshocks(learnt_in=2);\nvar u;\nperiods 3;\nadd 0.01;\nend;\nendval(learnt_in=6);\nA = 1.02;\nend;\nperfect_foresight_with_expectation_errors_setup(periods=40);\nperfect_foresight_with_expectation_errors_solver;\n']};
% extended path
xs = sprintf('shocks;\nvar e;\nstderr 0.01;\nvar u;\nstderr 0.005;\nend;\n');
rows(end+1, :) = {'x01_extended_path_order0', 'x', '', [pre1 'steady;\n' xs 'extended_path(periods=10, solver_periods=60);\n']};
rows(end+1, :) = {'x03_extended_path_no_convergence', 'x', '', [pre1 'steady;\n' xs 'extended_path(periods=20, solver_periods=60);\n']};
rows(end+1, :) = {'x02_extended_path_order1', 'x', '', [pre1 'steady;\n' xs 'extended_path(periods=8, solver_periods=40, order=1);\n']};
rows(end+1, :) = {'g01_Ramsey_Cass_Koopmans', 'g', 'Ramsey_Cass_Koopmans', ''};
rows(end+1, :) = {'g02_Solow_SS_transition', 'g', 'Solow_SS_transition', ''};
rows(end+1, :) = {'g03_Solow_nonstationary', 'g', 'Solow_nonstationary', ''};
rows(end+1, :) = {'g04_Stock_SIR_2020', 'g', 'Stock_SIR_2020', ''};
rows(end+1, :) = {'l01_lmmcp_tiny', 'l', 'pf_lmmcp', ''};
rows(end+1, :) = {'t_g01_Ramsey_Cass_Koopmans', 't', 'Ramsey_Cass_Koopmans', ''};
rows(end+1, :) = {'t_g02_Solow_SS_transition', 't', 'Solow_SS_transition', ''};
rows(end+1, :) = {'t_g03_Solow_nonstationary', 't', 'Solow_nonstationary', ''};

CASES = {}; PFWT = {}; PFWS = {}; PATHS = {}; EXO = {}; TERM = {}; SETUPE = {}; SETUPX = {};
ref_endo = []; s01_ss = []; s01_names = {};

for ic = 1:size(rows, 1)
    id = rows{ic, 1}; grp = rows{ic, 2}; model = rows{ic, 3}; tail = rows{ic, 4};
    if isempty(model)
        tail = sprintf(tail);                        % expand \n written in the table
        tail = strrep(tail, '@HIST@', make_hist(s01_ss, s01_names));
        tail = strrep(tail, '@INITVAL@', make_initval(s01_ss, s01_names, 0.9));
        tail = strrep(tail, '@INITVAL1@', make_initval(s01_ss, s01_names, 1));
        text = [BASE sprintf('\n') tail];
        runname = id;
        fid = fopen(fullfile(outdir, 'variants', [id '.mod']), 'w'); fprintf(fid, '%s', text); fclose(fid);
    else
        text = fileread([model '.mod']); runname = model;
        if strcmp(grp, 't'), text = strrep(text, 'perfect_foresight_solver;', 'perfect_foresight_solver(tolf=1e-10);'); runname = id; end
        fid = fopen(fullfile(outdir, 'variants', [id '.mod']), 'w'); fprintf(fid, '%s', text); fclose(fid);
    end
    fid = fopen([runname '.mod'], 'w'); fprintf(fid, '%s', text); fclose(fid);

    if any(strcmp(grp, {'s', 'g'})) && ~strcmp(id, 's12_simul_alias') && ~strcmp(id, 's15_no_periods') && ~strcmp(id, 's16_shock_after_end') && ~strcmp(id, 's17_solver_without_setup')
        % state right after perfect_foresight_setup: the same file without the solver call
        st = regexprep(text, '^(perfect_foresight_solver(\([^)]*\))?;)[ \t]*$', '', 'lineanchors');
        sname = [runname '_setup'];
        fid = fopen([sname '.mod'], 'w'); fprintf(fid, '%s', st); fclose(fid);
        rs = run_case(sname);
        if strcmp(rs.status, 'ok') && isfield(oo_, 'endo_simul') && ~isempty(oo_.endo_simul)
            T = size(oo_.endo_simul, 2);
            for iv = 1:M_.endo_nbr
                SETUPE(end+1, :) = {id, M_.endo_names{iv}, oo_.endo_simul(iv, 1), oo_.endo_simul(iv, min(2, T)), oo_.endo_simul(iv, T)}; %#ok<SAGROW>
            end
            for ix = 1:size(oo_.exo_simul, 2)
                for t = 1:size(oo_.exo_simul, 1)
                    SETUPX(end+1, :) = {id, M_.exo_names{ix}, t, oo_.exo_simul(t, ix)}; %#ok<SAGROW>
                end
            end
        end
    end

    r = run_case(runname);
    fprintf('CASE %s: %s %s\n', id, r.status, r.msg);
    ds = struct('status', NaN, 'error', NaN, 'iter', NaN, 'hom_iter', NaN, 'hom_share', NaN);
    maxdiff = NaN; stored = 0; T = NaN;
    if isstruct(oo_) && isfield(oo_, 'deterministic_simulation') && isstruct(oo_.deterministic_simulation)
        d = oo_.deterministic_simulation;
        if isfield(d, 'status'), ds.status = double(d.status); end
        if isfield(d, 'error') && ~isempty(d.error), ds.error = d.error(1); end
        if isfield(d, 'iterations') && ~isempty(d.iterations), ds.iter = double(d.iterations(1)); end
        if isfield(d, 'homotopy_iterations') && ~isempty(d.homotopy_iterations), ds.hom_iter = d.homotopy_iterations; end
        if isfield(d, 'homotopy_completion_share') && ~isempty(d.homotopy_completion_share), ds.hom_share = d.homotopy_completion_share; end
    end
    if isstruct(oo_) && isfield(oo_, 'extended_path') && isfield(oo_.extended_path, 'status'), ds.status = double(oo_.extended_path.status); end
    have = strcmp(r.status, 'ok') && isstruct(oo_) && isfield(oo_, 'endo_simul') && ~isempty(oo_.endo_simul) && isstruct(M_) && size(oo_.endo_simul, 1) == M_.endo_nbr;
    if have
        E = oo_.endo_simul; T = size(E, 2);
        if strcmp(id, 's01_temp_shocks'), ref_endo = E; s01_ss = oo_.steady_state; s01_names = M_.endo_names; make_datafile(E, oo_.exo_simul, M_, outdir); end
        if strcmp(grp, 'o') && ~isempty(ref_endo) && isequal(size(E), size(ref_endo))
            maxdiff = max(abs(E(:) - ref_endo(:)));
        end
        store = strcmp(r.status, 'ok') && (ds.status == 1 || strcmp(grp, 'x')) && (~strcmp(grp, 'o') || isnan(maxdiff) || maxdiff > 1e-3);
        if store
            stored = 1;
            for iv = 1:M_.endo_nbr
                if strcmp(grp, 'h') && ~any(strcmp(M_.endo_names{iv}, {'k', 'c'})), continue; end
                for t = 1:T
                    PATHS(end+1, :) = {id, M_.endo_names{iv}, t, E(iv, t)}; %#ok<SAGROW>
                end
            end
            if any(strcmp(grp, {'x', 'e'})) && isfield(oo_, 'exo_simul') && ~isempty(oo_.exo_simul)
                for ix = 1:size(oo_.exo_simul, 2)
                    for t = 1:size(oo_.exo_simul, 1)
                        EXO(end+1, :) = {id, M_.exo_names{ix}, t, oo_.exo_simul(t, ix)}; %#ok<SAGROW>
                    end
                end
            end
        end
        ssx = oo_.steady_state; iss = nan(size(ssx));
        if isfield(oo_, 'initial_steady_state') && ~isempty(oo_.initial_steady_state), iss = oo_.initial_steady_state; end
        for iv = 1:M_.endo_nbr
            TERM(end+1, :) = {id, M_.endo_names{iv}, E(iv, 1), E(iv, T), ssx(iv), iss(iv)}; %#ok<SAGROW>
        end
    end
    if strcmp(grp, 'e') && strcmp(r.status, 'ok') && isfield(oo_, 'pfwee')
        ti = oo_.pfwee.terminal_info; si = oo_.pfwee.shocks_info;
        for ix = 1:size(ti, 1)
            for p = 1:size(ti, 2)
                PFWT(end+1, :) = {id, M_.exo_names{ix}, p, ti(ix, p)}; %#ok<SAGROW>
            end
            for ip = 1:min(8, size(si, 3))
                for t = 1:size(si, 2)
                    PFWS(end+1, :) = {id, M_.exo_names{ix}, t, ip, si(ix, t, ip)}; %#ok<SAGROW>
                end
            end
        end
    end
    CASES(end+1, :) = {id, grp, runname, strrep(regexprep(tail, '\s+', ' '), ',', ';'), r.status, regexprep(strrep(r.msg, ',', ';'), '\s+', ' '), ...
                       ds.status, ds.error, ds.iter, ds.hom_iter, ds.hom_share, T, maxdiff, stored, r.secs}; %#ok<SAGROW>
end

write_csv(fullfile(outdir, 'cases.csv'), hdr, {'case', 'group', 'model', 'statements_after_model', 'run_status', 'message', 'det_sim_status', 'det_sim_error', 'solver_iterations', 'homotopy_iterations', 'homotopy_completion_share', 'endo_simul_columns', 'max_abs_diff_vs_s01', 'paths_stored', 'seconds'}, CASES);
write_csv(fullfile(outdir, 'paths.csv'), hdr, {'case', 'variable', 'column', 'value'}, PATHS);
write_csv(fullfile(outdir, 'pfwee_terminal_info.csv'), hdr, {'case', 'exogenous', 'info_period', 'terminal_value'}, PFWT);
write_csv(fullfile(outdir, 'pfwee_shocks_info.csv'), hdr, {'case', 'exogenous', 'real_period', 'info_period', 'value'}, PFWS);
write_csv(fullfile(outdir, 'exo.csv'), hdr, {'case', 'exogenous', 'row', 'value'}, EXO);
write_csv(fullfile(outdir, 'terminal.csv'), hdr, {'case', 'variable', 'first_column', 'last_column', 'steady_state', 'initial_steady_state'}, TERM);
write_csv(fullfile(outdir, 'setup_endo.csv'), hdr, {'case', 'variable', 'first_column', 'second_column', 'last_column'}, SETUPE);
write_csv(fullfile(outdir, 'setup_exo.csv'), hdr, {'case', 'exogenous', 'row', 'value'}, SETUPX);
fprintf('make_fixtures finished: %d cases\n', size(rows, 1));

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

function y = ifelse(c, a, b)
if c, y = a; else, y = b; end
end

function s = make_hist(ss, names)
s = sprintf('histval;\nk(0) = %.17g;\nend;\n', 0.9 * ss(strcmp(names, 'k')));
end

function s = make_initval(ss, names, factor)
s = sprintf('initval;\n');
for i = 1:numel(names)
    s = [s sprintf('%s = %.17g;\n', names{i}, factor * ss(i))]; %#ok<AGROW>
end
s = [s sprintf('A = 1;\nend;\n')];
end

function make_datafile(E, X, M_, outdir)
names = [M_.endo_names(:)' M_.exo_names(:)'];
D = [E' X];
for i = 1:numel(names)
    eval([names{i} ' = D(:, i);']);
end
save('pf_s01_path.mat', names{:});
copyfile('pf_s01_path.mat', fullfile(outdir, 'variants', 'pf_s01_path.mat'));
fid = fopen(fullfile(outdir, 'variants', 'pf_s01_path.csv'), 'w');   % the same data as CSV for the Julia side
fprintf(fid, '%s\n', strjoin(names, ','));
for t = 1:size(D, 1)
    fprintf(fid, '%s\n', strjoin(arrayfun(@(v) sprintf('%.17g', v), D(t, :), 'UniformOutput', false), ','));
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
