% make_fixtures_cr.m -- MATLAB Dynare 7.2 reference fixtures for stoch_simul with
% dr = cycle_reduction (README.md, section "Cycle reduction"). Run it through run_matlab_cr.sh:
%   ./run_matlab_cr.sh
% It writes new files only (the fixtures of make_fixtures.m are not touched): fixtures_cr.csv (one
% row per model and case: status and error message), fixtures_cr_dr.csv (the decision-rule arrays
% of the cases that run, in the layout of fixtures_<model>_dr.csv with a model column) and the .mod
% of every case in <model>/cr_*.mod (`@#include "common.inc"` + one stoch_simul statement).
%
% What it shows (stochastic_solver/dyn_first_order_solver.m, stochastic_solver/k_order_pert.m and
% the cycle_reduction MEX of Dynare 7.2): the default tolerance dr_cycle_reduction_tol = 1e-7, the
% residual check of the solution (error 403: "Cycle reduction converged to a solution that does
% not solve the matrix equation."), what happens when dr_cycle_reduction_maxiter is too small (error
% 403 or 401 "Cycle reduction reached the iteration limit", or a solution), and
% the error of dr = cycle_reduction with k_order_solver (order 3, or order 2 with k_order_solver),
% and the error for a model with a variable that never appears at the current period (model
% nocurrent, case cr_o1 only).
% A function, not a script: dynare evaluates the driver in the base workspace, where the variables
% of a script could shadow functions.

function make_fixtures_cr()
addpath(pwd);
outdir = getenv('OUT_DIR');
if isempty(outdir), outdir = pwd; end
global M_ oo_ options_

models = {'example1', 'fs2000', 'sw2007', 'nocurrent'};
common = 'irf=0, nograph, nomoments';
cases = {
 'cr_o1',       ['order=1, dr=cycle_reduction, ' common]
 'cr_o1_tol12', ['order=1, dr=cycle_reduction, dr_cycle_reduction_tol=1e-12, ' common]
 'cr_o2',       ['order=2, dr=cycle_reduction, ' common]
 'cr_tol16',    ['order=1, dr=cycle_reduction, dr_cycle_reduction_tol=1e-16, ' common]
 'cr_maxit1',   ['order=1, dr=cycle_reduction, dr_cycle_reduction_maxiter=1, ' common]
 'cr_maxit3',   ['order=1, dr=cycle_reduction, dr_cycle_reduction_maxiter=3, ' common]
 'cr_maxit6',   ['order=1, dr=cycle_reduction, dr_cycle_reduction_maxiter=6, ' common]
 'cr_maxit8',   ['order=1, dr=cycle_reduction, dr_cycle_reduction_maxiter=8, ' common]
 'cr_maxit9',   ['order=1, dr=cycle_reduction, dr_cycle_reduction_maxiter=9, ' common]
 'cr_o2_kord',  ['order=2, k_order_solver, dr=cycle_reduction, ' common]
 'cr_o3',       ['order=3, dr=cycle_reduction, ' common]
};
fields = {'ghx', 'ghu', 'ghxx', 'ghxu', 'ghuu', 'ghs2'};
root = pwd;
status = {};
blocks = {};
for m = 1:numel(models)
    model = models{m};
    d = fullfile(root, model);
    if ~exist(d, 'dir'), mkdir(d); end
    copyfile(fullfile(root, 'models', model, 'common.inc'), d);
    if ~exist(fullfile(outdir, model), 'dir'), mkdir(fullfile(outdir, model)); end
    for k = 1:size(cases, 1)
        name = cases{k, 1};
        if strcmp(model, 'nocurrent') && ~strcmp(name, 'cr_o1'), continue; end
        fid = fopen(fullfile(d, [name '.mod']), 'w');
        fprintf(fid, '// Written by make_fixtures_cr.m; do not edit.\n@#include "common.inc"\n\nstoch_simul(%s);\n', cases{k, 2});
        fclose(fid);
        copyfile(fullfile(d, [name '.mod']), fullfile(outdir, model));
        cd(d);
        fprintf('\n=== CASE %s %s: stoch_simul(%s) ===\n', model, name, cases{k, 2});
        t0 = tic;
        try
            clear global M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info estimation_info
            dynare(name, 'noclearall', 'nograph');
            global M_ oo_ options_
            st = 'ok'; msg = '';
            dr = oo_.dr;
            rows = M_.endo_names(dr.order_var);
            for f = 1:numel(fields)
                if isfield(dr, fields{f}) && ~isempty(dr.(fields{f}))
                    blocks(end+1, :) = {model, name, fields{f}, dr.(fields{f}), {rows}}; %#ok<AGROW>
                end
            end
        catch ME
            st = 'error'; msg = strrep(strrep(ME.message, newline, ' '), ',', ';');
        end
        fprintf('CASE %s %s: %s %s (%.1f s)\n', model, name, st, msg, toc(t0));
        status(end+1, :) = {model, name, st, msg, cases{k, 2}}; %#ok<AGROW>
        cd(root);
    end
end

machine = sprintf('%s, MATLAB %s, %s', dynare_version(), version, computer);
fid = fopen(fullfile(outdir, 'fixtures_cr.csv'), 'w');
fprintf(fid, '# stoch_simul with dr = cycle_reduction: run status and error message of each case (written by make_fixtures_cr.m; do not edit)\n');
fprintf(fid, '# Dynare %s, Apple M4 arm64, %s\n', machine, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, 'model,case,status,message,options\n');
for k = 1:size(status, 1)
    fprintf(fid, '%s,%s,%s,%s,"%s"\n', status{k, :});
end
fclose(fid);

K = max(cellfun(@(b) size(b, 2), blocks(:, 4)));
fid = fopen(fullfile(outdir, 'fixtures_cr_dr.csv'), 'w');
fprintf(fid, '# stoch_simul with dr = cycle_reduction: the decision-rule arrays of oo_.dr (rows in decision-rule order, as fixtures_<model>_dr.csv; columns c1, c2, ... as in the MATLAB array; empty fields pad rows). Written by make_fixtures_cr.m; do not edit.\n');
fprintf(fid, '# Dynare %s, Apple M4 arm64, %s\n', machine, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, 'model,case,field,i,row,%s\n', strjoin(arrayfun(@(k) sprintf('c%d', k), 1:K, 'UniformOutput', false), ','));
for b = 1:size(blocks, 1)
    A = blocks{b, 4};
    rows = blocks{b, 5}{1};
    for i = 1:size(A, 1)
        fprintf(fid, '%s,%s,%s,%d,%s', blocks{b, 1}, blocks{b, 2}, blocks{b, 3}, i, rows{i});
        fprintf(fid, repmat(',%.17g', 1, size(A, 2)), A(i, :));
        fprintf(fid, '%s\n', repmat(',', 1, K - size(A, 2)));
    end
end
fclose(fid);
fprintf('make_fixtures_cr: done (%d cases)\n', size(status, 1));
end
