% make_fixtures_exo.m -- MATLAB Dynare 7.2 reference fixtures for the exogenous steady state
% (oo_.exo_steady_state set by initval/endval and used by steady, resid, check and stoch_simul):
% README.md, section "Exogenous steady state cases". Run through run_matlab.sh:
%   ./run_matlab.sh make_fixtures_exo
% It writes new files only (the fixtures of make_fixtures.m are not touched): cases_exo.csv,
% steady_state_exo.csv (oo_.steady_state and oo_.exo_steady_state after the run), residuals_exo.csv
% (static residuals at them), eigenvalues_exo.csv (oo_.dr.eigval after check), dr_exo.csv (the
% decision rule of stoch_simul: ys (oo_.dr.ys, declaration order), ghx, ghu, ghxx, ghxu, ghuu, ghs2 in MATLAB's layout, with
% order_var), and variants/<case>.mod.
%
% Models: exo_rbc.mod (RBC with an exogenous technology level A and a steady_state_model block that
% depends on A), exo_rbc_numeric.mod (the same without the block: solved numerically).

addpath(pwd);
outdir = getenv('OUT_DIR');
if isempty(outdir), outdir = pwd; end
if ~exist(fullfile(outdir, 'variants'), 'dir'), mkdir(fullfile(outdir, 'variants')); end
global M_ oo_ options_

machine = sprintf('%s, %s, MATLAB %s', 'Apple M4 arm64', computer, version);
hdr = {sprintf('# MATLAB Dynare 7.2 reference fixtures for the exogenous steady state; machine: %s', machine), ...
       '# written by make_fixtures_exo.m; tolerances in README.md (section "Exogenous steady state cases")'};

SSM = fileread('exo_rbc.mod');
NUM = fileread('exo_rbc_numeric.mod');
sto = sprintf('shocks;\nvar e;\nstderr 0.01;\nvar u;\nstderr 0.005;\nend;\n');
ss1 = @(o) sprintf('stoch_simul(order=%d, irf=0, periods=0, nomoments, noprint, nograph);\n', o);
iv = @(A) sprintf('initval;\nA = %s;\nend;\n', A);
ivg = sprintf('initval;\nA = 1.2;\ny = 1.2;\nc = 0.9;\nk = 12;\nh = 0.3;\nend;\n');

% id, base model text, tail
rows = {
 'z01_initval_exo_steady_check_stoch_simul', SSM, [iv('1.2') sprintf('steady;\ncheck;\n') sto ss1(1)]
 'z02_numeric_initval_exo',                  NUM, [ivg sprintf('steady;\ncheck;\n') sto ss1(1)]
 'z03_numeric_no_steady_command',            NUM, [ivg sto ss1(1)]
 'z04_initval_exo_order2',                   SSM, [iv('1.2') sprintf('steady;\n') sto ss1(2)]
 'z05_endval_then_stoch_simul',              SSM, [iv('1') sprintf('steady;\n') sprintf('endval;\nA = 1.3;\nend;\nsteady;\n') sto ss1(1)]
 'z06_two_initval_blocks',                   SSM, [iv('1.2') sprintf('steady;\n') iv('1.5') sprintf('steady;\n') sto ss1(1)]
 'z07_numeric_resid_at_initval',             NUM, [ivg sprintf('resid;\n')]
 'z08_deterministic_shocks_then_stoch_simul', SSM, [iv('1.2') sprintf('steady;\nshocks;\nvar A;\nperiods 1:2;\nvalues 1.5;\nend;\n') sto ss1(1)]
 'z09_perfect_foresight_then_stoch_simul',   SSM, [iv('1.2') sprintf('steady;\nshocks;\nvar A;\nperiods 1:2;\nvalues 1.5;\nend;\nperfect_foresight_setup(periods=20);\nperfect_foresight_solver;\n') sto ss1(1)]
 'z10_initval_endval_no_steady',             SSM, [iv('1') sprintf('endval;\nA = 1.3;\nend;\n') sto ss1(1)]
 'z11_steady_between_only',                  SSM, [iv('1') sprintf('steady;\nendval;\nA = 1.3;\nend;\n') sto ss1(1)]
 'z12_initval_endval_steady_after',          SSM, [iv('1') sprintf('endval;\nA = 1.3;\nend;\nsteady;\n') sto ss1(1)]
 'z13_numeric_initval_endval_steady',        NUM, [ivg sprintf('endval;\nA = 1.3;\ny = 1.3;\nc = 1;\nk = 13;\nh = 0.3;\nend;\nsteady;\n') sto ss1(1)]
 'z14_endval_order2',                        SSM, [iv('1') sprintf('steady;\nendval;\nA = 1.3;\nend;\nsteady;\n') sto ss1(2)]
};

CASES = {}; SS = {}; RES = {}; EIG = {}; DR = {};
for ic = 1:size(rows, 1)
    id = rows{ic, 1}; text = [rows{ic, 2} sprintf('\n') rows{ic, 3}];
    fid = fopen(fullfile(outdir, 'variants', [id '.mod']), 'w'); fprintf(fid, '%s', text); fclose(fid);
    fid = fopen([id '.mod'], 'w'); fprintf(fid, '%s', text); fclose(fid);
    t0 = tic; status = 'ok'; msg = '';
    M_ = []; oo_ = []; options_ = [];
    try
        dynare(id, 'noclearall', 'nograph');
    catch ME
        status = 'error'; msg = ME.message;
    end
    secs = toc(t0);
    fprintf('CASE %s: %s %s\n', id, status, msg);
    if strcmp(status, 'ok')
        for iv2 = 1:M_.endo_nbr
            SS(end+1, :) = {id, 'endogenous', M_.endo_names{iv2}, oo_.steady_state(iv2)}; %#ok<SAGROW>
        end
        for ix = 1:M_.exo_nbr
            SS(end+1, :) = {id, 'exogenous', M_.exo_names{ix}, oo_.exo_steady_state(ix)}; %#ok<SAGROW>
        end
        z = evaluate_static_model(oo_.steady_state, [oo_.exo_steady_state; oo_.exo_det_steady_state], M_.params, M_, options_);
        for ie = 1:numel(z)
            RES(end+1, :) = {id, ie, real(z(ie)), imag(z(ie))}; %#ok<SAGROW>
        end
        if isfield(oo_, 'dr') && isfield(oo_.dr, 'eigval') && ~isempty(oo_.dr.eigval)
            [~, p] = sort(abs(oo_.dr.eigval));
            for j = 1:numel(p)
                e = oo_.dr.eigval(p(j));
                EIG(end+1, :) = {id, j, real(e), imag(e), abs(e)}; %#ok<SAGROW>
            end
        end
        if isfield(oo_, 'dr') && isfield(oo_.dr, 'ghx')
            for f = {'ys', 'ghx', 'ghu', 'ghxx', 'ghxu', 'ghuu', 'ghs2'}
                if ~isfield(oo_.dr, f{1}), continue, end
                X = oo_.dr.(f{1});
                for r = 1:size(X, 1)
                    for c = 1:size(X, 2)
                        DR(end+1, :) = {id, f{1}, r, c, X(r, c)}; %#ok<SAGROW>
                    end
                end
            end
            for r = 1:M_.endo_nbr
                DR(end+1, :) = {id, 'order_var', r, 1, oo_.dr.order_var(r)}; %#ok<SAGROW>
            end
        end
    end
    CASES(end+1, :) = {id, strrep(regexprep(rows{ic, 3}, '\s+', ' '), ',', ';'), status, regexprep(strrep(msg, ',', ';'), '\s+', ' '), secs}; %#ok<SAGROW>
end

write_csv(fullfile(outdir, 'cases_exo.csv'), hdr, {'case', 'statements_after_model', 'run_status', 'message', 'seconds'}, CASES);
write_csv(fullfile(outdir, 'steady_state_exo.csv'), hdr, {'case', 'kind', 'variable', 'value'}, SS);
write_csv(fullfile(outdir, 'residuals_exo.csv'), hdr, {'case', 'equation', 'residual_real', 'residual_imag'}, RES);
write_csv(fullfile(outdir, 'eigenvalues_exo.csv'), hdr, {'case', 'index_by_modulus', 'real', 'imag', 'modulus'}, EIG);
write_csv(fullfile(outdir, 'dr_exo.csv'), hdr, {'case', 'field', 'row', 'column', 'value'}, DR);
fprintf('make_fixtures_exo finished: %d cases\n', size(rows, 1));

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
