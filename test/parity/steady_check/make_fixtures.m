% make_fixtures.m -- MATLAB Dynare 7.2 reference fixtures for `steady` and `check`
% (Dynare.jl parity test material; see README.md).
%
% Run through run_matlab.sh (it copies this folder's *.m / *.mod files to a temporary
% folder, sets OUT_DIR, and calls this script in batch mode).
%
% For every case the script writes a .mod file (the models of this folder, or variants of
% them made here by replacing the final `steady...;` line), runs it with
% `dynare(<model>, 'noclearall', 'nograph')`, and records what MATLAB did:
%   cases.csv         one row per case: status ok/error, message, options in force, seconds
%   steady_state.csv  oo_.steady_state by variable (and, for the base cases, the start vector
%                     that `steady` was given, taken from a run of the same model without steady)
%   residuals.csv     residuals of the static model at the resulting oo_.steady_state
%   params.csv        M_.params before (run without steady) and after `steady`
%   check.csv         `check`: forward-looking count, eigenvalues > 1, rank condition result
%   eigenvalues.csv   `check`: eigenvalues sorted by modulus (the comparison is order free)
%   variants/*.mod    the variant models generated here
% Expected values are never typed by hand: the initval of variant p02 is built from the
% steady state that MATLAB computed for the complete-block model (case b01).

addpath(pwd);
outdir = getenv('OUT_DIR');
if isempty(outdir), outdir = pwd; end
if ~exist(fullfile(outdir, 'variants'), 'dir'), mkdir(fullfile(outdir, 'variants')); end

global M_ oo_ options_

[~, host] = system('hostname -s'); host = strtrim(host);
machine = sprintf('%s, %s, MATLAB %s', 'Apple M4 arm64', computer, version);
dyn = 'Dynare 7.2';
hasOpt = false;
try, hasOpt = logical(user_has_matlab_license('optimization_toolbox')); catch, end
hdr = {sprintf('# MATLAB %s reference fixtures for steady/check; machine: %s; Optimization Toolbox available: %d', dyn, machine, hasOpt), ...
       '# tolerance guidance: steady state and residuals 1e-8 relative/absolute for converged cases; see README.md'};

ok_text = @(s) strrep(strrep(strrep(s, sprintf('\n'), ' '), ',', ';'), '"', '''');

C = struct('id', {}, 'model', {}, 'call', {}, 'group', {}, 'status', {}, 'msg', {}, 'algo', {}, ...
           'tolf', {}, 'tolx', {}, 'maxit', {}, 'flag', {}, 'secs', {});
SS = {}; RES = {}; PAR = {}; CHK = {}; EIG = {};

% ------------------------------------------------------------------------------------------
% Case table: id, model (file in this folder), group, replacement for the final steady line,
% text inserted before it.  An empty replacement keeps the model file unchanged (base case).
% ------------------------------------------------------------------------------------------
cases = {
 'b01_example3ss_analytical', 'example3ss_analytical', 'base', '', ''
 'b02_example3ss',            'example3ss',            'base', '', ''
 'b03_example3ss_partial',    'example3ss_partial',    'base', '', ''
 'b04_Gali_2015_chapter_2',   'Gali_2015_chapter_2',   'base', '', ''
 'b05_Jermann_1998',          'Jermann_1998',          'base', '', ''
 'b06_Sims_2012_RBC',         'Sims_2012_RBC',         'base', '', ''
 'b07_Gali_2015_chapter_6_5', 'Gali_2015_chapter_6_5', 'base', '', ''
 'b08_RBC_baseline_welfare',  'RBC_baseline_welfare',   'base', '', ''
 'p01_partial_nocheck',       'example3ss_partial', 'partial', 'steady(nocheck);', ''
 'p02_partial_initval_other_true', 'example3ss_partial', 'partial', 'steady;', '@INITVAL_P02@'
 'p03_gali2_nu_start03',      'Gali_2015_chapter_2', 'partial', 'steady;', sprintf('initval;\nnu = 0.3;\nend;\n')
 'p04_gali2_nu_start0',       'Gali_2015_chapter_2', 'partial', 'steady;', sprintf('initval;\nnu = 0;\nend;\n')
 'p05_gali2_nu_start03_nocheck', 'Gali_2015_chapter_2', 'partial', 'steady(nocheck);', sprintf('initval;\nnu = 0.3;\nend;\n')
 'p06_analytical_initval_ignored', 'example3ss_analytical', 'partial', 'steady;', sprintf('initval;\ny = 5;\nc = 5;\nk = 50;\nh = 5;\na = 1;\nb = 1;\nend;\n')
 'n00_default',               'example3ss', 'numeric', 'steady;', ''
 'n01_tolf_1e12',             'example3ss', 'numeric', 'steady(tolf=1e-12);', ''
 'n02_tolf_1e4',              'example3ss', 'numeric', 'steady(tolf=1e-4);', ''
 'n03_tolx_1e2',              'example3ss', 'numeric', 'steady(tolx=1e-2);', ''
 'n04_tolx_1e12',             'example3ss', 'numeric', 'steady(tolx=1e-12);', ''
 'n05_maxit1',                'example3ss', 'numeric', 'steady(maxit=1);', ''
 'n06_maxit3',                'example3ss', 'numeric', 'steady(maxit=3);', ''
 'n07_maxit10',               'example3ss', 'numeric', 'steady(maxit=10);', ''
 'n08_noprint',               'example3ss', 'numeric', 'steady(noprint);', ''
 'n09_nocheck',               'example3ss', 'numeric', 'steady(nocheck);', ''
 'n10_markowitz0_3',          'example3ss', 'numeric', 'steady(markowitz=0.3);', ''
 'n11_non_zero',              'example3ss', 'numeric', 'steady(non_zero);', ''
 'a00_solve_algo0',  'example3ss', 'algo', 'steady(solve_algo=0);', ''
 'a01_solve_algo1',  'example3ss', 'algo', 'steady(solve_algo=1);', ''
 'a02_solve_algo2',  'example3ss', 'algo', 'steady(solve_algo=2);', ''
 'a03_solve_algo3',  'example3ss', 'algo', 'steady(solve_algo=3);', ''
 'a04_solve_algo4',  'example3ss', 'algo', 'steady(solve_algo=4);', ''
 'a05_solve_algo5',  'example3ss', 'algo', 'steady(solve_algo=5);', ''
 'a06_solve_algo6',  'example3ss', 'algo', 'steady(solve_algo=6);', ''
 'a07_solve_algo7',  'example3ss', 'algo', 'steady(solve_algo=7);', ''
 'a08_solve_algo8',  'example3ss', 'algo', 'steady(solve_algo=8);', ''
 'a09_solve_algo9',  'example3ss', 'algo', 'steady(solve_algo=9);', ''
 'a10_solve_algo10', 'example3ss', 'algo', 'steady(solve_algo=10);', ''
 'a11_solve_algo11', 'example3ss', 'algo', 'steady(solve_algo=11);', ''
 'a12_solve_algo12', 'example3ss', 'algo', 'steady(solve_algo=12);', ''
 'a13_solve_algo13', 'example3ss', 'algo', 'steady(solve_algo=13);', ''
 'a14_solve_algo14', 'example3ss', 'algo', 'steady(solve_algo=14);', ''
 'a15_solve_algo15', 'example3ss', 'algo', 'steady(solve_algo=15);', ''
 'h00_homotopy_mode0', 'example3ss_homotopy', 'homotopy', 'steady(tolf=1e-12, homotopy_mode=0);', ''
 'h01_homotopy_mode1', 'example3ss_homotopy', 'homotopy', 'steady(tolf=1e-12, homotopy_mode=1, homotopy_steps=5);', ''
 'h02_homotopy_mode2', 'example3ss_homotopy', 'homotopy', 'steady(tolf=1e-12, homotopy_mode=2, homotopy_steps=5);', ''
 'h03_homotopy_mode3', 'example3ss_homotopy', 'homotopy', 'steady(tolf=1e-12, homotopy_mode=3, homotopy_steps=10);', ''
 'h04_homotopy_mode4', 'example3ss_homotopy', 'homotopy', 'steady(tolf=1e-12, homotopy_mode=4);', ''
 'h05_homotopy_with_block', 'example3ss_analytical', 'homotopy', 'steady(homotopy_mode=1, homotopy_steps=5);', sprintf('homotopy_setup;\ntheta, 2.0, 2.95;\nend;\n')
};

p02_text = '';   % filled after b01 has run

tmp_fname = @(s) s;
for ic = 1:size(cases, 1)
    id = cases{ic, 1}; model = cases{ic, 2}; group = cases{ic, 3};
    repl = cases{ic, 4}; ins = cases{ic, 5};
    src = fileread([model '.mod']);
    if isempty(repl)
        text = src; runname = model; call = '(model file unchanged)';
        % the last line `steady...;` of the model file
        tok = regexp(src, '^(steady(\([^)]*\))?;)\s*$', 'tokens', 'lineanchors');
        if ~isempty(tok), call = tok{end}{1}; end
    else
        if strcmp(ins, '@INITVAL_P02@')
            ins = p02_text;
        end
        base = src;
        if ~isempty(strfind(ins, 'initval;'))
            base = regexprep(base, '^initval;[^\n]*\n(.*\n)*?end;', '', 'lineanchors');
        end
        text = regexprep(base, '^steady(\([^)]*\))?;[ \t]*$', '@@REPL@@', 'lineanchors');
        text = strrep(text, '@@REPL@@', [ins repl]);
        runname = id; call = repl;
        fid = fopen(fullfile(outdir, 'variants', [id '.mod']), 'w'); fprintf(fid, '%s', text); fclose(fid);
    end
    fid = fopen([runname '.mod'], 'w'); fprintf(fid, '%s', text); fclose(fid);

    start = []; pre_params = []; pnames = {};
    if strcmp(group, 'base')
        % pre-run: the same model without `steady`/`check`, to get the start vector and parameters
        pre = regexprep(src, '^(steady(\([^)]*\))?;|check;)[ \t]*$', '', 'lineanchors');
        prename = [model '_pre'];
        fid = fopen([prename '.mod'], 'w'); fprintf(fid, '%s', pre); fclose(fid);
        rp = run_case(prename);
        if strcmp(rp.status, 'ok')
            start = oo_.steady_state; pre_params = M_.params; pnames = M_.param_names;
        end
    end

    r = run_case(runname);
    ccase = struct('id', id, 'model', model, 'call', call, 'group', group, 'status', r.status, ...
                   'msg', ok_text(r.msg), 'algo', r.algo, 'tolf', r.tolf, 'tolx', r.tolx, ...
                   'maxit', r.maxit, 'flag', r.flag, 'secs', r.secs);
    C(end+1) = ccase; %#ok<SAGROW>
    fprintf('CASE %s: %s %s\n', id, r.status, r.msg);
    for ip = 1:numel(pnames)
        PAR(end+1, :) = {id, pnames{ip}, pre_params(ip), M_.params(ip)}; %#ok<SAGROW>
    end
    if any(strcmp(group, {'partial', 'homotopy'})) && isstruct(M_) && isfield(M_, 'params')
        for ip = 1:numel(M_.params)   % no pre-run for variants: before_steady is NaN
            PAR(end+1, :) = {id, M_.param_names{ip}, NaN, M_.params(ip)}; %#ok<SAGROW>
        end
    end

    if isstruct(oo_) && isfield(oo_, 'steady_state') && isstruct(M_) && numel(oo_.steady_state) == M_.endo_nbr
        for iv = 1:M_.endo_nbr
            s0 = NaN; if ~isempty(start), s0 = start(iv); end
            SS(end+1, :) = {id, M_.endo_names{iv}, oo_.steady_state(iv), s0, double(strcmp(r.status, 'ok'))}; %#ok<SAGROW>
        end
        % residuals of the static model at the resulting steady state
        try
            z = evaluate_static_model(oo_.steady_state, [oo_.exo_steady_state; oo_.exo_det_steady_state], ...
                                      M_.params, M_, options_);
            names = eq_names();
            for ie = 1:numel(z)
                RES(end+1, :) = {id, ie, names{ie}, real(z(ie)), imag(z(ie))}; %#ok<SAGROW>
            end
        catch ME
            fprintf('  residual evaluation failed: %s\n', ME.message);
        end
    end

    % check, for the runs that produced a steady state
    if strcmp(r.status, 'ok') && (~strcmp(group, 'algo') || strcmp(id, 'a04_solve_algo4'))
        try
            [ev, result, cinfo] = check_quiet();
            o = options_; o.order = 1; if isempty(o.qz_criterium), o.qz_criterium = 1 + 1e-6; end
            dr = set_state_space(oo_.dr, M_);
            [dr, rinfo] = resol(1, M_, o, dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
            edim = NaN; fr = NaN;
            if isfield(dr, 'edim'), edim = dr.edim; end
            if isfield(dr, 'full_rank'), fr = double(dr.full_rank); end
            CHK(end+1, :) = {id, M_.nsfwrd, edim, fr, double(result), cinfo(1), rinfo(1), numel(ev), o.qz_criterium}; %#ok<SAGROW>
            [m, ord] = sort(abs(ev));
            for k = 1:numel(ev)
                EIG(end+1, :) = {id, k, real(ev(ord(k))), imag(ev(ord(k))), m(k)}; %#ok<SAGROW>
            end
        catch ME
            fprintf('  check failed for %s: %s\n', id, ME.message);
        end
    end

    if strcmp(id, 'b01_example3ss_analytical')
        % build the initval of variant p02 from MATLAB's own steady state of the complete block:
        % c, k, h at their solution; y, a, b deliberately wrong (they are overwritten by the block)
        vn = M_.endo_names; ys = oo_.steady_state;
        gv = @(n) ys(strcmp(vn, n));
        p02_text = sprintf('initval;\ny = 7;\nc = %.17g;\nk = %.17g;\nh = %.17g;\na = 0.3;\nb = 0.3;\nend;\n', gv('c'), gv('k'), gv('h'));
    end
end

% ------------------------------------------------------------------------------------------
% write the CSV files
% ------------------------------------------------------------------------------------------
cc = arrayfun(@(c) {c.id, c.model, c.group, c.call, c.status, c.algo, c.tolf, c.tolx, c.maxit, c.flag, c.secs, c.msg}, C, 'UniformOutput', false);
write_csv(fullfile(outdir, 'cases.csv'), hdr, ...
    {'case', 'model', 'group', 'steady_call', 'status', 'solve_algo', 'solve_tolf', 'solve_tolx', 'steady_maxit', 'steadystate_flag', 'seconds', 'message'}, ...
    vertcat(cc{:}));
write_csv(fullfile(outdir, 'steady_state.csv'), hdr, {'case', 'variable', 'value', 'start_value', 'steady_ok'}, SS);
write_csv(fullfile(outdir, 'residuals.csv'), hdr, {'case', 'equation', 'name', 'residual_real', 'residual_imag'}, RES);
write_csv(fullfile(outdir, 'params.csv'), hdr, {'case', 'parameter', 'before_steady', 'after_steady'}, PAR);
write_csv(fullfile(outdir, 'check.csv'), hdr, {'case', 'n_forward', 'n_eig_gt_1', 'full_rank', 'check_result', 'check_info', 'resol_info', 'n_eig', 'qz_criterium'}, CHK);
write_csv(fullfile(outdir, 'eigenvalues.csv'), hdr, {'case', 'index_by_modulus', 'real', 'imag', 'modulus'}, EIG);
fprintf('make_fixtures finished: %d cases\n', numel(C));

% ==========================================================================================
function r = run_case(name)
global M_ oo_ options_
t0 = tic;
r = struct('status', 'ok', 'msg', '', 'algo', NaN, 'tolf', NaN, 'tolx', NaN, 'maxit', NaN, 'flag', NaN, 'secs', NaN);
M_ = []; oo_ = []; options_ = [];
try
    dynare(name, 'noclearall', 'nograph');
catch ME
    r.status = 'error'; r.msg = ME.message;
end
r.secs = toc(t0);
try
    r.algo = options_.solve_algo; r.tolf = options_.solve_tolf; r.tolx = options_.solve_tolx;
    r.maxit = options_.steady.maxit; r.flag = options_.steadystate_flag;
catch
end
end

function names = eq_names()
global M_
names = cell(M_.eq_nbr, 1);
for i = 1:M_.eq_nbr, names{i} = ''; end
if isfield(M_, 'equations_tags') && ~isempty(M_.equations_tags)
    tg = M_.equations_tags;
    for k = 1:size(tg, 1)
        if strcmp(tg{k, 2}, 'name') && tg{k, 1} <= M_.eq_nbr
            names{tg{k, 1}} = strrep(tg{k, 3}, ',', ';');
        end
    end
end
end

function [ev, result, info] = check_quiet()
global M_ oo_ options_
o = options_; o.noprint = true;
[ev, result, info] = check(M_, o, oo_);
end

function write_csv(file, hdr, cols, rows)
fid = fopen(file, 'w');
fprintf(fid, '%s\n%s\n', hdr{1}, hdr{2});
fprintf(fid, '%s\n', strjoin(cols, ','));
for i = 1:size(rows, 1)
    parts = cell(1, size(rows, 2));
    for j = 1:size(rows, 2)
        v = rows{i, j};
        if ischar(v)
            parts{j} = strrep(v, ',', ';');
        else
            parts{j} = sprintf('%.17g', v);
        end
    end
    fprintf(fid, '%s\n', strjoin(parts, ','));
end
fclose(fid);
end
