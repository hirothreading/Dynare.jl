% make_fixtures.m -- MATLAB Dynare 7.2 reference fixtures for the `resid` command
% (see README.md). Run through run_matlab.sh.
%
% `resid` stores nothing in oo_: it prints (display_static_residuals.m, called from the
% generated driver). The script therefore records
%   * the printed block (evalc of the dynare run, cut at "Residuals of the static equations"),
%     in printed/<case>.txt;
%   * the residual vector z returned by display_static_residuals(M_, options_, oo_) called
%     again on the final state (the same call the driver makes), unthresholded, and the value
%     the print-out shows (zero when |z| < solve_tolf/100);
%   * oo_.steady_state / M_.params after the run, to show what `resid` does NOT change.
% Every case ends with the `resid...;` statement, so the final state is the one printed.

addpath(pwd);
outdir = getenv('OUT_DIR');
if isempty(outdir), outdir = pwd; end
if ~exist(fullfile(outdir, 'variants'), 'dir'), mkdir(fullfile(outdir, 'variants')); end
if ~exist(fullfile(outdir, 'printed'), 'dir'), mkdir(fullfile(outdir, 'printed')); end
global M_ oo_ options_

machine = sprintf('%s, %s, MATLAB %s', 'Apple M4 arm64', computer, version);
hdr = {sprintf('# MATLAB Dynare 7.2 reference fixtures for resid; machine: %s', machine), ...
       '# shown = value printed by resid (0 below solve_tolf/100); raw = display_static_residuals output; tolerance 1e-10 absolute on raw for non-zero entries'};

% id, model file, text inserted before the final tail, tail (statements that end the file)
endval_text = sprintf('endval;\nc = 0.5;\nk = 0.5;\ny = 0.5;\na = 0;\nend;\n');
cases = {
 'r01_rbc_wrong_initval',        'resid_rbc',            '', 'resid;'
 'r02_rbc_wrong_initval_nonzero','resid_rbc',            '', 'resid(non_zero);'
 'r03_rbc_after_steady',         'resid_rbc',            '', sprintf('steady;\nresid;')
 'r04_rbc_after_steady_nonzero', 'resid_rbc',            '', sprintf('steady;\nresid(non_zero);')
 'r05_rbc_endval_present',       'resid_rbc',            endval_text, 'resid;'
 'r06_example3ss_initval',       'example3ss',           '', 'resid;'
 'r07_partial_block_initval',    'example3ss_partial',   '', 'resid;'
 'r08_complete_block_wrong_initval','example3ss_analytical', sprintf('initval;\ny = 5;\nc = 5;\nk = 50;\nh = 5;\na = 1;\nb = 1;\nend;\n'), 'resid;'
 'r09_gali2_partial_block',      'Gali_2015_chapter_2',  '', 'resid;'
 'r10_gali2_nu_start03',         'Gali_2015_chapter_2',  sprintf('initval;\nnu = 0.3;\nend;\n'), 'resid;'
 'r11_external_steadystate_file','RBC_baseline_welfare', '', 'resid;'
 'r12_partial_block_nonzero',     'example3ss_partial',   '', 'resid(non_zero);'
};

RAW = {}; CASES = {}; STATE = {};
for ic = 1:size(cases, 1)
    id = cases{ic, 1}; model = cases{ic, 2}; ins = cases{ic, 3}; tail = cases{ic, 4};
    src = fileread([model '.mod']);
    base = regexprep(src, '^(steady(\([^)]*\))?;|check;)[ \t]*$', '', 'lineanchors');
    text = [strtrim(base) sprintf('\n\n') ins tail sprintf('\n')];
    if strcmp(model, 'RBC_baseline_welfare')
        runname = model;           % the external file is found by the model name
    else
        runname = id;
        fid = fopen(fullfile(outdir, 'variants', [id '.mod']), 'w'); fprintf(fid, '%s', text); fclose(fid);
    end
    if strcmp(model, 'RBC_baseline_welfare')
        fid = fopen(fullfile(outdir, 'variants', [id '.mod']), 'w'); fprintf(fid, '%s', text); fclose(fid);
    end
    fid = fopen([runname '.mod'], 'w'); fprintf(fid, '%s', text); fclose(fid);

    M_ = []; oo_ = []; options_ = [];
    status = 'ok'; msg = '';
    out = '';
    try
        out = evalc('dynare(runname, ''noclearall'', ''nograph'')');
    catch ME
        status = 'error'; msg = ME.message;
    end
    k = strfind(out, 'Residuals of the static equations');
    printed = '';
    if ~isempty(k)
        printed = out(k(end):end);
        e = strfind(printed, 'Total computing time');
        if ~isempty(e), printed = printed(1:e(1)-1); end
        printed = strtrim(printed);
    end
    fid = fopen(fullfile(outdir, 'printed', [id '.txt']), 'w'); fprintf(fid, '%s\n', printed); fclose(fid);
    fprintf('CASE %s: %s %s\n', id, status, msg);
    if strcmp(status, 'ok')
        z = display_static_residuals(M_, options_, oo_);
        names = cell(numel(z), 1);
        for i = 1:numel(z), names{i} = ''; end
        if ~isempty(M_.equations_tags)
            tg = M_.equations_tags;
            for q = 1:size(tg, 1)
                if strcmp(tg{q, 2}, 'name'), names{tg{q, 1}} = strrep(tg{q, 3}, ',', ';'); end
            end
        end
        thr = options_.solve_tolf / 100;
        for i = 1:numel(z)
            shown = z(i); if abs(z(i)) < thr, shown = 0; end
            RAW(end+1, :) = {id, i, names{i}, real(z(i)), real(shown)}; %#ok<SAGROW>
        end
        for i = 1:M_.endo_nbr
            STATE(end+1, :) = {id, M_.endo_names{i}, oo_.steady_state(i)}; %#ok<SAGROW>
        end
        CASES(end+1, :) = {id, model, strrep(tail, sprintf('\n'), ' '), status, options_.steady.non_zero, options_.solve_tolf, ...
                           options_.steadystate_flag, M_.eq_nbr}; %#ok<SAGROW>
    else
        CASES(end+1, :) = {id, model, strrep(tail, sprintf('\n'), ' '), status, NaN, NaN, NaN, NaN}; %#ok<SAGROW>
    end
end

write_csv(fullfile(outdir, 'cases.csv'), hdr, {'case', 'model', 'tail_statements', 'status', 'non_zero_flag', 'solve_tolf', 'steadystate_flag', 'n_equations'}, CASES);
write_csv(fullfile(outdir, 'residuals.csv'), hdr, {'case', 'equation', 'name', 'raw', 'shown'}, RAW);
write_csv(fullfile(outdir, 'state_after_resid.csv'), hdr, {'case', 'variable', 'oo_steady_state'}, STATE);
fprintf('make_fixtures finished: %d cases\n', size(cases, 1));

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
