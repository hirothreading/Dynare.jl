% Measured noise of MATLAB's decision rules for ONE model of the sweep (the criterion for
% ill-conditioned test points, ../measured_noise.jl): runs every o<K>.mod of the current folder (copied
% there by run_matlab_noise.sh), then solves the model again with resol (the call of stoch_simul.m) at
% the base parameters and 4 times with every entry p of M_.params replaced by p*(1 + 1e-13*s) (s = +-1,
% drawn once from a fixed seed; a parameter equal to 0 gets 1e-13*s). M_.Sigma_e is not perturbed (the
% shocks block's values; a standard deviation given by a parameter was copied into Sigma_e when the
% shocks block ran). A parameter that the steady_state_model block reassigns from others loses its own
% nudge (resol's evaluate_steady_state recomputes it). move = max over the 4 runs of
% |value(perturbed) - value(base)| for every compared fixture value of make_fixtures.m: oo_.dr.ys, the
% sampled entries F(1:s:end) of each decision-rule field and its summary (sum, sum of |.|, max |.|).
% The base must reproduce the committed fixture fixtures/<id>.csv bit for bit, by dynare's own run and by
% the resol call of the perturbed runs; a case where it does not is not measured (row noise_status
% `failed: the base does not reproduce ...`, no moves: the test keeps its present mark). Except at order 3
% (decision of 2026-12-22): MATLAB's k-order solver does not repeat itself bit for bit, so when every
% lower-order case of the fixture reproduced it bit for bit in this session (the same platform), the base
% of the move is the committed fixture value and MATLAB's run-to-run spread counts as part of its noise
% (noise_status `ok_fixture_base`); the rows `case,F,values_repeat`, `case,F,summary_repeat` and
% `case,ys,repeat` give, for the audit only, the largest |value - fixture| over 4 unperturbed re-solves.
% Orders 1 and 2 never use the fixture as base. With DRYRUN=1 a
% mismatch is only printed and the moves are measured anyway, for trying the script on another platform
% than the fixture's: such output is not a fixture.
%
% Environment: MODEL (the id), FIXTURE (the committed fixtures/<id>.csv), OUT_DIR (where <id>.csv goes),
% CASES (optional: o1,o3 limits the orders), DRYRUN (optional).
% Output rows (case = o1, o2, o3): `case,noise_status,<ok | failed: reason>`, `case,ys,move,...`,
% `case,F,values_move,...` (same entries as `case,F,values`), `case,F,summary_move,sum,sumabs,maxabs`.
% Uses MATLAB Dynare 7.2 routines only; no value is typed in here.

addpath(pwd);
model = getenv('MODEL');
outdir = getenv('OUT_DIR');
fixture = getenv('FIXTURE');
dryrun = strcmp(getenv('DRYRUN'), '1');
assert(~isempty(model) && ~isempty(outdir) && ~isempty(fixture), 'MODEL, OUT_DIR and FIXTURE must be set');
SEED = 20261222;   % fixed in advance (2026-12-22), recorded in the output header
NRUNS = 4;
REL = 1e-13;
fields = {'ghx', 'ghu', 'ghxx', 'ghxu', 'ghuu', 'ghs2', 'ghxxx', 'ghxxu', 'ghxuu', 'ghuuu', 'ghxss', 'ghuss'};
committed = read_fixture(fixture);
mods = dir('o*.mod');
names = sort({mods.name});
if ~isempty(getenv('CASES')), names = names(ismember(erase(names, '.mod'), strsplit(getenv('CASES'), ','))); end
perturb = @(v, s) (v ~= 0) .* v .* (1 + REL * s) + (v == 0) .* (REL * s);
outfile = fullfile(outdir, [model '.csv']);
fid = fopen(outfile, 'w');
fprintf(fid, '# %s: measured noise of the decision-rule fixtures (criterion of ../../measured_noise.jl): %d runs, M_.params times (1 + %g s), signs for each case from a new RandStream(''mt19937ar'', ''Seed'', %d): 2 * (rand(numel(M_.params), %d) > 0.5) - 1 (printed below)\n', ...
        model, NRUNS, REL, SEED, NRUNS);
fprintf(fid, '# Written by make_noise.m; do not edit. Dynare %s, MATLAB %s, %s, %s%s\n', dynare_version(), version, computer, ...
        char(datetime('today', 'Format', 'yyyy-MM-dd')), ifelse(dryrun, ' (DRYRUN: not a fixture)', ''));
fprintf(fid, 'case,field,kind,values\n');
reproduced = struct();   % case => whether its base reproduced the fixture bit for bit in this session
for k = 1:numel(names)
    cs = names{k}(1:end-4);
    fx('clear');
    t0 = tic;
    try
        evalin('base', sprintf('dynare %s noclearall nograph nolog', cs));
    catch ME
        fprintf(fid, '%s,noise_status,failed: dynare: %s\n', cs, regexprep(ME.message, '[\r\n,]+', ' '));
        continue
    end
    M_ = evalin('base', 'M_'); oo_ = evalin('base', 'oo_'); options_ = evalin('base', 'options_');
    np = numel(M_.params);
    % a new stream for each case (local: Dynare's own stream is not touched), so that the signs don't depend on CASES
    stream = RandStream('mt19937ar', 'Seed', SEED);
    S = 2 * (rand(stream, np, NRUNS) > 0.5) - 1;
    fprintf(fid, '# %s: M_.params %s\n', cs, strjoin(cellstr(M_.param_names)', ' '));
    for q = 1:NRUNS
        fprintf(fid, '# %s: signs of run %d: %s\n', cs, q, strjoin(arrayfun(@(v) sprintf('%d', v), S(:, q)', 'UniformOutput', false), ' '));
    end
    % base: dynare's own result, and the same solve as the perturbed runs
    own = values_of(oo_.dr, oo_.dr.ys, fields);
    [base, why] = solve(M_, options_, oo_, fields);
    mism = {};
    if ~isempty(why)
        mism{end+1} = ['base solve: ' why];
    else
        mism = [mism, compare(base, own, 'resol vs stoch_simul')];
    end
    mism = [mism, compare(own, committed.(cs), 'stoch_simul vs fixture')];
    % MATLAB's own repeatability: the same solve once more at the base parameters (informative row
    % `case,repeat,max,<largest |difference|>`; the k-order solver of Dynare 7.2 was found not to repeat
    % itself bit for bit at order 3)
    if isempty(why)
        [again, why2] = solve(M_, options_, oo_, fields);
        if isempty(why2)
            fx('row', fid, [cs ',repeat,max'], largest_difference(again, base));
        end
    end
    K = str2double(cs(2:end));
    reproduced.(cs) = isempty(mism);
    fixture_base = false;
    if ~isempty(mism)
        msg = sprintf('%s %s: the base does not reproduce: %s', model, cs, strjoin(mism, '; '));
        % order 3 (decision of 2026-12-22): MATLAB's k-order solver does not repeat itself bit for bit, so
        % the committed fixture value is the base, when this session is on the fixture's platform: every
        % lower-order case of the fixture ran in this session and reproduced it bit for bit
        lower_cases = committed_cases(committed, K);
        same_platform = ~isempty(lower_cases) && all(cellfun(@(c) isfield(reproduced, c) && reproduced.(c), lower_cases));
        if ~dryrun && K == 3 && isempty(why) && same_platform
            fixture_base = true;
            fprintf('FIXTURE BASE %s (lower orders %s reproduced)\n', msg, strjoin(lower_cases, ' '));
        else
            fprintf('%s %s\n', ifelse(dryrun, 'DRYRUN', 'NOT MEASURED'), msg);
            if ~dryrun
                % stop for this case: no move is written, the test keeps the case's present mark
                why_not = '';
                if K == 3
                    why_not = sprintf(' (fixture base not used: lower-order cases %s reproduced: %s)', ...
                                      strjoin(lower_cases, ' '), mat2str(same_platform));
                end
                fprintf(fid, '%s,noise_status,failed: the base does not reproduce the fixture%s: %s\n', cs, why_not, ...
                        regexprep(strjoin(mism, '; '), '[\r\n,]+', ' '));
                continue
            end
            fprintf(fid, '# DRYRUN: %s\n', regexprep(msg, '[\r\n]+', ' '));
        end
    end
    if isempty(why)
        if fixture_base
            ref = committed.(cs);
        else
            ref = base;
        end
        [mv, status] = moves(M_, options_, oo_, fields, S, ref, perturb);
        if fixture_base && strcmp(status, 'ok')
            status = 'ok_fixture_base';
            % for the audit only: 4 unperturbed re-solves against the fixture (MATLAB's run-to-run spread)
            [rp, rstatus] = moves(M_, options_, oo_, fields, zeros(size(S)), ref, perturb);
            if ~strcmp(rstatus, 'ok'), rp = []; fprintf(fid, '# %s: repeat runs: %s\n', cs, rstatus); end
        end
    else
        status = ['failed: base: ' why];
    end
    fprintf(fid, '%s,noise_status,%s\n', cs, regexprep(status, '[\r\n,]+', ' '));
    if startsWith(status, 'ok')
        fx('row', fid, [cs ',ys,move'], mv.ys);
        if strcmp(status, 'ok_fixture_base') && ~isempty(rp), fx('row', fid, [cs ',ys,repeat'], rp.ys); end
        for f = 1:numel(fields)
            if ~isfield(mv, [fields{f} '_values']), continue, end
            fx('row', fid, sprintf('%s,%s,values_move', cs, fields{f}), mv.([fields{f} '_values']));
            fx('row', fid, sprintf('%s,%s,summary_move', cs, fields{f}), mv.([fields{f} '_summary']));
            if strcmp(status, 'ok_fixture_base') && ~isempty(rp)
                fx('row', fid, sprintf('%s,%s,values_repeat', cs, fields{f}), rp.([fields{f} '_values']));
                fx('row', fid, sprintf('%s,%s,summary_repeat', cs, fields{f}), rp.([fields{f} '_summary']));
            end
        end
    end
    fprintf('CASE %s noise %s (%.1f s)\n', cs, status, toc(t0));
end
fclose(fid);
fprintf('make_noise: done %s\n', model);

% the compared values of make_fixtures.m: ys, and per field the sampled entries and the summary
function v = values_of(dr, ys, fields)
CAP = 2000;   % as make_fixtures.m
v = struct('ys', ys(:)');
for f = 1:numel(fields)
    if ~isfield(dr, fields{f}) || isempty(dr.(fields{f})), continue, end
    A = dr.(fields{f});
    n = numel(A);
    s = max(1, ceil(n / CAP));
    v.([fields{f} '_values']) = reshape(A(1:s:n), 1, []);
    v.([fields{f} '_summary']) = [sum(A(:)), sum(abs(A(:))), max(abs(A(:)))];
    v.([fields{f} '_dims']) = size(A);
end
end

% resol at M_'s parameters, as stoch_simul.m calls it; why = '' or the reason it failed
function [v, why] = solve(M_, options_, oo_, fields)
v = struct(); why = '';
try
    dr = set_state_space(oo_.dr, M_);
    [dr, info] = resol(0, M_, options_, dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
catch ME
    why = regexprep(ME.message, '[\r\n,]+', ' ');
    return
end
if info(1)
    why = sprintf('info %d', info(1));
    return
end
v = values_of(dr, dr.ys, fields);
end

% move = max over the runs (columns of S) of |value(run) - ref|, for every value of ref (the keys of
% values_of; the dims keys must be equal); status 'ok' or 'failed: ...'
function [mv, status] = moves(M_, options_, oo_, fields, S, ref, perturb)
mv = struct();
status = 'ok';
keys = fieldnames(ref);
for q = 1:size(S, 2)
    Mp = M_;
    Mp.params = perturb(M_.params, S(:, q));
    [p, why] = solve(Mp, options_, oo_, fields);
    if ~isempty(why), status = ['failed: run ' num2str(q) ': ' why]; return, end
    if ~isempty(setdiff(keys, fieldnames(p))), status = sprintf('failed: run %d: other fields', q); return, end
    for j = 1:numel(keys)
        a = p.(keys{j}); b = ref.(keys{j});
        if ~isequal(size(a), size(b)) || ~isequal(isfinite(a), isfinite(b)) || ...
                (endsWith(keys{j}, '_dims') && ~isequal(a, b))
            status = sprintf('failed: run %d: %s changes shape or finiteness', q, keys{j}); return
        end
        d = abs(a - b); d(~isfinite(b)) = 0;
        if q == 1, mv.(keys{j}) = d; else, mv.(keys{j}) = max(mv.(keys{j}), d); end
    end
end
end

% the cases of the fixture below order K that MATLAB solved (a decision rule is stored)
function c = committed_cases(committed, K)
c = {};
f = fieldnames(committed);
for j = 1:numel(f)
    if str2double(f{j}(2:end)) < K && isfield(committed.(f{j}), 'ghx_values'), c{end+1} = f{j}; end %#ok<AGROW>
end
c = sort(c);
end

% the largest |a - b| over the values of b (NaN where the structure differs)
function m = largest_difference(a, b)
m = 0;
k = fieldnames(b);
for j = 1:numel(k)
    if ~isfield(a, k{j}) || ~isequal(size(a.(k{j})), size(b.(k{j}))), m = NaN; return, end
    d = abs(a.(k{j}) - b.(k{j}));
    d(isnan(a.(k{j})) & isnan(b.(k{j}))) = 0;
    m = max([m, d(:)']);
end
end

% mismatches between two value structs (bitwise, NaN equal to NaN), restricted to the keys of b
function m = compare(a, b, what)
m = {};
k = fieldnames(b);
for j = 1:numel(k)
    if ~isfield(a, k{j}), m{end+1} = sprintf('%s: %s missing', what, k{j}); continue, end %#ok<AGROW>
    if ~isequaln(a.(k{j}), b.(k{j}))
        if isequal(size(a.(k{j})), size(b.(k{j})))
            m{end+1} = sprintf('%s: %s differs by up to %.3g', what, k{j}, max(abs(a.(k{j}) - b.(k{j})))); %#ok<AGROW>
        else
            m{end+1} = sprintf('%s: %s size', what, k{j}); %#ok<AGROW>
        end
    end
end
end

% committed fixture rows as value structs per case (keys of values_of)
function c = read_fixture(file)
c = struct();
lines = splitlines(fileread(file));
for k = 1:numel(lines)
    l = lines{k};
    if isempty(l) || l(1) == '#' || startsWith(l, 'case,field'), continue, end
    f = strsplit(l, ',', 'CollapseDelimiters', false);
    cs = f{1};
    if ~isfield(c, cs), c.(cs) = struct(); end
    switch f{2}
        case {'status', 'seconds', 'order', 'endo_names', 'order_var', 'state_var'}
            continue
        case 'ys'
            c.(cs).ys = str2double(f(4:end));
        otherwise
            if any(strcmp(f{3}, {'values', 'summary', 'dims'}))
                c.(cs).([f{2} '_' f{3}]) = str2double(f(4:end));
            end
    end
end
end

function r = ifelse(c, a, b)
if c, r = a; else, r = b; end
end
