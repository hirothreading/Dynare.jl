% MATLAB Dynare 7.2 reference fixtures for the command identification at orders 2 and 3 (README.md). Run through run_matlab.sh, in a temporary folder. For every model of cases.txt a .mod
% file is written with the identification commands of its cases, one after the other, and run by dynare() twice: with the stock files of Dynare 7.2 and with the corrections of corrected_order23.m
% and of ../identification_strength/recorded_identification.m. What is compared comes from the second run; stock.csv says where the first one gives something else, or fails.
% No expected value is typed in.
%
% Output (OUT_DIR):
%   <case>.mat    header, params, mode, report (what the command prints) and for each criterion (moments, spectrum, minimal, reducedform, dynamic, hess: the strength) its fields; dDYNAMIC: rows
%                 (row, parameter, value); of the models of more than 20 variables dREDUCEDFORM of 5 parameters only (reducedform_parameters: the first three and the last two); sample: that of prior_mc;
%                 normals, prior: the random numbers that MATLAB drew (the normal numbers times 1e6)
%                 noise: for the modes with finite differences and at order 3 (README.md), how far the same numbers move (the measured-noise criterion of ../measured_noise.jl): the largest |perturbed - base| over 4 runs in which every
%                 parameter of the model and every studied parameter p is replaced by p*(1 + 1e-13*s) (1e-13*s for p = 0), s = +-1, when analysis.m starts (../identification/nudge_point.m, seed 20261222)
%   margins.csv   case,criterion,rank,tolerance,s_1,s_rank,s_rank+1,largest row below tol_deriv,smallest above,tol_deriv: how far the rank and the choice of the rows are from a decision by rounding
%   gaps.csv      model,order,field,gap stock,gap corrected: the largest difference of the Jacobian of the moments and of the Gram matrix of the spectrum between mode -1 (finite differences) and the
%                 analytic mode, over the largest element of the column: with the stock files and with the corrected ones
%   stock.csv     case,ERROR,message where the stock files fail; case,criterion,field,stock,corrected: the ranks that differ; case,criterion,field,gap: the largest difference over the largest element
%   seconds.csv   case,stock,corrected: how long the command took
stock = use_stock_dynare72();
global IDENT_OUT %#ok<GVMIS>
outdir = getenv('OUT_DIR');
only = strsplit(getenv('ONLY'), ',');
lines = strsplit(strtrim(fileread('cases.txt')), newline);
C = cell(0, 4);
for k = 1:numel(lines)
    if startsWith(lines{k}, '#'), continue, end
    C(end+1, :) = strtrim(strsplit(lines{k}, '|', 'CollapseDelimiters', false)); %#ok<SAGROW>
end
if ~isempty(only{1}), C = C(ismember(C(:, 1), only), :); end
runs = unique(strcat(C(:, 2), '|', C(:, 3)), 'stable');
R = struct();
global IDENT_NUDGE %#ok<GVMIS>
for pass = 1:6
IDENT_NUDGE = max(0, pass-2);
if pass <= 2
    recorded_identification(pass == 2);
    corrected_order23(pass == 2);
end
if pass == 2, add_nudge(); end
for r = 1:numel(runs)
    in = find(strcmp(strcat(C(:, 2), '|', C(:, 3)), runs{r}))';
    if pass > 2, in = in(cellfun(@(n) isfield(R(2).(n), 'mode') && with_noise(R(2).(n)), C(in, 1))); end
    % a case that fails ends its .mod file: the ones after it run in a new one
    while ~isempty(in)
        text = '';
        for d = strsplit(C{in(1), 3})
            if ~isempty(d{1}), text = [text '@#define ' strrep(d{1}, '=', ' = ') newline]; end %#ok<AGROW>
        end
        text = [text fileread([C{in(1), 2} '.mod']) newline]; %#ok<AGROW>
        for i = in
            text = [text 'verbatim;' newline 'options_ident = struct(); options_.nograph = 1; ident_store23(''start'', ''' C{i, 1} ''', M_); fprintf(''\n##### ' C{i, 1} '\n''); time_ident = tic;' newline 'end;' newline ...
                    'identification(' C{i, 4} ');' newline 'verbatim;' newline 'IDENT_OUT_seconds(''' C{i, 1} ''', toc(time_ident)); fprintf(''\n#####\n''); ident_store23(''end'', ''' C{i, 1} ''', M_);' newline 'end;' newline]; %#ok<AGROW>
        end
        name = ['run_' C{in(1), 1}];
        fid = fopen([name '.mod'], 'w'); fwrite(fid, text); fclose(fid);
        fx('clear');
        clear lyapunov_symm dyn_first_order_solver pruned_SS.pruned_state_space_system
        fprintf('\n===== pass %d: %s (%s)\n', pass, runs{r}, strjoin(C(in, 1), ' '));
        ME = [];
        IDENT_OUT = struct('done', {{}}, 'seconds', struct());
        out = evalc('try, dynare(name, ''noclearall'', ''nolog'', ''nograph'', ''params_derivs_order=1''); catch ME, end');
        % the progress messages of wait_bar
        out = regexprep(out, '[\x08]+', '');
        out = regexprep(out, 'Brute force collinearity for \d+ parameters\. +\d+% done', '');
        out = regexprep(out, '(MC identification checks|Monte Carlo identification checks|Simulated moment uncertainty)[^\n]*?\d+% done', '');
        parts = regexp(out, '##### (\w+)\n(.*?)\n#####\n', 'tokens');
        for p = 1:numel(parts), IDENT_OUT.results.(parts{p}{1}).report = parts{p}{2}; end
        done = ismember(C(in, 1), IDENT_OUT.done);
        for i = in(done), R(pass).(C{i, 1}) = IDENT_OUT.results.(C{i, 1}); R(pass).(C{i, 1}).seconds = IDENT_OUT.seconds.(C{i, 1}); end
        in = in(~done);
        if ~isempty(ME)
            fprintf('##### %s failed: %s\n', runs{r}, getReport(ME, 'extended', 'hyperlinks', 'off'));
            fprintf('%s\n', out(max(1, end-1500):end));
            if isempty(in), break, end
            where = '';
            if ~isempty(ME.stack), where = sprintf('[%s:%d] ', ME.stack(1).name, ME.stack(1).line); end
            R(pass).(C{in(1), 1}) = struct('error', [where strtrim(regexprep(ME.message, '\s+', ' '))]);
            in = in(2:end);
        elseif ~isempty(in)
            error('make_fixtures: %s did not run', C{in(1), 1});
        end
    end
end
end
status = [stock ', with the changes of corrected_order23.m and recorded_identification.m'];
heads = {'margins', 'How far the ranks and the rows are from rounding: case,criterion,rank,tolerance,s_1,s_rank,s_rank+1,largest row below,smallest row above,tol_deriv'; 
         'gaps', 'Mode -1 against the analytic mode: model,order,criterion,gap with the stock files,gap with the corrected files'; 'stock', 'Where the stock files give another result'; 'seconds', 'Seconds: case,stock,corrected'};
f = struct();
for k = 1:size(heads, 1)
    f.(heads{k, 1}) = fopen(fullfile(outdir, [heads{k, 1} '.csv']), 'w');
    fx('header', f.(heads{k, 1}), heads{k, 2}, 'make_fixtures.m', status);
end
criteria = {'moments', 'spectrum', 'minimal', 'reducedform', 'dynamic', 'hess'};
for i = 1:size(C, 1)
    name = C{i, 1};
    a = R(1).(name);
    b = R(2).(name);
    if isfield(a, 'error'), fprintf(f.stock, '%s,ERROR,%s\n', name, a.error); end
    if isfield(b, 'error'), fprintf(f.stock, '%s,ERROR with the corrections,%s\n', name, b.error); continue, end
    for k = 1:size(b.margins, 1), fprintf(f.margins, '%s,%s,%d%s\n', name, b.margin_names{k}, b.margins(k, 1), sprintf(',%.3g', b.margins(k, 2:end), b.rows_margin.(b.margin_names{k}))); end
    if isfield(a, 'seconds'), fprintf(f.seconds, '%s,%.2f,%.2f\n', name, a.seconds, b.seconds); end
    if ~isfield(a, 'error')
        if ~isequal(a.report, b.report), fprintf(f.stock, '%s,report\n', name); end
        for c = criteria(1:5)   % (not the strength: other random numbers)
            if ~isfield(a, c{1}) || ~isfield(b, c{1}), continue, end
            [x, y] = deal(a.(c{1}), b.(c{1}));
            for q = intersect(fieldnames(x), fieldnames(y))'
                [u, v] = deal(x.(q{1}), y.(q{1}));
                if iscell(u) || isequaln(u, v), continue, end
                if ismember(q{1}, {'rank', 'ino'}), fprintf(f.stock, '%s,%s,%s,%d,%d\n', name, c{1}, q{1}, u, v); continue, end
                if ~isequal(size(u), size(v)), fprintf(f.stock, '%s,%s,%s,other size\n', name, c{1}, q{1}); continue, end
                fprintf(f.stock, '%s,%s,%s,%.2g\n', name, c{1}, q{1}, full(max(abs(double(u(:)) - double(v(:))))/max(abs(double(v(:))))));
            end
        end
    end
    F = b;
    F.header = sprintf('Results of identification(%s). Written by make_fixtures.m; do not edit. Dynare %s, MATLAB %s, %s, %s. Dynare files: %s', C{i, 4}, dynare_version(), version, computer, ...
                       char(datetime('today', 'Format', 'yyyy-MM-dd')), status);
    if isfield(F, 'dynamic') && isfield(F.dynamic, 'dDYNAMIC'), [p, q, v] = find(F.dynamic.dDYNAMIC); F.dynamic.dDYNAMIC = [p(:) q(:) v(:)]; F.dynamic.DYNAMIC = full(F.dynamic.DYNAMIC); end
    for c = criteria
        if ~isfield(F, c{1}), continue, end
        for q = fieldnames(F.(c{1}))', if islogical(F.(c{1}).(q{1})), F.(c{1}).(q{1}) = double(F.(c{1}).(q{1})); end, end
    end
    if isfield(F, 'reducedform') && isfield(F.reducedform, 'dREDUCEDFORM') && size(F.reducedform.dREDUCEDFORM, 1) > 5000
        n = numel(F.params);
        F.reducedform_parameters = [1:3 n-1 n];
        F.reducedform.dREDUCEDFORM = F.reducedform.dREDUCEDFORM(:, F.reducedform_parameters);
    end
    kinds = F.inputs(:, 1);
    n = F.inputs(strcmp(kinds, 'normals'), 2);
    if ~isempty(n), F.normals = cat(3, n{:}); end
    n = F.inputs(strcmp(kinds, 'prior'), 2);
    if ~isempty(n), F.prior = cat(2, n{:}); end
    if with_noise(F)
        for c = criteria
            if ~isfield(b, c{1}), continue, end
            for q = {'MOMENTS', 'REDUCEDFORM', 'DYNAMIC', 'dMOMENTS', 'dREDUCEDFORM', 'dDYNAMIC', 'dSPECTRUM', 'dSPECTRUM_NO_MEAN', 'dMINIMAL', 'singular_values', 'Mco', 'Pco'}
                if ~isfield(b.(c{1}), q{1}), continue, end
                base = b.(c{1}).(q{1});
                move = zeros(size(base));
                for k = 3:6
                    x = R(k).(name).(c{1}).(q{1});
                    if ~isequal(size(x), size(base)), move(:) = NaN; break, end
                    move = max(move, full(abs(x - base)));
                end
                % (of the dynamic model: the elements that are not zero)
                if strcmp(q{1}, 'dDYNAMIC'), move = move(sub2ind(size(move), F.dynamic.dDYNAMIC(:, 1), F.dynamic.dDYNAMIC(:, 2))); end
                if strcmp(q{1}, 'dREDUCEDFORM') && isfield(F, 'reducedform_parameters'), move = move(:, F.reducedform_parameters); end
                F.noise.(c{1}).(q{1}) = single(move);
            end
        end
    end
    F = rmfield(F, {'inputs', 'margin_names', 'rows_margin', 'margins', 'seconds'});
    save(fullfile(outdir, [name '.mat']), '-struct', 'F', '-v7');
end
pairs = {'as2007', 2, 'moments', 'as2007_2', 'as2007_2_mode_m1'; 'as2007', 2, 'spectrum', 'as2007_2', 'as2007_2_mode_m1'; 'as2007', 3, 'moments', 'as2007_3', 'as2007_3_mode_m1';
         'as2007', 3, 'spectrum', 'as2007_3', 'as2007_3_spectrum_m1'; 'BrockMirman', 3, 'moments', 'brock_3', 'brock_3_mode_m1'; 'BrockMirman', 3, 'spectrum', 'brock_3', 'brock_3_mode_m1'};
for k = 1:size(pairs, 1)
    if ~all(isfield(R, pairs(k, 4:5))), continue, end
    field = 'dMOMENTS';
    if strcmp(pairs{k, 3}, 'spectrum'), field = 'dSPECTRUM_NO_MEAN'; end
    gap = nan(1, 2);
    for pass = 1:2
        [x, y] = deal(R(pass).(pairs{k, 4}).(pairs{k, 3}).(field), R(pass).(pairs{k, 5}).(pairs{k, 3}).(field));
        gap(pass) = max(max(abs(x - y))./max(max(abs(x)), 1e-6*max(abs(x(:)))));
    end
    fprintf(f.gaps, '%s,%d,%s,%.2g,%.2g\n', pairs{k, 1:2}, field, gap);
end
structfun(@fclose, f);
fprintf('make_fixtures: done\n');

function yes = with_noise(b)
% the results listed as ill conditioned (README.md): finite differences, and order 3 without the strength (whose random numbers would be others)
yes = b.mode < 0 || (contains(b.report, '(order=3)') && ~isfield(b, 'normals') && ~any(strcmp(b.inputs(:, 1), 'normals')));
end

function add_nudge()
% adds the perturbation of nudge_point.m to the copy of +identification/analysis.m that recorded_identification.m has made
file = fullfile('+identification', 'analysis.m');
src = fileread(file);
at = strfind(src, 'if ~isempty(estim_params_)');
assert(~isempty(at), 'make_fixtures: anchor not found');
fid = fopen(file, 'w');
fwrite(fid, [src(1:at(1)-1) '[params, M_.params] = nudge_point(params, M_.params);' newline src(at(1):end)]);
fclose(fid);
clear functions %#ok<CLFUNC>
rehash path
end
