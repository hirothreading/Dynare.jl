% MATLAB Dynare 7.2 reference fixtures for perfect_foresight_controlled_paths (README.md). Run through run_matlab.sh, in a
% temporary folder, on the stock Dynare 7.2 files. Runs every case of cases.txt (<base>.mod followed by the lines of the case)
% with dynare(); no expected value is typed in.
%
% Output (OUT_DIR):
%   fixtures.csv  ragged rows without header: case,object,name,v1,... (%.17g)
%                 endo_simul,<var> / exo_simul,<var>  oo_.endo_simul, oo_.exo_simul
%                 steady_state,<var>  oo_.steady_state
%                 error,max           oo_.deterministic_simulation.error
%                 controlled,<period>:<endo>:<exo>  oo_.deterministic_simulation.controlled_paths_by_period: value, learnt_in
%                 pfwee,<info>:<period>:<endo>:<exo>  oo_.pfwee.controlled_paths_by_period: value, learnt_in, for the
%                                     informational periods in which it changes
%                 sim1_endo,<var> ... sim2_exo,<var>, sim1_share,share  the partial simulations of the linearizations
%   info.csv      case,kind,value: failed (0/1); message (of the error); status, iterations, homotopy_iterations,
%                 homotopy_completion_share; pfwee_changes (the informational periods of the pfwee rows)
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
only = getenv('ONLY');
blocks = regexp(fileread('cases.txt'), '(?<=\n)### ', 'split');   % the first piece is the comment
fv = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fi = fopen(fullfile(outdir, 'info.csv'), 'w');
fx('header', fv, 'perfect_foresight_controlled_paths, ragged rows without header: case,object,name,values.', 'make_fixtures.m', stock);
fx('header', fi, 'Information on the runs with controlled paths: case,kind,value.', 'make_fixtures.m', stock);
for k = 2:numel(blocks)
    [header, tail] = strtok(blocks{k}, newline);
    f = strsplit(header, ',', 'CollapseDelimiters', false);
    [name, base, defines] = deal(f{:});
    if ~isempty(only) && ~ismember(name, strsplit(only, ',')), continue, end
    fid = fopen([name '.mod'], 'w'); fwrite(fid, [fileread([base '.mod']) newline tail]); fclose(fid);
    args = strsplit(strtrim(defines));
    args = args(~cellfun(@isempty, args));
    fx('clear');
    global M_ oo_ options_ %#ok<TLEV,REDEFGL>
    message = '';
    failed = 0;
    fprintf('\n##### case %s\n', name);
    try
        dynare(name, args{:}, 'noclearall', 'nolog', 'nograph');
    catch ME
        failed = 1;
        message = strtrim(regexprep(ME.message, '[\s,]+', ' '));
        fprintf('##### failed: %s\n', message);
    end
    fprintf(fi, '%s,failed,%d\n', name, failed);
    if failed
        fprintf(fi, '%s,message,%s\n', name, message);
        continue
    end
    d = oo_.deterministic_simulation;
    fprintf(fi, '%s,status,%d\n', name, d.status);
    for f = {'iterations', 'homotopy_iterations', 'homotopy_completion_share'}
        if isfield(d, f{1}), fprintf(fi, '%s,%s,%.17g\n', name, f{1}, d.(f{1})); end
    end
    fx('row', fv, [name ',error,max'], d.error);
    paths('endo_simul', oo_.endo_simul, M_.endo_names, fv, name);
    paths('exo_simul', oo_.exo_simul', M_.exo_names, fv, name);
    paths('steady_state', oo_.steady_state, M_.endo_names, fv, name);
    controlled('controlled', '', d.controlled_paths_by_period, fv, name);
    for s = {'sim1', 'sim2'}
        if isfield(d, s{1})
            paths([s{1} '_endo'], d.(s{1}).endo_simul, M_.endo_names, fv, name);
            paths([s{1} '_exo'], d.(s{1}).exo_simul', M_.exo_names, fv, name);
            fx('row', fv, [name ',' s{1} '_share,share'], d.(s{1}).homotopy_completion_share);
        end
    end
    if isfield(oo_, 'pfwee')
        c = oo_.pfwee.controlled_paths_by_period;
        changes = [];
        for info = 1:size(c, 2)
            if info == 1 || ~isequal(c(:, info), c(:, info-1))
                changes(end+1) = info; %#ok<SAGROW>
                controlled('pfwee', sprintf('%d:', info), c(:, info), fv, name);
            end
        end
        fprintf(fi, '%s,pfwee_changes,%s\n', name, strjoin(arrayfun(@num2str, changes, 'UniformOutput', false), ' '));
    end
end
fclose(fv); fclose(fi);
fprintf('make_fixtures: done\n');

function paths(object, x, names, fv, name)
    for i = 1:numel(names)
        v = x(i, :);
        if ~isreal(v)
            fx('row', fv, sprintf('%s,%s_imaginary,%s', name, object, names{i}), imag(v));
            v = real(v);
        end
        fx('row', fv, sprintf('%s,%s,%s', name, object, names{i}), v);
    end
end

function controlled(object, prefix, c, fv, name)
    global M_
    for p = 1:numel(c)
        for i = 1:numel(c(p).exogenize_id)
            fx('row', fv, sprintf('%s,%s,%s%d:%s:%s', name, object, prefix, p, M_.endo_names{c(p).exogenize_id(i)}, ...
                                  M_.exo_names{c(p).endogenize_id(i)}), [c(p).values(i), c(p).learnt_in(i)]);
        end
    end
end
