% MATLAB Dynare 7.2 reference fixtures for the block shock_paths (README.md). Run through run_matlab.sh, in a temporary folder, on
% the stock Dynare 7.2 files. Runs every case of cases.txt (<base>.mod followed by the lines of the case) with dynare(); no
% expected value is typed in.
%
% Output (OUT_DIR):
%   fixtures.csv  ragged rows without header: case,object,name,v1,... (%.17g)
%                 endo_simul,<var> / exo_simul,<var>  oo_.endo_simul, oo_.exo_simul
%                 steady_state,<var> / exo_steady_state,<var>  oo_.steady_state, oo_.exo_steady_state
%                 initial_steady_state,<var> / initial_exo_steady_state,<var>  the same with oo_.initial_* (if they are set)
%                 error,max           oo_.deterministic_simulation.error
%                 controlled,<period>:<endo>:<exo>  oo_.deterministic_simulation.controlled_paths_by_period: value, learnt_in
%                 pfwee,<info>:<period>:<endo>:<exo>  oo_.pfwee.controlled_paths_by_period: value, learnt_in, for the
%                                     informational periods in which it changes
%                 shocks_info,<info>:<var>  oo_.pfwee.shocks_info, all the periods, and
%                 terminal_info,<info>:<var>  oo_.pfwee.terminal_info, for the informational periods in which one of them changes
%                 sim1_endo,<var> ... sim2_exo,<var>, sim1_share,share  the partial simulations of the linearizations
%   info.csv      case,kind,value: failed (0/1); message (of the error); status, iterations, homotopy_iterations,
%                 homotopy_completion_share; pfwee_changes (the informational periods of the pfwee rows); info_changes (those of
%                 the shocks_info and terminal_info rows); warning (the last warning of the setup, when it is Dynare's)
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
only = getenv('ONLY');
blocks = regexp(fileread('cases.txt'), '(?<=\n)### ', 'split');   % the first piece is the comment
fv = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fi = fopen(fullfile(outdir, 'info.csv'), 'w');
fx('header', fv, 'shock_paths, ragged rows without header: case,object,name,values.', 'make_fixtures.m', stock);
fx('header', fi, 'Information on the runs with shock_paths: case,kind,value.', 'make_fixtures.m', stock);
for k = 2:numel(blocks)
    [header, tail] = strtok(blocks{k}, newline);
    f = strsplit(header, ',', 'CollapseDelimiters', false);
    [name, base, defines] = deal(f{:});
    if ~isempty(only) && ~ismember(name, strsplit(only, ',')), continue, end
    fid = fopen([name '.mod'], 'w'); fwrite(fid, [fileread([base '.mod']) newline tail]); fclose(fid);
    args = cellfun(@(d) ['-D' d], strsplit(strtrim(defines)), 'UniformOutput', false);
    if isempty(strtrim(defines)), args = {}; end
    fx('clear');
    global M_ oo_ options_ %#ok<TLEV,REDEFGL>
    message = '';
    failed = 0;
    lastwarn('');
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
    w = lastwarn;
    if startsWith(w, 'perfect_foresight'), fprintf(fi, '%s,warning,%s\n', name, regexprep(w, '[\s,]+', ' ')); end
    d = oo_.deterministic_simulation;
    if isfield(d, 'status')
        fprintf(fi, '%s,status,%d\n', name, d.status);
        for f = {'iterations', 'homotopy_iterations', 'homotopy_completion_share'}
            if isfield(d, f{1}), fprintf(fi, '%s,%s,%.17g\n', name, f{1}, d.(f{1})); end
        end
        fx('row', fv, [name ',error,max'], d.error);
    end
    paths('endo_simul', oo_.endo_simul, M_.endo_names, fv, name);
    paths('exo_simul', oo_.exo_simul', M_.exo_names, fv, name);
    paths('steady_state', oo_.steady_state, M_.endo_names, fv, name);
    paths('exo_steady_state', oo_.exo_steady_state, M_.exo_names, fv, name);
    if ~isempty(oo_.initial_steady_state)
        paths('initial_steady_state', oo_.initial_steady_state, M_.endo_names, fv, name);
        paths('initial_exo_steady_state', oo_.initial_exo_steady_state, M_.exo_names, fv, name);
    end
    if isfield(d, 'controlled_paths_by_period')
        controlled('controlled', '', d.controlled_paths_by_period, fv, name);
    end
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
        s = oo_.pfwee.shocks_info;
        t = oo_.pfwee.terminal_info;
        changes = [];
        for info = 1:size(t, 2)
            if info == 1 || ~isequaln(s(:, :, info), s(:, :, info-1)) || ~isequaln(t(:, info), t(:, info-1))
                changes(end+1) = info; %#ok<SAGROW>
                for i = 1:M_.exo_nbr
                    fx('row', fv, sprintf('%s,shocks_info,%d:%s', name, info, M_.exo_names{i}), s(i, :, info));
                    fx('row', fv, sprintf('%s,terminal_info,%d:%s', name, info, M_.exo_names{i}), t(i, info));
                end
            end
        end
        fprintf(fi, '%s,info_changes,%s\n', name, strjoin(arrayfun(@num2str, changes, 'UniformOutput', false), ' '));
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
