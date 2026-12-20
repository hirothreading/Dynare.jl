% Fixtures for the smoother parity test (see README.md). Run it through run_matlab.sh. Uses MATLAB
% Dynare 7.2 routines only; no expected values are typed in here.
%
% fs2000_rho005 at MATLAB's posterior mode (../mode_file/fs2000_rho005_mode.mat, mode_compute = 0),
% estimation options smoother, consider_all_endogenous, filter_step_ahead = [1:3], smoothed_state_uncertainty, and
% riccati_tol = -1 (the full Kalman filter in every period, as Dynare.jl). Written to
% fixtures_fs2000.csv: oo_.SmoothedVariables, UpdatedVariables, FilteredVariables,
% FilteredVariablesKStepAhead, SmoothedShocks, and the diagonal of oo_.Smoother.State_uncertainty
% (all periods) with the full matrix in periods 1, 96 and 192.

outdir = getenv('OUT_DIR');
global M_ options_ oo_

src = fileread('fs2000_rho005.mod');
lines = splitlines(src);
k = find(startsWith(strtrim(lines), 'estimation('));
assert(numel(k) == 1, 'one estimation statement expected');
lines{k} = sprintf(['verbatim;\noptions_.riccati_tol = -1;\nend;\n' ...
                    'estimation(datafile=''fs2000_data.csv'', nobs=192, mh_replic=0, plot_priors=0, nograph, ' ...
                    'mode_compute=0, mode_file=fs2000_rho005_mode, smoother, consider_all_endogenous, filter_step_ahead=[1:3], smoothed_state_uncertainty);']);
fid = fopen('fs2000_smoother.mod', 'w');
fprintf(fid, '%s\n', strjoin(lines, newline));
fclose(fid);
dynare('fs2000_smoother', 'noclearall', 'nograph')
full.M = M_; full.oo = oo_; full.options = options_;
write_csv(fullfile(outdir, 'fixtures_fs2000.csv'), '', full, [1 2 3]);

% the same with smoother_redux (smoother on the restricted state vector, the other variables reconstructed);
% fixtures_fs2000_redux.csv has k-step steps 1 and 3 only (size), and redux_checks.txt compares it with the full run
tmp = strrep(strjoin(lines, newline), 'smoother, consider_all_endogenous', 'smoother, smoother_redux, consider_all_endogenous');
assert(~contains(strjoin(lines, newline), 'smoother_redux'));
fid = fopen('fs2000_smoother_redux.mod', 'w'); fprintf(fid, '%s\n', tmp); fclose(fid);
clear global M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info estimation_info
global M_ options_ oo_
dynare('fs2000_smoother_redux', 'noclearall', 'nograph')
red.M = M_; red.oo = oo_; red.options = options_;
write_csv(fullfile(outdir, 'fixtures_fs2000_redux.csv'), ', smoother_redux run', red, [1 3]);
fid = fopen(fullfile(outdir, 'redux_checks.txt'), 'w');
fprintf(fid, '# smoother_redux versus the full smoother, fs2000_rho005 at the mode (riccati_tol = -1). Written by make_fixtures.m; do not edit.\n');
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
for f = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables', 'SmoothedShocks'}
    nm = fieldnames(full.oo.(f{1})); d = 0;
    for i = 1:numel(nm), d = max(d, max(abs(full.oo.(f{1}).(nm{i}) - red.oo.(f{1}).(nm{i})))); end
    fprintf(fid, 'oo_.%s: max abs difference redux - full = %.3g\n', f{1}, d);
end
fprintf(fid, 'oo_.FilteredVariablesKStepAhead: max abs difference = %.3g\n', max(abs(full.oo.FilteredVariablesKStepAhead(:) - red.oo.FilteredVariablesKStepAhead(:))));
Uf = full.oo.Smoother.State_uncertainty; Ur = red.oo.Smoother.State_uncertainty;
D = abs(Uf - Ur);
[m, ix] = max(D(:)); [i, j, t] = ind2sub(size(D), ix);
fprintf(fid, 'oo_.Smoother.State_uncertainty: max abs difference = %.3g at (%s, %s, period %d), full %.6g, redux %.6g; period 1: %.3g; period %d: %.3g\n', ...
    m, M_.endo_names{i}, M_.endo_names{j}, t, Uf(i,j,t), Ur(i,j,t), max(max(D(:,:,1))), size(D,3), max(max(D(:,:,end))));
dg = zeros(size(D,1), 1);
for i = 1:size(D,1), dg(i) = max(abs(squeeze(D(i,i,:)))); end
fprintf(fid, 'max over periods of the abs diagonal difference, by variable:\n');
for i = 1:size(D,1), fprintf(fid, '  %s %.3g\n', M_.endo_names{i}, dg(i)); end
fprintf(fid, 'number of State_uncertainty entries (i,j,t) differing by more than 1e-10: %d of %d\n', sum(D(:) > 1e-10), numel(D));
fclose(fid);
fprintf('make_fixtures: done\n');

function write_csv(file, label, r, steps)
M_ = r.M; oo_ = r.oo; options_ = r.options;

fid = fopen(file, 'w');
fprintf(fid, '# Smoother of MATLAB Dynare 7.2''s estimation command, fs2000_rho005 at the mode%s (see README.md). Written by make_fixtures.m; do not edit.\n', label);
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, 'field,name,step,period,name2,value\n');
for f = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables'}
    names = fieldnames(oo_.(f{1}));
    for i = 1:numel(names)
        v = oo_.(f{1}).(names{i});
        for t = 1:numel(v)
            fprintf(fid, '%s,%s,0,%d,,%.17g\n', f{1}, names{i}, t, v(t));
        end
    end
end
names = fieldnames(oo_.SmoothedShocks);
for i = 1:numel(names)
    v = oo_.SmoothedShocks.(names{i});
    for t = 1:numel(v)
        fprintf(fid, 'SmoothedShocks,%s,0,%d,,%.17g\n', names{i}, t, v(t));
    end
end
K = oo_.FilteredVariablesKStepAhead;   % (steps, endogenous in declaration order, periods)
for s = 1:size(K, 1)
    step = options_.filter_step_ahead(s);
    if ~ismember(step, steps), continue, end
    for i = 1:size(K, 2)
        for t = 1:size(K, 3)
            fprintf(fid, 'FilteredVariablesKStepAhead,%s,%d,%d,,%.17g\n', M_.endo_names{i}, step, t, K(s, i, t));
        end
    end
end
U = oo_.Smoother.State_uncertainty;    % (endogenous, endogenous, periods), declaration order
for t = 1:size(U, 3)
    for i = 1:size(U, 1)
        fprintf(fid, 'State_uncertainty,%s,0,%d,%s,%.17g\n', M_.endo_names{i}, t, M_.endo_names{i}, U(i, i, t));
    end
end
for t = [1 96 192]
    for i = 1:size(U, 1)
        for j = 1:size(U, 1)
            if i ~= j
                fprintf(fid, 'State_uncertainty,%s,0,%d,%s,%.17g\n', M_.endo_names{i}, t, M_.endo_names{j}, U(i, j, t));
            end
        end
    end
end
fclose(fid);
end
