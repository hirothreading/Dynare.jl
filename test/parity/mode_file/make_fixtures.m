% Fixtures for the mode_file parity test (see README.md). Run it through run_matlab.sh. Uses MATLAB
% Dynare 7.2 routines only; no expected values are typed in here.
%
% 1. fs2000_rho005 is estimated with newrat (mh_replic = 0); its mode file
%    (fs2000_rho005/Output/fs2000_rho005_mode.mat) is copied to the fixtures as
%    fs2000_rho005_mode.mat.
% 2. Variants of that file are written next to it (built from it, not typed in):
%    - fs2000_reversed_mode.mat:  the parameters in reverse order;
%    - fs2000_old_names_mode.mat: the shocks' standard deviations named without "stderr "
%      (mode files of older Dynare versions);
%    - fs2000_extra_mode.mat:     an extra parameter that the model doesn't estimate, with
%      nonzero Hessian terms linking it to the others (so that restricting the Hessian and
%      restricting its inverse differ);
%    - fs2000_partial_mode.mat:   the first four parameters and the extra one only.
% 3. For each of the first four files, the estimation command runs with mode_compute = 0,
%    mode_file = <file>, mh_replic = 0, and the mode, its covariance and the Laplace
%    approximation are recorded. All runs use riccati_tol = -1 (the full Kalman filter in every
%    period, as Dynare.jl).
% 4. For fs2000_partial_mode.mat with mode_compute = 5, the starting point of the mode search is
%    recorded (dynare_estimation_init.m's xparam1; with mode_compute = 0 MATLAB refuses this file).

outdir = getenv('OUT_DIR');
global M_ options_ oo_ estim_params_ bayestopt_

run_estimation('fs2000_newrat', 'estimation(datafile=''fs2000_data.csv'', nobs=192, mh_replic=0, plot_priors=0, nograph);');
copyfile(fullfile('fs2000_newrat', 'Output', 'fs2000_newrat_mode.mat'), 'fs2000_rho005_mode.mat');
m = load('fs2000_rho005_mode.mat');
n = numel(m.xparam1);

xparam1 = m.xparam1(end:-1:1); hh = m.hh(end:-1:1, end:-1:1); parameter_names = m.parameter_names(end:-1:1); fval = m.fval;
save('fs2000_reversed_mode.mat', 'xparam1', 'hh', 'parameter_names', 'fval');

xparam1 = m.xparam1; hh = m.hh; fval = m.fval;
parameter_names = regexprep(m.parameter_names, '^stderr ', '');
assert(~isequal(parameter_names, m.parameter_names), 'no stderr parameter in the mode file');
save('fs2000_old_names_mode.mat', 'xparam1', 'hh', 'parameter_names', 'fval');

hsd = sqrt(diag(m.hh));
c = 0.1 * hsd;                       % the extra parameter's Hessian terms
xparam1 = [m.xparam1; 0.5];
hh = [m.hh, c; c', 1];
parameter_names = [m.parameter_names; {'extra_param'}];
fval = m.fval;
save('fs2000_extra_mode.mat', 'xparam1', 'hh', 'parameter_names', 'fval');

k = [1:4, n + 1];
xparam1 = xparam1(k); hh = hh(k, k); parameter_names = parameter_names(k);
save('fs2000_partial_mode.mat', 'xparam1', 'hh', 'parameter_names', 'fval');

for f = {'fs2000_rho005_mode.mat', 'fs2000_reversed_mode.mat', 'fs2000_old_names_mode.mat', 'fs2000_extra_mode.mat', 'fs2000_partial_mode.mat'}
    copyfile(f{1}, fullfile(outdir, f{1}));
end

fid = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fprintf(fid, '# mode_file in MATLAB Dynare 7.2''s estimation command (see README.md). Written by make_fixtures.m; do not edit.\n');
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, 'case,quantity,i,j,name,value\n');
cases = {'as_saved', 'fs2000_rho005_mode'; 'reversed', 'fs2000_reversed_mode'; ...
         'old_names', 'fs2000_old_names_mode'; 'extra', 'fs2000_extra_mode'};
for c = 1:size(cases, 1)
    name = cases{c, 1};
    run_estimation(['fs2000_' name], sprintf('estimation(datafile=''fs2000_data.csv'', nobs=192, mh_replic=0, plot_priors=0, nograph, mode_compute=0, mode_file=%s);', cases{c, 2}));
    mode = oo_.posterior.optimization.mode;
    V = oo_.posterior.optimization.Variance;
    for i = 1:numel(mode)
        fprintf(fid, '%s,mode,%d,0,%s,%.17g\n', name, i, bayestopt_.name{i}, mode(i));
    end
    for i = 1:numel(mode)
        for j = 1:numel(mode)
            fprintf(fid, '%s,variance,%d,%d,%s,%.17g\n', name, i, j, bayestopt_.name{i}, V(i, j));
        end
    end
    fprintf(fid, '%s,laplace,0,0,,%.17g\n', name, oo_.MarginalDensity.LaplaceApproximation);
end

% the starting point of the mode search with fs2000_partial_mode.mat
options_.mode_file = 'fs2000_partial_mode';
options_.mode_compute = 5;
[~, ~, xparam1] = dynare_estimation_init(char(0, 0), M_.dname, 0, M_, options_, oo_, estim_params_, bayestopt_);
for i = 1:numel(xparam1)
    fprintf(fid, 'partial_start,start,%d,0,%s,%.17g\n', i, bayestopt_.name{i}, xparam1(i));
end
fclose(fid);
fprintf('make_fixtures: done\n');

function run_estimation(name, estimation_line)
% a copy of fs2000_rho005.mod with this estimation statement, and riccati_tol = -1
src = fileread('fs2000_rho005.mod');
lines = splitlines(src);
k = find(startsWith(strtrim(lines), 'estimation('));
assert(numel(k) == 1, 'one estimation statement expected');
lines{k} = sprintf('verbatim;\noptions_.riccati_tol = -1;\nend;\n%s', estimation_line);
fid = fopen([name '.mod'], 'w');
fprintf(fid, '%s\n', strjoin(lines, newline));
fclose(fid);
dynare(name, 'noclearall', 'nograph')
end
