% How far MATLAB's own likelihood and fit move at the draws of the cases sw_fit, ls_fit and ls_lik_only under the perturbation of the measured-noise criterion (../measured_noise.jl). Run it through
% run_matlab.sh make_noise, on the machine of the fixtures. No value is typed in.
%
% make_fixtures.m runs 5 times on the case, without figures: a base run, which must reproduce the committed fixtures bit for bit, and 4 runs in which every parameter p of the model
% (M_.params) and every estimated parameter of each draw is replaced by p*(1 + 1e-13*s) (1e-13*s for p = 0), s = +-1, when the draws are evaluated (a copy of
% prior_posterior_statistics_core.m in the current folder, with one added line). Signs: RandStream('mt19937ar', 'Seed', 20261222), 2*(rand(n, 4) > 0.5) - 1, a column per run,
% the parameters of the model first.
% noise.csv: case,field,rows,columns,v,...: the largest |perturbed - base| over the 4 runs, for the fields of fixtures.csv.
stock = use_stock_dynare72();
global GSA_NUDGE
outdir = getenv('OUT_DIR'); here = pwd;
use_replaced_dynare72('estimation/prior_posterior_statistics_core.m', {'opts_local = options_;', '[M_.params, x] = gsa_nudge(M_.params, x); opts_local = options_;'});
fid = fopen('gsa_nudge.m', 'w');
fprintf(fid, ['function [p, x] = gsa_nudge(p, x)\nglobal GSA_NUDGE\nif GSA_NUDGE == 0, return, end\nn = numel(p);\ns = 2*(rand(RandStream(''mt19937ar'', ''Seed'', 20261222), n + size(x, 2), 4) > 0.5) - 1;\n' ...
              's = 1e-13*s(:, GSA_NUDGE);\np = p.*(1 + s(1:n)) + (p == 0).*s(1:n);\nx = x.*(1 + s(n+1:end)'') + (x == 0).*s(n+1:end)'';\nend\n']);
fclose(fid);
fields = {'logpo2', 'likelihood', 'rmse_MC', 'r2_MC'}; fields = [fields, strcat(fields, '.sum')];
setenv('NOGRAPH', '1');
% with the cases before them in the same .mod file: MATLAB's random numbers follow
setenv('ONLY', 'sw_redform,sw_fit,ls_fit,ls_neighborhood,ls_lik_only');
names = {'sw_fit', 'ls_fit', 'ls_lik_only'};
for q = 0:4
    GSA_NUDGE = q;
    folder = fullfile(here, sprintf('nudge%d', q)); mkdir(folder); setenv('OUT_DIR', folder);
    run_fixtures();
    for c = 1:numel(names)
        R = read_rows(fullfile(folder, 'fixtures.csv'), names{c}, fields);
        if q == 0
            assert(isequaln(R, read_rows(fullfile(here, 'fixtures.csv'), names{c}, fields)), 'make_noise: the base run of %s does not reproduce the fixtures', names{c});
            base{c} = R; move{c} = cellfun(@(v) zeros(size(v)), R, 'UniformOutput', false); %#ok<SAGROW>
        else
            move{c} = cellfun(@(m, v, b) max(m, abs(v - b)), move{c}, R, base{c}, 'UniformOutput', false); %#ok<SAGROW>
        end
    end
end
fid = fopen(fullfile(outdir, 'noise.csv'), 'w');
fprintf(fid, '# MATLAB %s, %s, Dynare %s, %s\n', version, computer, dynare_version(), stock);
for c = 1:numel(names)
    for k = 1:numel(fields)
        if isempty(move{c}{k}), continue, end
        fprintf(fid, '%s,%s,%d,%d', names{c}, fields{k}, size(move{c}{k})); fprintf(fid, ',%.4g', move{c}{k}); fprintf(fid, '\n');
    end
end
fclose(fid);
disp('make_noise: done')

function run_fixtures()
make_fixtures;
end

function R = read_rows(file, name, fields)
lines = strsplit(fileread(file), newline); R = cell(1, numel(fields));
for l = lines
    f = strsplit(l{1}, ',');
    k = numel(f) > 4 && strcmp(f{1}, name); if ~k, continue, end
    k = find(strcmp(f{2}, fields));
    if ~isempty(k), R{k} = reshape(str2double(f(5:end)), str2double(f{3}), str2double(f{4})); end
end
end
