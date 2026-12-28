% MATLAB Dynare 7.2 reference fixtures for model_comparison (README.md). Run through run_matlab.sh, in a temporary folder, on
% the stock Dynare 7.2 files. No expected value is typed in.
%
% Output (OUT_DIR):
%   matlab_results/<model>_results.mat  the results files of MATLAB's estimations: that of cmp_a as Dynare saves it, of the others
%                 only oo_.MarginalDensity and oo_.mle_mode (what model_comparison.m reads)
%   sw_full_mode.mat, sw_restricted_mode.mat, nkm_linear_mode.mat   MATLAB's modes (mode_compute = 4), cmp_nan_mode.mat (below)
%   fixtures.csv  case,model,field,value: oo_.Model_Comparison after the commands of the case (cases.txt; the cases empty_priors*
%                 call model_comparison.m with no priors; cmp_compare_<k>: after the k-th command of cmp_compare.mod alone; sw, nkm:
%                 sw_restricted.mod, nkm_occbin.mod)
%   info.csv      case,kind,value: failed (0/1), message (of the error)
%   tables.txt    what the commands print, after a line '## case'
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
root = pwd;
addpath(root);
global oo_ SNAPSHOTS

% ---- the estimations
run_model('cmp_a');
run_model('cmp_b');
% a Hessian that is not positive definite: that of cmp_b's mode file with the sign of an element of its diagonal changed
m = load('cmp_b/Output/cmp_b_mode.mat');
m.hh(1, 1) = -m.hh(1, 1);
save('cmp_nan_mode.mat', '-struct', 'm');
run_model('cmp_nan');
assert(isnan(oo_.MarginalDensity.LaplaceApproximation), 'cmp_nan has a Laplace approximation');
run_model('cmp_ml');
assert(isfield(oo_, 'mle_mode') && ~isfield(oo_, 'MarginalDensity'));
% cmp_compare.mod with a snapshot of oo_.Model_Comparison after each command
SNAPSHOTS = {};
write_file('mc_snapshot.m', ['global oo_ SNAPSHOTS' newline 'SNAPSHOTS{end+1} = struct();' newline ...
    'if isfield(oo_, ''Model_Comparison''), SNAPSHOTS{end} = oo_.Model_Comparison; oo_ = rmfield(oo_, ''Model_Comparison''); end' newline]);
original = fileread('cmp_compare.mod');
write_file('cmp_compare.mod', regexprep(original, '(?m)^(model_comparison [^;]*;)', '$1\nmc_snapshot;'));
run_model('cmp_compare');
snapshots = SNAPSHOTS;
assert(numel(snapshots) == numel(regexp(original, '(?m)^model_comparison ')));
for name = {'sw_full', 'sw_restricted', 'nkm_linear'}
    % the search, then the file as it is, at the mode found
    text = fileread([name{1} '.mod']);
    search = regexprep(text, 'mode_file=\w+, mode_compute=0', 'mode_compute=4');
    search = regexprep(search, '(?m)^model_comparison [^;]*;', '');
    assert(~strcmp(text, search));
    write_file([name{1} '_search.mod'], search);
    run_model([name{1} '_search']);
    copyfile([name{1} '_search/Output/' name{1} '_search_mode.mat'], [name{1} '_mode.mat']);
end
run_model('sw_full');
run_model('sw_restricted');
sw = oo_.Model_Comparison;
run_model('nkm_linear');
run_model('nkm_occbin');
nkm = oo_.Model_Comparison;

if ~isfolder(fullfile(outdir, 'matlab_results')), mkdir(fullfile(outdir, 'matlab_results')); end
copyfile('cmp_a/Output/cmp_a_results.mat', fullfile(outdir, 'matlab_results'));
for name = {'cmp_b', 'cmp_compare', 'cmp_nan', 'cmp_ml', 'sw_full', 'sw_restricted', 'nkm_linear', 'nkm_occbin'}
    save_reduced([name{1} '/Output/' name{1} '_results.mat'], fullfile(outdir, 'matlab_results', [name{1} '_results.mat']));
end
for name = {'cmp_nan', 'sw_full', 'sw_restricted', 'nkm_linear'}, copyfile([name{1} '_mode.mat'], outdir); end

% ---- the cases
fv = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fi = fopen(fullfile(outdir, 'info.csv'), 'w');
ft = fopen(fullfile(outdir, 'tables.txt'), 'w');
fx('header', fv, 'oo_.Model_Comparison: case,model,field,value.', 'make_fixtures.m', stock);
fx('header', fi, 'Information on the cases: case,kind,value.', 'make_fixtures.m', stock);
fx('header', ft, 'What model_comparison prints: a line ''## case'', then the output.', 'make_fixtures.m', stock);
for k = 1:numel(snapshots), write_results(fv, sprintf('cmp_compare_%d', k), snapshots{k}); end
write_results(fv, 'sw', sw);
write_results(fv, 'nkm', nkm);

lines = strsplit(strtrim(fileread('cases.txt')), newline);
lines = lines(~startsWith(lines, '#'));
lines{end+1} = 'empty_priors|host|oo_ = model_comparison({''cmp_b'', ''cmp_a'', ''cmp_compare''}, [], oo_, options_, M_.fname);';
lines{end+1} = 'empty_priors_harmonic_mean|cmp_compare|options_.mc_marginal_density = ''modifiedharmonicmean''; oo_ = model_comparison({''cmp_a'', ''cmp_compare''}, [], oo_, options_, M_.fname);';
host_text = fileread('host.mod');
for k = 1:numel(lines)
    f = strsplit(strtrim(lines{k}), '|');
    [name, current, commands] = deal(f{:});
    folder = fullfile(root, ['case_' name]);
    mkdir(folder);
    for model = {'cmp_a', 'cmp_b', 'cmp_nan', 'cmp_ml', 'cmp_compare'}
        if strcmp(model{1}, current), continue, end
        copy_results(fullfile(root, model{1}), fullfile(folder, model{1}), model{1}, model{1});
    end
    copy_results(fullfile(root, 'cmp_a'), fullfile(folder, 'sub', 'cmp_a'), 'cmp_a', 'cmp_a');
    copy_results(fullfile(root, 'cmp_b'), fullfile(folder, 'sub', 'cmp_compare'), 'cmp_b', 'cmp_compare');
    cd(folder);
    text = host_text;
    if strcmp(current, 'cmp_compare')
        S = load(fullfile(root, 'cmp_compare/Output/cmp_compare_results.mat'), 'oo_');
        MarginalDensity = S.oo_.MarginalDensity;
        save('current_densities.mat', 'MarginalDensity');
        text = [text newline 'oo_.MarginalDensity = getfield(load(''current_densities.mat''), ''MarginalDensity'');'];
    end
    write_file([current '.mod'], [text newline 'disp(''<<<'');' newline strrep(commands, '; ', [';' newline]) newline 'disp(''>>>'');' newline]);
    fx('clear');
    global oo_ %#ok<REDEFGL>
    failed = 0; message = ''; out = '';
    try
        out = evalc('dynare(current, ''noclearall'', ''nolog'', ''nograph'')');
    catch ME
        failed = 1;
        message = strtrim(regexprep(strrep(ME.message, [folder '/'], ''), '[\s,]+', ' '));
    end
    cd(root);
    fprintf('##### %s: failed %d %s\n', name, failed, message);
    fprintf(fi, '%s,failed,%d\n', name, failed);
    if failed, fprintf(fi, '%s,message,%s\n', name, message); continue, end
    out = regexp(out, '<<<(.*)>>>', 'tokens', 'once');
    fprintf(ft, '## %s\n%s\n', name, strtrim(out{1}));
    if isfield(oo_, 'Model_Comparison'), write_results(fv, name, oo_.Model_Comparison); end
end
fclose('all');
disp('make_fixtures: done');

function run_model(name)
fx('clear');
clear lyapunov_symm dyn_first_order_solver   % their persistent variables
evalin('base', 'global M_ oo_ options_ estim_params_ bayestopt_');
global oo_ %#ok<GVMIS>
fprintf('\n##### model %s\n', name);
t0 = tic;
dynare(name, 'noclearall', 'nolog', 'nograph');
fprintf('##### %s: %.1f s\n', name, toc(t0));
end

function write_file(name, text)
fid = fopen(name, 'w');
fwrite(fid, text);
fclose(fid);
end

function copy_results(from, to, name, newname)
mkdir(fullfile(to, 'Output'));
copyfile(fullfile(from, 'Output', [name '_results.mat']), fullfile(to, 'Output', [newname '_results.mat']));
end

function save_reduced(from, to)
s = load(from, 'oo_');
oo_ = struct(); %#ok<NASGU>
for f = {'MarginalDensity', 'mle_mode'}
    if isfield(s.oo_, f{1}), oo_.(f{1}) = s.oo_.(f{1}); end
end
save(to, 'oo_');
end

function write_results(fid, name, r)
for model = fieldnames(r)'
    for field = fieldnames(r.(model{1}))'
        fx('row', fid, sprintf('%s,%s,%s', name, model{1}, field{1}), r.(model{1}).(field{1}));
    end
end
end
