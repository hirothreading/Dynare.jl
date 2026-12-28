% Fixtures for the parity test of the MCMC restart options of the estimation command (see README.md): mh_initialize_from_previous_mcmc with _directory,
% _record and _prior, load_results_after_load_mh, mh_posterior_mode_estimation, cova_compute = 0 with an MCMC. Run it through run_matlab.sh. Uses MATLAB
% Dynare 7.2 routines only; no expected value is typed in here.
%
% As in ../mcmc_options, two routines are replaced in the temporary folder by copies that draw the same random numbers in the same order and record them:
% rand_multivariate_normal.m (each standard normal vector) and posterior_sampler_iteration.m (the log posterior of each proposal and the uniform of its
% acceptance test, NaN where none is drawn). MATLAB's sampler runs without its parallel pool.
%
%   mcmc_values.csv    case,quantity,values
%   normals.csv        case,k,values;   iterations.csv: case,k,log posterior,uniform;   chains.csv: case,chain,draw,x,log posterior
%   mcmc_prev_sw/, mcmc_prev_nkm/: the files of the two previous runs that the options read (metropolis, prior/definition.mat, Output/<model>_results.mat)
stock = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock);
outdir = getenv('OUT_DIR');
root = fileparts(which('dynare'));
make_copy(fullfile(root, 'distributions', 'rand_multivariate_normal.m'), 'draw = Mean + randn(1,n) * Sigma_upper_chol;', ...
          sprintf('global MC_NORMALS\nz_ = randn(1,n);\nMC_NORMALS{end+1} = z_;\ndraw = Mean + z_ * Sigma_upper_chol;'));
make_copy(fullfile(root, 'estimation', 'posterior_sampler_iteration.m'), sprintf('    r = logpost-last_posterior;\n    if (logpost > -inf) && (log(rand) < r)'), ...
          sprintf(['    r = logpost-last_posterior;\n    global MC_ITER\n    u_ = NaN;\n    if (logpost > -inf), u_ = rand; end\n' ...
                   '    MC_ITER(end+1, :) = [logpost u_];\n    if (logpost > -inf) && (log(u_) < r)']));
clear functions; rehash
assert(startsWith(which('rand_multivariate_normal'), pwd) && startsWith(which('posterior_sampler_iteration'), pwd));
files = struct();
for f = {'mcmc_values', 'normals', 'iterations', 'chains'}
    files.(f{1}) = fopen(fullfile(outdir, [f{1} '.csv']), 'w');
    fx('header', files.(f{1}), ['MCMC restart options, cases of mcmc_cases.txt: ' f{1} ' (columns: see make_mcmc.m).'], 'make_mcmc.m', stock);
end
% the mode file sw_few_mode.mat, as the case sw_mode of cases.txt makes it
fm = fopen('sw_mode.mod', 'w');
fprintf(fm, '@#include "sw_few.inc"\nestimation(datafile=''usmodel_data.csv'', first_obs=71, nobs=60, mode_compute=4, mh_replic=0, plot_priors=0, nograph);\n');
fclose(fm);
dynare('sw_mode', 'noclearall', 'nointeractive')
copyfile(fullfile('sw_mode', 'Output', 'sw_mode_mode.mat'), 'sw_few_mode.mat');
lines = splitlines(fileread('mcmc_cases.txt'));
for k = 1:numel(lines)
    l = strtrim(lines{k});
    if isempty(l) || l(1) == '#', continue, end
    c = strtrim(strsplit(l, '|'));
    if strcmp(c{1}, 'load_sw')
        % results of another run than that of the draws would do for the option: the second run changes mh_drop and mh_conf_sig, and the stored results win
        src = fileread('prev_sw.mod');
        new = strrep(src, 'mh_replic=40,', 'mh_replic=0, load_mh_file, load_results_after_load_mh, mh_drop=0.2, mh_conf_sig=0.5,');
        assert(~strcmp(src, new));
        run_case(files, 'prev_sw', new, 'load_sw');
    else
        define = ''; if ~strcmp(c{3}, '-'), define = sprintf('@#define %s = 1\n', c{3}); end
        run_case(files, c{1}, sprintf('%s@#include "%s.inc"\n%s\n', define, c{2}, c{4}), c{1});
        if startsWith(c{1}, 'prev_'), keep(c{1}, outdir); end
    end
end
fclose('all');
fprintf('make_mcmc: done\n');

function make_copy(original, anchor, new)
src = fileread(original);
assert(numel(strfind(src, anchor)) == 1, 'anchor not found once in %s', original);
[~, name] = fileparts(original);
fid = fopen([name '.m'], 'w'); fwrite(fid, strrep(src, anchor, new)); fclose(fid);
end

function keep(name, outdir)
d = fullfile(outdir, ['mcmc_' name]);
if isfolder(d), rmdir(d, 's'); end
mkdir(fullfile(d, 'metropolis')); mkdir(fullfile(d, 'prior')); mkdir(fullfile(d, 'Output'));
copyfile(fullfile(name, 'metropolis', [name '_mh*.mat']), fullfile(d, 'metropolis'));
copyfile(fullfile(name, 'prior', 'definition.mat'), fullfile(d, 'prior'));
% the oo_ of the results only (the file has the options and the data too)
s = load(fullfile(name, 'Output', [name '_results.mat']), 'oo_'); oo_ = s.oo_; %#ok<NASGU>
save(fullfile(d, 'Output', [name '_results.mat']), 'oo_');
end

function run_case(files, name, src, tag)
global M_ options_ oo_ estim_params_ bayestopt_ MC_NORMALS MC_ITER
fx('clear');
MC_NORMALS = {}; MC_ITER = [];
fid = fopen([name '.mod'], 'w'); fwrite(fid, strrep(src, 'estimation(', sprintf('verbatim;\noptions_.parallel_info.use_pct.estimation.sampler = false;\nend;\nestimation('))); fclose(fid);
t0 = tic;
dynare(name, 'noclearall', 'nointeractive')
fprintf('CASE %s: %.1f s\n', tag, toc(t0));
put = @(q, v) fx('row', files.mcmc_values, [tag ',' q], double(v));
npar = numel(bayestopt_.name);
fprintf(files.mcmc_values, '%s,names,%s\n', tag, strjoin(bayestopt_.name(:)', ';'));
fprintf(files.mcmc_values, '%s,fields,%s\n', tag, strjoin(sort(fieldnames(oo_))', ';'));
metropolis = fullfile(M_.dname, 'metropolis');
record = load_last_mh_history_file(metropolis, M_.fname);
nblck = record.Nblck;
put('nblck', nblck); put('mhdraws', record.MhDraws(:, 1)); put('mh_drop', options_.mh_drop); put('mh_conf_sig', options_.mh_conf_sig);
put('mh_jscale', options_.mh_jscale); put('mh_init_scale_factor', options_.mh_init_scale_factor);
c = options_.posterior_sampler_options.current_options;
put('invhess', c.invhess(:)); put('proposal_chol', record.ProposalCovariance(:));
if isfield(oo_, 'posterior') && isfield(oo_.posterior, 'optimization'), put('start', oo_.posterior.optimization.mode); end
b = prior_bounds(bayestopt_, options_.prior_trunc);
put('lb', b.lb); put('ub', b.ub);
put('initial_parameters', record.InitialParameters(:)); put('initial_logpost', record.InitialLogPost); put('last_parameters', record.LastParameters(:));
put('acceptance_ratio', record.AcceptanceRatio);
put('kept', [record.KeepedDraws.FirstMhFile record.KeepedDraws.FirstLine]);
for f = {'posterior_mode', 'posterior_std_at_mode', 'posterior_mean', 'posterior_median', 'posterior_variance', 'posterior_hpdinf', 'posterior_hpdsup'}
    if isfield(oo_, f{1})
        v = NaN(npar, 1);
        for i = 1:npar
            if i <= estim_params_.nvx, v(i) = oo_.(f{1}).shocks_std.(M_.exo_names{estim_params_.var_exo(i, 1)});
            else, v(i) = oo_.(f{1}).parameters.(M_.param_names{estim_params_.param_vals(i - estim_params_.nvx, 1)}); end
        end
        put(f{1}, v);
    end
end
if isfield(oo_, 'MarginalDensity') && isfield(oo_.MarginalDensity, 'ModifiedHarmonicMean'), put('mhm', oo_.MarginalDensity.ModifiedHarmonicMean); end
f = fullfile(M_.dname, 'Output', [M_.fname '_mh_mode.mat']);
if strcmp(tag, 'mode_sw')
    s = load(f); put('mh_mode_x', s.xparam1); put('mh_mode_hh', s.hh(:)); put('mh_mode_fval', s.fval);
end
put('final_params', M_.params(estim_params_.param_vals(:, 1)));
for b = 1:nblck
    s = load(fullfile(metropolis, sprintf('%s_mh1_blck%d.mat', M_.fname, b)), 'x2', 'logpo2');
    for i = 1:size(s.x2, 1), fx('row', files.chains, sprintf('%s,%d,%d', tag, b, i), [s.x2(i, :) s.logpo2(i)]); end
end
for i = 1:numel(MC_NORMALS), fx('row', files.normals, sprintf('%s,%d', tag, i), MC_NORMALS{i}); end
for i = 1:size(MC_ITER, 1), fx('row', files.iterations, sprintf('%s,%d', tag, i), MC_ITER(i, :)); end
end
