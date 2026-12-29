% Fixtures of the estimation command at order 2 and 3 (see README.md): the mode searches, evaluation by evaluation, the Hessian after the search, and the MCMC, for the cases
% of commands.txt, with MATLAB Dynare 7.2. Run it through run_matlab.sh. No expected value is typed in here.
%
% The filters run with recorded random numbers (likelihood_recorder.m). As in ../estimation_options4, copies of rand_multivariate_normal.m and
% posterior_sampler_iteration.m record the numbers of the MCMC. MATLAB's sampler runs without its parallel pool.
%
%   searches.csv         case,quantity,values: algorithm, x0, x, fval, counts (iterations, evaluations, exit flag)
%   traces.csv           case,evaluation,info1,info4,value,x: the evaluations of the search, or of the MCMC
%   command_values.csv   case,quantity,values;   command_names.txt: case,quantity,names
%   normals.csv          case,k,values;   iterations.csv: case,k,log posterior,uniform;   chains.csv: case,chain,draw,x,log posterior
%   command_draws.mat    <case>: the random numbers of the filter times 1e6 (int32), the same in every evaluation of the case
stock = pf_lib('setup');
fprintf('Dynare files: %s\n', stock);
outdir = getenv('OUT_DIR');
root = fileparts(which('dynare'));
make_copy(fullfile(root, 'distributions', 'rand_multivariate_normal.m'), 'draw = Mean + randn(1,n) * Sigma_upper_chol;', ...
          sprintf('global MC_NORMALS\nz_ = randn(1,n);\nMC_NORMALS{end+1} = z_;\ndraw = Mean + z_ * Sigma_upper_chol;'));
make_copy(fullfile(root, 'estimation', 'posterior_sampler_iteration.m'), sprintf('    r = logpost-last_posterior;\n    if (logpost > -inf) && (log(rand) < r)'), ...
          sprintf(['    r = logpost-last_posterior;\n    global MC_ITER\n    u_ = NaN;\n    if (logpost > -inf), u_ = rand; end\n' ...
                   '    MC_ITER(end+1, :) = [logpost u_];\n    if (logpost > -inf) && (log(u_) < r)']));
src = fileread(fullfile(root, 'optimization', 'dynare_minimize_objective.m'));
fid = fopen('dynare_minimize_objective_stock.m', 'w'); fwrite(fid, src); fclose(fid);
copyfile('minimize_recorder.m', 'dynare_minimize_objective.m', 'f');
clear functions; rehash
global PF MC_NORMALS MC_ITER M_ options_ oo_ estim_params_ bayestopt_
files = struct();
for f = {'searches', 'traces', 'command_values', 'normals', 'iterations', 'chains'}
    files.(f{1}) = fopen(fullfile(outdir, [f{1} '.csv']), 'w');
    fx('header', files.(f{1}), ['Estimation at order 2 and 3, cases of commands.txt: ' f{1} ' (columns: see make_commands.m).'], 'make_commands.m', stock);
end
names = fopen(fullfile(outdir, 'command_names.txt'), 'w');
fx('header', names, 'Estimation at order 2 and 3, cases of commands.txt: names.', 'make_commands.m', stock);
D = struct();
cases = pf_lib('cases', 'commands.txt');
for k = 1:size(cases, 1)
    [name, model, define, what, opt] = cases{k, :};
    fx('clear');
    PF = struct('arguments', {{}}, 'active', false, 'record', true, 'trace', {{}}, 'all_draws', [], 'search', []);
    MC_NORMALS = {}; MC_ITER = [];
    pf_lib('write', name, model, define, opt);
    t0 = tic;
    dynare(name, 'noclearall', 'nointeractive')
    fprintf('CASE %s: %.1f s, %d evaluations\n', name, toc(t0), numel(PF.trace));
    PF.record = false;
    D.(name) = int32(round(1e6*PF.all_draws));
    put = @(q, v) fx('row', files.command_values, [name ',' q], double(v));
    fprintf(names, '%s,parameters,%s\n', name, strjoin(bayestopt_.name(:)', ';'));
    fprintf(names, '%s,oo_,%s\n', name, strjoin(sort(fieldnames(oo_))', ';'));
    fprintf(names, '%s,output,%s\n', name, strjoin(sort({dir(fullfile(M_.dname, 'Output', '*.mat')).name}), ';'));
    trace = PF.trace;
    if any(what == 's')
        S = PF.search;
        for q = {'algorithm', 'x0', 'x', 'fval', 'counts'}, fx('row', files.searches, [name ',' q{1}], S.(q{1})); end
        trace = trace(S.first:S.last);
    end
    for e = 1:numel(trace), fx('row', files.traces, sprintf('%s,%d', name, e), trace{e}); end
    if isfield(oo_, 'posterior') && isfield(oo_.posterior, 'optimization')
        put('mode', oo_.posterior.optimization.mode); put('log_density', oo_.posterior.optimization.log_density); put('variance', oo_.posterior.optimization.Variance);
    end
    if isfield(oo_, 'MarginalDensity') && isfield(oo_.MarginalDensity, 'LaplaceApproximation'), put('laplace', oo_.MarginalDensity.LaplaceApproximation); end
    if any(what == 'h')
        s = load(fullfile(M_.dname, 'Output', [M_.fname '_mode.mat'])); put('hessian', s.hh);
        put('gstep', options_.gstep);
    end
    if any(what == 'm'), mcmc(files, name, put); end
end
D.made_by = sprintf('make_commands.m, Dynare %s, MATLAB %s, %s', dynare_version(), version, computer);
save(fullfile(outdir, 'command_draws.mat'), '-struct', 'D', '-v7');
fclose('all');
fprintf('make_commands: done\n');

function make_copy(original, anchor, new)
src = fileread(original);
assert(numel(strfind(src, anchor)) == 1, 'anchor not found once in %s', original);
[~, name] = fileparts(original);
fid = fopen([name '.m'], 'w'); fwrite(fid, strrep(src, anchor, new)); fclose(fid);
end

function mcmc(files, name, put)
global M_ options_ oo_ estim_params_ bayestopt_ MC_NORMALS MC_ITER
metropolis = fullfile(M_.dname, 'metropolis');
record = load_last_mh_history_file(metropolis, M_.fname);
put('nblck', record.Nblck); put('mhdraws', record.MhDraws(:, 1)); put('mh_drop', options_.mh_drop); put('mh_conf_sig', options_.mh_conf_sig);
put('mh_jscale', options_.mh_jscale); put('mh_init_scale_factor', options_.mh_init_scale_factor);
put('invhess', options_.posterior_sampler_options.current_options.invhess);
put('initial_parameters', record.InitialParameters); put('initial_logpost', record.InitialLogPost); put('acceptance_ratio', record.AcceptanceRatio);
for f = {'posterior_mode', 'posterior_std_at_mode', 'posterior_mean'}
    if isfield(oo_, f{1})
        v = zeros(numel(bayestopt_.name), 1);
        for i = 1:numel(v), v(i) = oo_.(f{1}).parameters.(M_.param_names{estim_params_.param_vals(i, 1)}); end
        put(f{1}, v);
    end
end
if isfield(oo_, 'MarginalDensity') && isfield(oo_.MarginalDensity, 'ModifiedHarmonicMean'), put('mhm', oo_.MarginalDensity.ModifiedHarmonicMean); end
for b = 1:record.Nblck
    s = load(fullfile(metropolis, sprintf('%s_mh1_blck%d.mat', M_.fname, b)), 'x2', 'logpo2');
    for i = 1:size(s.x2, 1), fx('row', files.chains, sprintf('%s,%d,%d', name, b, i), [s.x2(i, :) s.logpo2(i)]); end
end
for i = 1:numel(MC_NORMALS), fx('row', files.normals, sprintf('%s,%d', name, i), MC_NORMALS{i}); end
for i = 1:size(MC_ITER, 1), fx('row', files.iterations, sprintf('%s,%d', name, i), MC_ITER(i, :)); end
end
