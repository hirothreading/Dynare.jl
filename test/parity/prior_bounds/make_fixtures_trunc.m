% MATLAB Dynare 7.2 reference fixtures for the option prior_trunc of the estimation command (README_trunc.md). Run it through
% run_matlab.sh (PART=trunc). Uses MATLAB Dynare 7.2 routines only; no expected value is typed in here.
%
% For pt_small.mod, pb_sw2007.mod and pb_nkm.mod, with prior_trunc not set, 0 and 0.05:
% bounds: the bounds that dynare_estimation_1.m hands to the optimiser and the objective of the mode search
%   (dynare_estimation_init) and to the sampler (set_mcmc_prior_bounds); options_.prior_trunc.
%   The starting value is the declared one, moved into the 10% and 90% quantiles of the priors and the bounds of
%   estimated_params, so that it is inside every set of bounds.
% objective: dsge_likelihood with each of the two sets of bounds at points with one parameter between the bounds with and
%   without truncation (below, above), in the middle, and with two parameters outside.
% cases: each case of cases_trunc.txt, and the two larger models with their declared starting values, with the estimation command:
%   whether it stops, and the message.
% mode: pt_small with the estimation command and mode_compute = 5 and 4: the mode, the log posterior, the Hessian, the Laplace
%   approximation; mode_check.m at the mode.
% replay: 2 short chains of the estimation command from a mode_file (the starting value above), mcmc_jumping_covariance =
%   prior_variance: the random numbers, the log posterior of each proposal (-Inf: rejected outside the bounds), the chains.
%   Two Dynare routines are replaced by copies in the temporary folder that record their random numbers, as in ../mcmc.
%
% Output (OUT_DIR): fixtures_trunc.csv (model,trunc,point,quantity,name,value), fixtures_trunc_cases.csv (case,quantity,text),
% fixtures_trunc_replay.csv (case,kind,index,values: values separated by blanks). %.17g. Stock Dynare 7.2.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
dynare_root = fileparts(which('dynare'));
make_copy(fullfile(dynare_root, 'distributions', 'rand_multivariate_normal.m'), ...
          'draw = Mean + randn(1,n) * Sigma_upper_chol;', ...
          sprintf(['global REPLAY_NORMALS\nz_ = randn(1,n);\nREPLAY_NORMALS(end+1, :) = z_;\n' ...
                   'draw = Mean + z_ * Sigma_upper_chol;']));
make_copy(fullfile(dynare_root, 'estimation', 'posterior_sampler_iteration.m'), ...
          sprintf('    r = logpost-last_posterior;\n    if (logpost > -inf) && (log(rand) < r)'), ...
          sprintf(['    r = logpost-last_posterior;\n    global REPLAY_ITER\n    u_ = NaN;\n' ...
                   '    if (logpost > -inf), u_ = rand; end\n    REPLAY_ITER(end+1, :) = [logpost u_];\n' ...
                   '    if (logpost > -inf) && (log(u_) < r)']));
clear functions
rehash
assert(startsWith(which('rand_multivariate_normal'), pwd) && startsWith(which('posterior_sampler_iteration'), pwd), 'the copies are not used');
global M_ options_ oo_ estim_params_ bayestopt_
header = sprintf('# Dynare %s, MATLAB %s, %s, %s\n# Dynare files: %s\n', dynare_version(), version, computer, ...
                 char(datetime('today', 'Format', 'yyyy-MM-dd')), stock_status);
t0 = tic;
models = {'pt_small', 'cc_data.csv', NaN; 'pb_sw2007', 'usmodel_data.csv', NaN; 'pb_nkm', 'nkm_data.csv', 120};
truncs = {'default', '0', '0.05'};

%% bounds, objective
f = fopen(fullfile(outdir, 'fixtures_trunc.csv'), 'w');
fprintf(f, '# The option prior_trunc of estimation (test/parity/prior_bounds/README_trunc.md): written by make_fixtures_trunc.m\n%s', header);
fprintf(f, 'model,trunc,point,quantity,name,value\n');
starts = cell(size(models, 1), 1);
names_of = starts;
for im = 1:size(models, 1)
    m = models{im, 1};
    clear_globals();
    global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
    dynare(m, 'noclearall', 'nograph');
    [~, ~, x0, ~, ~, ~, ~, bt0, b0] = estimation_init(models{im, 2}, models{im, 3}, 'default', []);
    q = prior_bounds(bt0, 0.1);
    x0 = min(max(x0(:), max(q.lb, b0.lb)), min(q.ub, b0.ub));
    starts{im} = x0;
    names_of{im} = bt0.name(:);
    for it = 1:numel(truncs)
        t = truncs{it};
        [dataset_, dataset_info, ~, M0, options0, oo0, ep0, bt0, bsearch] = estimation_init(models{im, 2}, models{im, 3}, t, x0);
        options0.riccati_tol = -1;
        bsampler = set_mcmc_prior_bounds(x0, bt0, options0, 'make_fixtures_trunc');
        names = bt0.name(:);
        np = numel(names);
        fprintf(f, '%s,%s,,prior_trunc,"",%.17g\n', m, t, options0.prior_trunc);
        for i = 1:np
            fprintf(f, '%s,%s,,start,"%s",%.17g\n', m, t, names{i}, x0(i));
            fprintf(f, '%s,%s,search,lb,"%s",%.17g\n', m, t, names{i}, bsearch.lb(i));
            fprintf(f, '%s,%s,search,ub,"%s",%.17g\n', m, t, names{i}, bsearch.ub(i));
            fprintf(f, '%s,%s,sampler,lb,"%s",%.17g\n', m, t, names{i}, bsampler.lb(i));
            fprintf(f, '%s,%s,sampler,ub,"%s",%.17g\n', m, t, names{i}, bsampler.ub(i));
        end
        % the points: halfway between the bounds of estimated_params (and the support) and the 5% quantiles
        q = prior_bounds(bt0, 0.05);
        lo = max(b0.lb, bt0.p1 - 4 * min(bt0.p2, 1));
        hi = min(b0.ub, bt0.p1 + 4 * min(bt0.p2, 1));
        points = {'start', x0};
        for i = unique([1, 2, np-1, np])
            if lo(i) < q.lb(i), x = x0; x(i) = (lo(i) + q.lb(i)) / 2; points(end+1, :) = {sprintf('below %d', i), x}; end %#ok<SAGROW>
            if hi(i) > q.ub(i), x = x0; x(i) = (hi(i) + q.ub(i)) / 2; points(end+1, :) = {sprintf('above %d', i), x}; end %#ok<SAGROW>
        end
        x = x0; x([1 np]) = q.lb([1 np]) - [0.01; 0.02]; points(end+1, :) = {'two below', x}; %#ok<SAGROW>
        x = x0; x(1) = q.lb(1) - 0.01; x(np) = q.ub(np) + 0.01; points(end+1, :) = {'below and above', x}; %#ok<SAGROW>
        for ip = 1:size(points, 1)
            x = points{ip, 2};
            if it == 1
                for i = 1:np, fprintf(f, '%s,,%s,param,"%s",%.17g\n', m, points{ip, 1}, names{i}, x(i)); end
            end
            sets = {'search', bsearch; 'sampler', bsampler};
            for is = 1:2
                [fval, info] = dsge_likelihood(x, dataset_, dataset_info, options0, M0, ep0, bt0, sets{is, 2}, oo0.dr, ...
                                               oo0.steady_state, oo0.exo_steady_state, oo0.exo_det_steady_state);
                info = [info(:); zeros(4 - numel(info), 1)];   % a single 0 where the evaluation succeeds
                fprintf(f, '%s,%s,%s,%s fval,"",%.17g\n', m, t, points{ip, 1}, sets{is, 1}, fval);
                fprintf(f, '%s,%s,%s,%s info1,"",%.17g\n', m, t, points{ip, 1}, sets{is, 1}, info(1));
                fprintf(f, '%s,%s,%s,%s info4,"",%.17g\n', m, t, points{ip, 1}, sets{is, 1}, info(4));
                fprintf('POINT %s %s %s %s: info %d %g, fval %.10g\n', m, t, points{ip, 1}, sets{is, 1}, info(1), info(4), fval);
            end
        end
    end
end
fprintf('TIMING: bounds %.1f s\n', toc(t0));

%% mode (pt_small)
for mc = [5 4]
    for it = 1:numel(truncs)
        t = truncs{it};
        name = sprintf('pt_mode%d_%d', mc, it);
        write_model(name, 'pt_small', starts{1}, sprintf(['estimation(datafile=''cc_data.csv'', mode_compute=%d, mh_replic=0, nograph, ' ...
                    'plot_priors=0%s);'], mc, trunc_option(t)), 'options_.riccati_tol = -1;');
        clear_globals();
        global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
        msg = '';
        try
            dynare(name, 'noclearall', 'nograph');
        catch e
            msg = e.message;
        end
        fprintf('MODE %s: %s\n', name, clean(msg));
        s = load(fullfile(name, 'Output', [name '_mode.mat']));
        point = sprintf('mode%d', mc);
        fprintf(f, 'pt_small,%s,%s,completes,"",%d\n', t, point, isempty(msg));
        fprintf(f, 'pt_small,%s,%s,fval,"",%.17g\n', t, point, s.fval);
        n = numel(s.xparam1);
        for i = 1:n, fprintf(f, 'pt_small,%s,%s,x,"%s",%.17g\n', t, point, s.parameter_names{i}, s.xparam1(i)); end
        for i = 1:n * n, fprintf(f, 'pt_small,%s,%s,hh,"%d",%.17g\n', t, point, i, s.hh(i)); end
        disp(s.hh)
        if isfield(oo_, 'MarginalDensity')
            fprintf(f, 'pt_small,%s,%s,laplace,"",%.17g\n', t, point, oo_.MarginalDensity.LaplaceApproximation);
        end
        if isfield(oo_, 'posterior') && ~isempty(oo_.posterior.optimization.Variance)
            V = oo_.posterior.optimization.Variance;
            for i = 1:n * n, fprintf(f, 'pt_small,%s,%s,variance,"%d",%.17g\n', t, point, i, V(i)); end
        end
        if mc == 5
            [dataset_, dataset_info, ~, M0, options0, oo0, ep0, bt0, b] = estimation_init('cc_data.csv', NaN, t, starts{1});
            options0.riccati_tol = -1;
            options0.nograph = true;
            r = mode_check(@dsge_likelihood, s.xparam1, s.hh, options0, M0, ep0, bt0, b, false, dataset_, dataset_info, options0, M0, ep0, bt0, b, ...
                           oo0.dr, oo0.steady_state, oo0.exo_steady_state, oo0.exo_det_steady_state);
            fields = fieldnames(r.cross);
            for i = 1:n
                y = r.cross.(fields{i});
                for k = 1:size(y, 1)
                    fprintf(f, 'pt_small,%s,mode_check %d,z,"%s",%.17g\n', t, k, s.parameter_names{i}, y(k, 1));
                    fprintf(f, 'pt_small,%s,mode_check %d,logpost,"%s",%.17g\n', t, k, s.parameter_names{i}, y(k, 2));
                    fprintf(f, 'pt_small,%s,mode_check %d,loglik,"%s",%.17g\n', t, k, s.parameter_names{i}, y(k, 3));
                end
            end
        end
    end
end
fclose(f);
fprintf('TIMING: mode %.1f s\n', toc(t0));

%% cases
f = fopen(fullfile(outdir, 'fixtures_trunc_cases.csv'), 'w');
fprintf(f, '# Starting values and prior_trunc (test/parity/prior_bounds/README_trunc.md): written by make_fixtures_trunc.m\n%s', header);
fprintf(f, 'case,quantity,text\n');
cases = read_cases('cases_trunc.txt');
for ic = 1:size(cases, 1)
    name = ['t_' cases{ic, 1}];
    lines = regexprep(cases{ic, 2}, '^EST\((.*)\);$', 'estimation(datafile=''cc_data.csv'', mode_compute=0, mh_replic=0, nograph, plot_priors=0, $1);');
    write_mod(name, [{'@#include "pb_model.inc"'}, strrep(lines, ', );', ');')]);
    run_case(f, cases{ic, 1}, name);
end
for im = 2:3
    for it = 1:numel(truncs)
        name = sprintf('t_%s_%d', models{im, 1}, it);
        nobs = '';
        if ~isnan(models{im, 3}), nobs = sprintf(', nobs=%d', models{im, 3}); end
        write_mod(name, {sprintf('@#include "%s.mod"', models{im, 1}), ...
            sprintf('estimation(datafile=''%s''%s, mode_compute=0, mh_replic=0, nograph, plot_priors=0%s);', models{im, 2}, nobs, trunc_option(truncs{it}))});
        run_case(f, [models{im, 1} ' ' truncs{it}], name);
    end
end
fclose(f);
fprintf('TIMING: cases %.1f s\n', toc(t0));

%% replay
f = fopen(fullfile(outdir, 'fixtures_trunc_replay.csv'), 'w');
fprintf(f, '# MCMC with prior_trunc (test/parity/prior_bounds/README_trunc.md): written by make_fixtures_trunc.m\n%s', header);
fprintf(f, 'case,kind,index,values\n');
% model, trunc, draws, mh_jscale, mh_init_scale_factor
replays = {1, 2, 300, 0.4, 2; 1, 3, 300, 0.4, 2; 2, 1, 100, 0.05, 0.2; 2, 3, 100, 0.05, 0.2; 3, 2, 100, 0.2, 0.5; 3, 3, 100, 0.2, 0.5};
for ir = 1:size(replays, 1)
    [im, it, replic, jscale, init] = replays{ir, :};
    m = models{im, 1};
    name = sprintf('pt_replay%d', ir);
    nobs = '';
    if ~isnan(models{im, 3}), nobs = sprintf(', nobs=%d', models{im, 3}); end
    clear_globals();
    global M_ options_ oo_ estim_params_ bayestopt_ REPLAY_NORMALS REPLAY_ITER %#ok<REDEFGL>
    write_model(name, m, [], sprintf(['estimation(datafile=''%s''%s, mode_compute=0, mode_file=''%s_start'', mh_replic=%d, mh_nblocks=2, ' ...
        'mh_jscale=%g, mh_init_scale_factor=%g, mcmc_jumping_covariance=prior_variance, nodiagnostic, nograph, plot_priors=0%s);'], models{im, 2}, nobs, name, replic, jscale, init, ...
        trunc_option(truncs{it})), 'options_.riccati_tol = -1; options_.parallel_info.use_pct.estimation.sampler = false;');
    xparam1 = starts{im};
    hh = eye(numel(xparam1));
    parameter_names = names_of{im};
    save([name '_start.mat'], 'xparam1', 'hh', 'parameter_names');
    REPLAY_NORMALS = []; REPLAY_ITER = [];
    dynare(name, 'noclearall', 'nograph');
    so = options_.posterior_sampler_options.current_options;
    c = [m ' ' truncs{it}];
    put = @(kind, i, v) fprintf(f, '%s,%s,%d,%s\n', c, kind, i, strjoin(compose('%.17g', v(:)'), ' '));
    put('replic', 0, replic); put('jscale', 0, jscale); put('init_scale', 0, init);
    % the bounds of the proposals (posterior_sampler_iteration.m reads sampler_options.bounds) and, in posterior_sampler.m's
    % argument mh_bounds (set_mcmc_prior_bounds), those of the initial points
    put('lb', 0, so.bounds.lb); put('ub', 0, so.bounds.ub);
    b = set_mcmc_prior_bounds(xparam1, bayestopt_, options_, 'make_fixtures_trunc');
    put('initial_lb', 0, b.lb); put('initial_ub', 0, b.ub);
    put('start', 0, oo_.posterior.optimization.mode); put('invhess', 0, so.invhess);
    for i = 1:size(REPLAY_NORMALS, 1), put('normals', i, REPLAY_NORMALS(i, :)); end
    for i = 1:size(REPLAY_ITER, 1), put('proposal', i, REPLAY_ITER(i, :)); end
    assert(size(REPLAY_ITER, 1) == 2 * replic);
    for b = 1:2
        s = load(fullfile(M_.dname, 'metropolis', sprintf('%s_mh1_blck%d.mat', M_.fname, b)), 'x2', 'logpo2');
        put('logpost', b, s.logpo2);
        put('last', b, s.x2(end, :));
    end
    fprintf('REPLAY %s: %d proposals, %d without likelihood\n', c, 2 * replic, sum(isinf(REPLAY_ITER(:, 1))));
end
fclose(f);
fprintf('TIMING: replay %.1f s\n', toc(t0));

%% local functions
function s = trunc_option(t)
s = '';
if ~strcmp(t, 'default'), s = [', prior_trunc=' t]; end
end

function make_copy(original, anchor, replacement)
src = fileread(original);
assert(numel(strfind(src, anchor)) == 1, 'anchor not found in %s', original);
[~, name, ext] = fileparts(original);
fid = fopen([name ext], 'w');
fwrite(fid, strrep(src, anchor, replacement));
fclose(fid);
end

function write_model(name, base, x0, command, verbatim)
% base.mod, starting values x0 (in MATLAB's order: pt_small's standard deviations, correlation, parameter), the command
lines = {sprintf('@#include "%s.mod"', base)};
if ~isempty(x0)
    lines = [lines, {'estimated_params_init;', sprintf('stderr e, %.17g;', x0(1)), sprintf('stderr u, %.17g;', x0(2)), ...
                     sprintf('corr e, u, %.17g;', x0(3)), sprintf('rho, %.17g;', x0(4)), 'end;'}];
end
write_mod(name, [lines, {'verbatim;', verbatim, 'end;', command}]);
end

function run_case(f, label, name)
clear_globals();
status = 'ok';
msg = '';
out = ''; %#ok<NASGU>
try
    out = evalc('try, dynare(name, ''noclearall'', ''nograph''); catch e, status = ''error''; msg = e.message; end'); %#ok<NASGU>
catch e
    status = 'error';
    msg = e.message;
end
fprintf(f, '%s,status,"%s"\n%s,message,"%s"\n', label, status, label, clean(msg));
fprintf('CASE %s: %s %s\n', label, status, clean(msg));
end

function [dataset_, dataset_info, xparam1, M0, options0, oo0, ep0, bt0, bounds] = estimation_init(datafile, nobs, trunc, x0)
% dynare_estimation_init as the estimation command calls it, with options_.prior_trunc as the command sets it and, with x0, these
% starting values (as estimated_params_init sets them)
global M_ options_ oo_ estim_params_ bayestopt_
o = options_;
e = estim_params_;
o.datafile = datafile;
o.first_obs = 1;
if ~isnan(nobs), o.nobs = nobs; end
o.mode_compute = 0;
o.plot_priors = 0;
if ~strcmp(trunc, 'default'), o.prior_trunc = str2double(trunc); end
if ~isempty(x0)
    n1 = size(e.var_exo, 1); n2 = n1 + size(e.corrx, 1);
    assert(isempty(e.var_endo) && isempty(e.corrn));
    e.var_exo(:, 2) = x0(1:n1);
    e.corrx(:, 3) = x0(n1+1:n2);
    if ~isempty(e.param_vals), e.param_vals(:, 2) = x0(n2+1:end); end
end
oo = oo_;
if isempty(oo.steady_state), oo.steady_state = zeros(M_.endo_nbr, 1); end
if isempty(oo.exo_steady_state), oo.exo_steady_state = zeros(M_.exo_nbr, 1); end
[dataset_, dataset_info, xparam1, ~, M0, options0, oo0, ep0, bt0, bounds] = dynare_estimation_init({}, M_.fname, [], M_, o, oo, e, bayestopt_);
options0 = select_qz_criterium_value(options0);
end

function cases = read_cases(file)
% {name, {lines}} of each '=== name | description' section
cases = cell(0, 2);
for l = regexp(fileread(file), '\r?\n', 'split')
    s = l{1};
    if startsWith(s, '===')
        n = strtrim(extractBefore(extractAfter(s, '==='), '|'));
        cases(end+1, :) = {n, {}}; %#ok<AGROW>
    elseif ~startsWith(s, '#') && ~isempty(strtrim(s))
        cases{end, 2}{end+1} = s;
    end
end
end

function clear_globals()
evalin('base', 'clear global M_ oo_ options_ estim_params_ bayestopt_ oo_recursive_ dataset_ dataset_info estimation_info');
end

function write_mod(name, lines)
fm = fopen([name '.mod'], 'w');
fprintf(fm, '%s\n', lines{:});
fclose(fm);
end

function s = clean(s)
% one line, no double quotes; the Julia test cleans its messages the same way
s = strtrim(regexprep(strrep(s, '"', ''''), '\s+', ' '));
end
