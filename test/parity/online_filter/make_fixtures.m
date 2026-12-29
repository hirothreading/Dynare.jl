% Fixtures of the parity test of the online filter (see README.md): the runs of cases.txt with MATLAB Dynare 7.2. Run it through run_matlab.sh. No expected value is typed in
% here. ONLY=case1,case2: some cases, written to only_*.
%
% online_auxiliary_filter.m is Dynare's own, with calls that record what it draws and computes (online_lib.m, online_recorder.m).
%
%   clouds.mat    one struct for each case. The random numbers: draws (rand and randn, in order, times 1e6, int32) and prior (parameters x draws from the prior, MATLAB's order). The filter:
%                 for each period (last dimension) tau (weights of the first stage), indx (resampled particles), tries (draws until the model is solved), xparam, states and weights
%                 (the particles at the end of the period), updates (1 until the variance of the kernel is frozen), and param, the resampled parameters after the last period
%   values.csv    case,quantity,values: mean, median, std, lb95 and ub95 of the parameters (parameters x periods), and Dynare's posterior statistics
%   seeds.csv     seed,values: the mean and the standard deviation of the parameters after the last period in the case nkm_order1 with 40 seeds of MATLAB's own generator
%   edges.csv     model,draw,info: MATLAB's error code (0: the draw is kept) at 150 draws from the priors of liu_west.inc and of dsge_online.inc at order 1, then at the same draws with each parameter
%                 moved by 1e-13 in relative terms, four times: which draws of these models rounding decides
%   names.txt     case,quantity,names; message: MATLAB's error where it stops after the filter
stock = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock);
online_lib('record');
outdir = getenv('OUT_DIR');
only = getenv('ONLY');
prefix = ''; if ~isempty(only), prefix = 'only_'; end
fv = fopen(fullfile(outdir, [prefix 'values.csv']), 'w');
fx('header', fv, 'The online filter: case,quantity,values.', 'make_fixtures.m', stock);
fn = fopen(fullfile(outdir, [prefix 'names.txt']), 'w');
fx('header', fn, 'The online filter: case,quantity,names.', 'make_fixtures.m', stock);
global M_ options_
clouds = struct();
cases = online_lib('cases', 'cases.txt');
for k = 1:size(cases, 1)
    name = cases{k, 1};
    if ~isempty(only) && ~any(strcmp(strsplit(only, ','), name)), continue, end
    t0 = tic;
    r = online_lib('run', cases{k, :});
    fprintf('CASE %s: %.1f s, %d draws from the prior for %d particles, at most %d tries, updates until %d, effective particles %s\n', name, toc(t0), size(r.prior, 2), size(r.weights, 1), max(r.tries(:)), sum(r.updates), mat2str(1./sum(r.weights.^2), 3));
    clouds.(name) = struct('draws', int32(round(1e6*r.draws)), 'prior', r.prior, 'tau', r.tau, 'indx', int32(r.indx), 'tries', int32(r.tries), 'xparam', r.xparam, 'states', r.states, ...
                           'weights', r.weights, 'updates', int32(r.updates), 'param', r.param);
    put = @(q, v) fx('row', fv, [name ',' q], double(v));
    for q = {'mean', 'median', 'std', 'lb95', 'ub95'}, put(q{1}, r.(q{1})); end
    fprintf(fn, '%s,parameters,%s\n', name, strjoin(r.names', ';'));
    fprintf(fn, '%s,files,%s\n', name, strjoin(sort({dir(fullfile(M_.dname, 'online', '*')).name}), ';'));
    if ~isempty(r.message)
        fprintf('  stops after the filter: %s\n', r.message);
        fprintf(fn, '%s,message,%s\n', name, r.message);
        continue
    end
    for q = {'posterior_mean', 'posterior_median', 'posterior_variance', 'posterior_std', 'posterior_hpdinf', 'posterior_hpdsup'}
        put(q{1}, by_parameter(r.oo_.(q{1}), r.names, 1));
    end
    fprintf(fn, '%s,oo_,%s\n', name, strjoin(sort(fieldnames(r.oo_))', ';'));
    put('posterior_deciles', by_parameter(r.oo_.posterior_deciles, r.names, 9));
    if any(strcmp(name, {'nkm_order1', 'sw_order2'})), put('posterior_density', by_parameter(r.oo_.posterior_density, r.names, 1024)); end   % (large)
    put('metropolis_mean', r.oo_.posterior.metropolis.mean); put('metropolis_variance', r.oo_.posterior.metropolis.Variance);
    put('mh_replic', options_.mh_replic);
    if isfield(r.oo_, 'SmoothedVariables')
        endo = M_.endo_names(1:M_.orig_endo_nbr);
        fprintf(fn, '%s,endogenous,%s\n', name, strjoin(endo', ';'));
        put('smoothed_variables', fields(r.oo_.SmoothedVariables, endo));
        put('smoothed_shocks', fields(r.oo_.SmoothedShocks, M_.exo_names));
        if isfield(r.oo_, 'forecast'), put('forecast_mean', fields(r.oo_.forecast.Mean, endo)); end
    end
end
if isempty(only), seeds(outdir, stock); edges(outdir, stock); end
made_by = sprintf('make_fixtures.m, Dynare %s, MATLAB %s, %s', dynare_version(), version, computer);
clouds.made_by = made_by;
save(fullfile(outdir, [prefix 'clouds.mat']), '-struct', 'clouds', '-v7');
fclose('all');
fprintf('make_fixtures: done\n');

function seeds(outdir, stock)
% Dynare's filter with other seeds and its own random numbers, for a statistical comparison
global ON ON_SEED
c = online_lib('cases', 'cases.txt');
r = online_lib('run', c{strcmp(c(:, 1), 'nkm_order1'), :});
f = fopen(fullfile(outdir, 'seeds.csv'), 'w');
fx('header', f, 'The online filter, case nkm_order1, with other seeds: seed,mean and standard deviation of the parameters after the last period.', 'make_fixtures.m', stock);
for seed = 1:40
    ON_SEED = seed;
    evalc('online_seeded(r.arguments{:})');
    close all
    fx('row', f, sprintf('%d', seed), [ON.mean(:, end); ON.std(:, end)]);
end
fclose(f);
end

function edges(outdir, stock)
global ON
f = fopen(fullfile(outdir, 'edges.csv'), 'w');
fx('header', f, 'Which draws from the prior are kept, and with parameters moved by 1e-13: model,draw,info of the draw and of four moved ones.', 'make_fixtures.m', stock);
for model = {'liu_west', 'dsge_online'}
    try   % (two particles for ten parameters: the filter stops after its first period; only its arguments are needed)
        online_lib('run', ['edges_' model{1}], model{1}, '-', '''particles'',2', 'order=1');
    catch e
        disp(e.message);
    end
    [~, ~, o, M, E, b, oo] = ON.arguments{:};
    o.verbosity = 0;
    bounds = prior_bounds(b, o.prior_trunc);
    Prior = dprior(b, o.prior_trunc);
    RandStream.setGlobalStream(RandStream('mt19937ar', 'Seed', 1));
    for k = 1:150
        x = Prior.draw();
        code = zeros(1, 5);
        for q = 1:5
            y = x; if q > 1, y = x.*(1 + 1e-13*(2*(rand(size(x)) > 0.5) - 1)); end
            info = solve_model_for_online_filter(false, y, o, M, E, b, bounds, oo.dr, oo.steady_state, oo.exo_steady_state, oo.exo_det_steady_state);
            code(q) = info(1);
        end
        fx('row', f, sprintf('%s,%d', model{1}, k), code);
    end
end
fclose(f);
end

function v = fields(s, names)
v = [];
for i = 1:numel(names)
    x = NaN; if isfield(s, names{i}), x = s.(names{i}); end
    v = [v; x(:)]; %#ok<AGROW>
end
end

function v = by_parameter(s, names, n)
% a field of oo_ (.shocks_std.<name>, .measurement_errors_std.<name>, .parameters.<name>) in the order of the estimated parameters
global M_
v = zeros(n, numel(names));
for i = 1:numel(names)
    name = names{i};
    if startsWith(name, 'stderr ')
        name = name(8:end);
        type = 'measurement_errors_std'; if any(strcmp(M_.exo_names, name)), type = 'shocks_std'; end
    else
        type = 'parameters';
    end
    v(:, i) = s.(type).(name)(:);
end
end
