function make_mcmc_initial_fixtures()
% The random initial states of the smoother after an MCMC with smoothed_state_uncertainty (README.md, "The random initial
% states, deterministic"). Run through run_matlab_mcmc_initial.sh. Uses stock MATLAB Dynare 7.2; nothing is typed in.
%
% Repeats the run of nkm_pkf_smoother_mcmc.mod of make_mcmc_fixtures.m (the same seed) with a copy of
% prior_posterior_statistics_core.m that records each draw's random initial state and changes nothing else
% (../occbin_filter_options/record_initial_state72.m), checks that the parameter draws, the smoothed variables and shocks of
% draws 1, 25 and 50 and the posterior statistics are those of the committed fixtures_smoother_mcmc_pkf_*.csv, bit for bit,
% and writes fixtures_smoother_mcmc_pkf_initial.csv (OUT_DIR), ragged rows without header variant,draw,object,name,values
% (write_initial_state72.m, 'initial').
global M_ oo_ %#ok<GVMIS>
stock_status = use_stock_dynare72();
outdir = getenv('OUT_DIR');
use_replaced_dynare72('estimation/prior_posterior_statistics_core.m', record_initial_state72());
fx('clear');
setappdata(0, 'RIS', struct('draw', {{}}));
dynare('nkm_pkf_smoother_mcmc', 'noclearall', 'nograph');
global M_ oo_ %#ok<GVMIS,TLEV,REDEF>
R = getappdata(0, 'RIS');
% the committed fixtures
P = readmatrix('fixtures_smoother_mcmc_pkf_draws.csv', 'CommentStyle', '#', 'NumHeaderLines', 0);
P = P(~any(isnan(P), 2), :);
deep = cell2mat(cellfun(@(d) d.deep, R.draw(:), 'UniformOutput', false));
assert(isequal(P(:, 3:end), deep), 'the parameter draws are not those of the committed fixtures');
n = 0;
for l = regexp(fileread('fixtures_smoother_mcmc_pkf_perdraw.csv'), '\r?\n', 'split')
    c = strsplit(l{1}, ',');
    if numel(c) ~= 5 || ~any(strcmp(c{1}, {'smoothed', 'shock'})), continue, end
    d = R.draw{str2double(c{2})}; t = str2double(c{4});
    if strcmp(c{1}, 'shock')
        v = d.etahat(strcmp(M_.exo_names, c{3}), t);
    else
        i = find(strcmp(M_.endo_names, c{3}));
        v = d.alphahat(d.order == i, t) + d.ss(i);
    end
    assert(isequal(v, str2double(c{5})), 'not the committed value: %s', l{1});
    n = n + 1;
end
m = 0;
for l = regexp(fileread('fixtures_smoother_mcmc_pkf_mean.csv'), '\r?\n', 'split')
    c = strsplit(l{1}, ',');
    if numel(c) ~= 5 || ~any(strcmp(c{1}, {'SmoothedVariables', 'SmoothedShocks'})), continue, end
    v = oo_.(c{1}).(c{2}).(c{3});
    assert(isequal(v(str2double(c{4})), str2double(c{5})), 'not the committed value: %s', l{1});
    m = m + 1;
end
fprintf('RESULT equal to the committed fixtures: %d draws, %d values of draws 1, 25 and 50, %d posterior statistics\n', size(deep, 1), n, m);
assert(n > 0 && m > 0);
f = fopen(fullfile(outdir, 'fixtures_smoother_mcmc_pkf_initial.csv'), 'w');
fx('header', f, 'The random initial states of the run of fixtures_smoother_mcmc_pkf_*.csv (nkm_pkf_smoother_mcmc.mod, seed 20261220, 50 draws). Ragged rows without header: variant,draw,object,name,values (../occbin_filter_options/write_initial_state72.m)', 'make_mcmc_initial_fixtures.m', stock_status);
write_initial_state72(f, 'stock', R, M_, {'initial'});
fclose(f);
fprintf('RESULT tries: at most %d; failed smoothers: %d\n', max(cellfun(@(d) size(d.x0, 2), R.draw)), sum(cellfun(@(d) sum(d.error ~= 0), R.draw)));
fprintf('make_mcmc_initial_fixtures: done\n');
end
