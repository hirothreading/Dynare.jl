function bvar_case(when, command)
% Called before and after each BVAR command of a case (make_fixtures.m): sets the generator; stores the results of the command in
% fixtures.csv and checks that it made exactly the draws of the beginning of the sequence.
global BVAR_LOG oo_ options_ M_
if strcmp(when, 'before')
    oo_.bvar = [];      % so that what is stored below comes from this command
    rng(1, 'twister');
    return
end
now_ = rng;
BVAR_LOG.k = BVAR_LOG.k + 1;
row = @(q, v) fx('row', BVAR_LOG.fid, sprintf('%s,%d,%s', BVAR_LOG.name, BVAR_LOG.k, q), v);
lags = str2double(regexp(regexprep(command, '\(.*=.*\)', ''), '\d+', 'match', 'once'));
assert(lags >= 1);
names = options_.varobs;
if startsWith(command, 'bvar_density')
    row('log_marginal_data_density', oo_.bvar.log_marginal_data_density);
    for p = 1:lags
        for d = {'posterior', 'prior'}
            for q = {'df', 'S', 'XXi', 'PhiHat'}, row(sprintf('%s.%d.%s', d{1}, p, q{1}), oo_.bvar.(d{1}){p}.(q{1})); end
        end
    end
    n = 0;
else
    [ny, nx, posterior] = bvar.toolbox(lags);
    models = options_.bvar_replic;
    n = posterior.df*ny + (ny*lags+nx)*ny;
    if startsWith(command, 'bvar_forecast')
        models = models+1;
        n = n + options_.forecast*ny;
        for t = {'with_shocks', 'no_shock'}
            for s = {'Mean', 'Median', 'Var', 'HPDsup', 'HPDinf'}
                for v = names(:)', row(sprintf('%s.%s.%s', t{1}, s{1}, v{1}), oo_.bvar.forecast.(t{1}).(s{1}).(v{1})); end
            end
        end
        if isfield(oo_.bvar.forecast, 'rmse')
            for v = names(:)', row(['rmse.' v{1}], oo_.bvar.forecast.rmse.(v{1})); end
        end
        s = load([M_.dname '/bvar_forecast/simulations.mat']);
        assert(size(s.sims_with_shocks, 3) == models);
        row('sims_with_shocks.last', s.sims_with_shocks(:, :, end));
        row('sims_no_shock.last', s.sims_no_shock(:, :, end));
    else
        for s = {'Mean', 'Median', 'Var', 'Upper_bound', 'Lower_bound'}
            for v = names(:)'
                for e = names(:)', row(sprintf('%s.%s.%s', s{1}, v{1}, e{1}), oo_.bvar.irf.(s{1}).(v{1}).(e{1})); end
            end
        end
        s = load([M_.dname '/bvar_irf/simulations.mat']);
        row('sampled_irfs.last', s.sampled_irfs(:, :, :, end));
    end
    n = n*models;
end
rng(1, 'twister');
randn(n, 1);
then_ = rng;
assert(isequal(now_.State, then_.State), 'the command made other draws than expected: %s', command);
BVAR_LOG.ndraws = max(BVAR_LOG.ndraws, n);
end
