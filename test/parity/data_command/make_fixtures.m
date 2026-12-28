% Fixtures of the parity test of the data command (test/parity/data_command, README.md): the sample that MATLAB Dynare 7.2
% keeps (dataset_), the log likelihood on it, and what the commands that follow the estimation give, with data(file=...)
% in the place of the options datafile, first_obs, nobs of the estimation command; the option and error cases of
% cases.txt; the dates that dseries reads in a CSV file (date_formats.txt). Run it through run_matlab.sh. Uses MATLAB
% Dynare 7.2 routines only; no expected value is typed in here.
%
% Output (OUT_DIR): fixtures.csv, rows run,quantity,name,values...
%   error            the message of the error (commas replaced by semicolons), if the run stops
%   dates            first and last date of dataset_, number of observations (text)
%   param            the parameters of the likelihood evaluation (the initial values, or the mode file)
%   loglik           evaluate_likelihood at these parameters, on the data of the run
%   shock_decomposition (variable:component), realtime_pool, conditional_forecast (oo_.conditional_forecast.cond.Mean),
%   smoothed_shocks, smoothed_variables
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
global M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info
models = {'dc_sw_options', 'dc_sw_file', 'dc_sw_dated', 'dc_sw_ignored', 'dc_sw_mat', 'dc_sw_datafile_dated', 'dc_sw_rt_options', 'dc_sw_rt', ...
          'dc_nkm_options', 'dc_nkm_file', 'dc_nkm_dated', 'dc_nkm_m'};
lines = readlines('cases.txt');
for i = 1:numel(lines)
    if strlength(lines(i)) == 0 || startsWith(lines(i), '#'), continue, end
    part = split(lines(i), '|');
    fid = fopen([char(part(1)) '.mod'], 'w');
    fprintf(fid, '@#include "toy_common.inc"\n%s\n', strrep(char(part(2)), 'EST', 'mode_compute=0, mh_replic=0, plot_priors=0, nograph'));
    fclose(fid);
    models{end+1} = char(part(1)); %#ok<SAGROW>
end
if ~isempty(getenv('ONLY')), models = models(ismember(models, strsplit(getenv('ONLY'), ','))); end
fv = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fx('header', fv, 'The data command: rows run,quantity,name,values... (make_fixtures.m has the list of the quantities).', 'make_fixtures.m', stock_status);
for r = 1:numel(models)
    name = models{r};
    fx('clear');
    global M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info %#ok<REDEFGL>
    clear evaluate_likelihood
    try
        dynare(name, 'noclearall', 'nograph');
    catch ME
        fprintf(fv, '%s,error,,%s\n', name, strrep(strrep(ME.message, newline, ' '), ',', ';'));
        continue
    end
    if isa(dataset_, 'dseries') && dataset_.nobs > 0
        fprintf(fv, '%s,dates,,%s,%s,%d\n', name, char(dataset_.dates(1)), char(dataset_.dates(end)), dataset_.nobs);
        [~, ~, xparam1] = dynare_estimation_init(M_.endo_names, M_.fname, [], M_, options_, oo_, estim_params_, bayestopt_);
        for i = 1:numel(xparam1), fx('row', fv, sprintf('%s,param,%s', name, bayestopt_.name{i}), xparam1(i)); end
        fx('row', fv, sprintf('%s,loglik,', name), evaluate_likelihood(xparam1, M_, estim_params_, oo_, options_, bayestopt_));
    end
    if isfield(oo_, 'shock_decomposition')
        z = oo_.shock_decomposition; j = find(strcmp(M_.endo_names, 'y')); comps = [M_.exo_names; {'initial_values'; 'smoothed'}];
        for k = 1:size(z, 2), fx('row', fv, sprintf('%s,shock_decomposition,y:%s', name, comps{k}), z(j, k, :)); end
    end
    if isfield(oo_, 'realtime_shock_decomposition')
        z = oo_.realtime_shock_decomposition.pool; j = find(strcmp(M_.endo_names, 'y')); comps = [M_.exo_names; {'initial_values'; 'smoothed'}];
        for k = 1:size(z, 2), fx('row', fv, sprintf('%s,realtime_pool,y:%s', name, comps{k}), z(j, k, :)); end
    end
    if isfield(oo_, 'conditional_forecast')
        for v = {'y', 'robs', 'pinfobs'}, fx('row', fv, sprintf('%s,conditional_forecast,%s', name, v{1}), oo_.conditional_forecast.cond.Mean.(v{1})); end
    end
    if isfield(oo_, 'SmoothedShocks') && ~contains(name, 'dc_sw')
        f = fieldnames(oo_.SmoothedShocks);
        fx('row', fv, sprintf('%s,smoothed_shocks,%s', name, f{1}), oo_.SmoothedShocks.(f{1}));
        v = 'yg'; fx('row', fv, sprintf('%s,smoothed_variables,%s', name, v), oo_.SmoothedVariables.(v));
    end
end
% the dates of a CSV file
lines = readlines('date_formats.txt');
for i = 1:numel(lines)
    if strlength(lines(i)) == 0 || startsWith(lines(i), '#') || ~isempty(getenv('ONLY')), continue, end
    part = split(lines(i), '|'); file = ['dates_' char(part(1)) '.csv'];
    fid = fopen(file, 'w'); fprintf(fid, 'date,x\n'); fprintf(fid, '%s,%d\n', part(2), 1, part(3), 2, part(4), 3); fclose(fid);
    try
        d = dseries(file);
        fprintf(fv, '%s,file_dates,%s,%s,%s,%d\n', char(part(1)), strjoin(d.name', ' '), char(d.dates(1)), char(d.dates(end)), d.nobs);
    catch ME
        fprintf(fv, '%s,file_error,,%s\n', char(part(1)), strrep(strrep(ME.message, newline, ' '), ',', ';'));
    end
end
fclose(fv);
fprintf('make_fixtures: done\n');
