% smoother2histval after an MCMC on a model with an auxiliary variable (PYDYNARE_TRIAGE.md #266;
% README.md). Run it through `run_matlab.sh make_s2h_fixtures`. Uses MATLAB Dynare 7.2 routines
% only; no expected value is typed in here.
% 1. s2h_simulate.mod: 120 periods of w and z (set_dynare_seed(7)), written to s2h_data.csv (the
%    data of the two runs below, read by both sides).
% 2. s2h_mcmc.mod (MCMC, smoother, smoother2histval) and s2h_mode.mod (classical smoother at the
%    mode, smoother2histval): fixtures_s2h.csv with M_.endo_histval, oo_.steady_state, the fields
%    of oo_.SmoothedVariables(.Mean), the last smoothed value of each of these, and whether
%    smoother2histval warned.
% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR must be set');
global M_ oo_ options_
dynare('s2h_simulate', 'noclearall', 'nograph');
iw = strmatch('w', M_.endo_names, 'exact'); iz = strmatch('z', M_.endo_names, 'exact');
Y = oo_.endo_simul([iw iz], 2:end)';
fid = fopen(fullfile(outdir, 's2h_data.csv'), 'w');
fprintf(fid, 'w,z\n');
fprintf(fid, '%.17g,%.17g\n', Y');
fclose(fid);
copyfile(fullfile(outdir, 's2h_data.csv'), 's2h_data.csv');

fid = fopen(fullfile(outdir, 'fixtures_s2h.csv'), 'w');
fprintf(fid, '# smoother2histval after an MCMC (s2h_mcmc) and after the classical smoother (s2h_mode) (README.md). Written by make_s2h_fixtures.m; do not edit.\n');
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, 'run,quantity,name,value\n');
for run = {'s2h_mcmc', 's2h_mode'}
    evalin('base', 'clear global M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info estimation_info');
    global M_ oo_ options_ %#ok<TLEV>
    lastwarn('');
    dynare(run{1}, 'noclearall', 'nograph');
    [w, ~] = lastwarn();
    warned = double(contains(w, 'smoother2histval although smoothed values have not been computed'));
    fprintf(fid, '%s,warning,,%d\n', run{1}, warned);
    fprintf(fid, '%s,maximum_lag,,%d\n', run{1}, M_.maximum_lag);
    for i = 1:M_.endo_nbr
        for l = 1:size(M_.endo_histval, 2)
            fprintf(fid, '%s,endo_histval,%s,%.17g\n', run{1}, M_.endo_names{i}, M_.endo_histval(i, l));
        end
        fprintf(fid, '%s,steady_state,%s,%.17g\n', run{1}, M_.endo_names{i}, oo_.steady_state(i));
    end
    sv = oo_.SmoothedVariables;
    if isfield(sv, 'Mean'), sv = sv.Mean; end
    f = fieldnames(sv);
    for j = 1:numel(f)
        fprintf(fid, '%s,smoothed_last,%s,%.17g\n', run{1}, f{j}, sv.(f{j})(end));
    end
end
fclose(fid);
fprintf('make_s2h_fixtures: done\n');
