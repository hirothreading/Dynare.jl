% Writes fixtures.csv for the OccBin NKM parity test (see README.md): log prior and log
% likelihood under the piecewise Kalman filter (pkf) and the inversion filter (ivf), at the prior
% mean and at the mode-file point. Run it through run_matlab.sh make_fixtures. Uses MATLAB
% Dynare 7.2 routines only; no values are typed in here.

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outfile = fullfile(getenv('OUT_DIR'), 'fixtures.csv');
t = readtable('nkm_mode_file_point.csv', 'TextType', 'string');
rows = {};
for f = ["pkf", "ivf"]
    dynare(char("nkm_" + f), 'noclearall', 'nograph')
    names = bayestopt_.name(:);
    assert(isequal(string(names), t.name), 'parameter order differs from nkm_mode_file_point.csv');
    points = {'prior_mean', bayestopt_.p1; 'mode_file_point', t.value};
    clear evaluate_likelihood
    for p = 1:size(points, 1)
        x = points{p, 2};
        if f == "pkf"
            % prior quantities don't depend on the filter: write them once
            for i = 1:numel(names)
                rows(end+1, :) = {points{p, 1}, 'param', names{i}, x(i)};
                lp = priordens(x(i), bayestopt_.pshape(i), bayestopt_.p6(i), bayestopt_.p7(i), bayestopt_.p3(i), bayestopt_.p4(i));
                rows(end+1, :) = {points{p, 1}, 'logprior', names{i}, lp};
            end
            rows(end+1, :) = {points{p, 1}, 'logprior_total', '', ...
                priordens(x, bayestopt_.pshape, bayestopt_.p6, bayestopt_.p7, bayestopt_.p3, bayestopt_.p4)};
        end
        rows(end+1, :) = {points{p, 1}, char("loglik_" + f), '', ...
            evaluate_likelihood(x, M_, estim_params_, oo_, options_, bayestopt_)};
    end
    if f == "pkf"
        for i = 1:numel(names)
            rows(end+1, :) = {'', 'prior_mean', names{i}, bayestopt_.p1(i)};
        end
    end
end
fid = fopen(outfile, 'w');
fprintf(fid, '# OccBin NKM parity fixtures. Written by make_fixtures.m; do not edit.\n');
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, 'point,quantity,name,value\n');
for r = 1:size(rows, 1)
    fprintf(fid, '%s,%s,%s,%.17g\n', rows{r, 1}, rows{r, 2}, rows{r, 3}, rows{r, 4});
end
fclose(fid);
fprintf('wrote %s\n', outfile);
