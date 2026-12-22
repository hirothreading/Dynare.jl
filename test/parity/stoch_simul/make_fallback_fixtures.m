% The zero-Hessian fallback of stoch_simul (M_.hessian_eq_zero, stoch_simul.m:57-60) and what
% follows it (PYDYNARE_TRIAGE.md #960): runs the .mod files of fallback/ (with ../linear/common.inc
% as common.inc) in MATLAB Dynare 7.2 and writes fixtures_fallback.csv: for each run whether it
% stopped with an error, the error identifier and message, M_.hessian_eq_zero, options_.order after
% the run and the fields of oo_.dr (sw2007_o2_forecast: ../sw2007/common.inc as sw2007_ss.inc). Run through
% run_fallback_matlab.sh. No value is typed in here.
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR must be set');
runs = {'linear_o1_forecast', 'linear_o2_forecast', 'linear_o3_forecast', 'linear_o2_sim', 'cubic_backward_o2', 'linear_backward_o2', ...
        'sw2007_o2_forecast'};
% oo_.irfs of linear_o2_sim (at order 1 after the fallback: deterministic) in fixtures_fallback_irf.csv
fid_irf = fopen(fullfile(outdir, 'fixtures_fallback_irf.csv'), 'w');
fprintf(fid_irf, '# oo_.irfs of fallback/linear_o2_sim.mod (README.md). Written by make_fallback_fixtures.m; do not edit.\n');
fprintf(fid_irf, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid_irf, 'run,name,index,value\n');
fid = fopen(fullfile(outdir, 'fixtures_fallback.csv'), 'w');
fprintf(fid, '# The zero-Hessian fallback and what follows it (fallback/*.mod, README.md). Written by make_fallback_fixtures.m; do not edit.\n');
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, 'run,status,hessian_eq_zero,order_after,dr_fields,identifier,message\n');
for k = 1:numel(runs)
    evalin('base', 'clear global M_ oo_ options_ estim_params_ bayestopt_');
    global M_ oo_ options_ %#ok<TLEV>
    status = 'ok'; ident = ''; msg = '';
    try
        dynare(runs{k}, 'noclearall', 'nograph');
    catch e
        status = 'error'; ident = e.identifier; msg = e.message;
    end
    hez = NaN; ord = NaN; fields = '';
    if ~isempty(M_) && isfield(M_, 'hessian_eq_zero'), hez = M_.hessian_eq_zero; end
    if ~isempty(options_) && isfield(options_, 'order'), ord = options_.order; end
    if ~isempty(oo_) && isfield(oo_, 'dr') && isstruct(oo_.dr), fields = strjoin(fieldnames(oo_.dr)', ' '); end
    msg = strrep(strrep(msg, newline, ' '), '"', '''');
    fprintf(fid, '%s,%s,%d,%d,"%s","%s","%s"\n', runs{k}, status, hez, ord, fields, ident, msg);
    fprintf('%s: %s %s\n', runs{k}, status, msg);
    if strcmp(runs{k}, 'linear_o2_sim') && strcmp(status, 'ok')
        f = fieldnames(oo_.irfs);
        for j = 1:numel(f)
            v = oo_.irfs.(f{j});
            for t = 1:numel(v)
                fprintf(fid_irf, '%s,%s,%d,%.17g\n', runs{k}, f{j}, t, v(t));
            end
        end
    end
end
fclose(fid);
fclose(fid_irf);
fprintf('make_fallback_fixtures: done\n');
