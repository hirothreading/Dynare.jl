% MATLAB Dynare 7.2 reference fixtures of rplot, dynatype, dynasave, save_params_and_steady_state,
% load_params_and_steady_state, set_param_value, set_shock_stderr_value and dynare_version (README.md). Run through
% run_matlab.sh. No expected value is typed in. Output (OUT_DIR):
%   matlab_*.txt, matlab_*.mat  the files that the .mod files write (dynatype, dynasave, save_params_and_steady_state)
%   fixtures_rplot.csv          the data of rplot's figures: run,call,panel,line,quantity,v1,... (%.17g)
%   fixtures_small2_info.csv    run,call,name,value (rplot: file names, titles, styles), errors, sizes
%   fixtures_format.txt         sprintf('%15.8g') and sprintf('%.16g') of a few numbers
% julia_sv_steady.txt and julia_sw_saved.txt are inputs: files that Dynare.jl wrote (make_julia_files.jl), which MATLAB
% reads here. Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m).
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
copyfile('capture_dyn_saveas.m', 'dyn_saveas.m');
clear functions; rehash path;
assert(strcmp(which('dyn_saveas'), fullfile(pwd, 'dyn_saveas.m')), 'the capturing dyn_saveas is not the one MATLAB calls');
outdir = getenv('OUT_DIR');
global RPLOT_FID RPLOT_INFO RPLOT_RUN RPLOT_CALL
global M_ oo_ options_
RPLOT_FID = fopen(fullfile(outdir, 'fixtures_rplot.csv'), 'w');
RPLOT_INFO = fopen(fullfile(outdir, 'fixtures_small2_info.csv'), 'w');
fx('header', RPLOT_FID, 'Data of the figures of rplot: run,call,panel,line,quantity,values.', 'make_fixtures.m', stock_status);
fx('header', RPLOT_INFO, 'rplot file names, titles, styles and errors: run,call,name,value.', 'make_fixtures.m', stock_status);
fprintf(RPLOT_INFO, 'all,0,dynare_version,%s\n', dynare_version());

ff = fopen(fullfile(outdir, 'fixtures_format.txt'), 'w');
v = [0 -0 NaN Inf -Inf 1e-300 1e10 123456789 -1.5e-7 pi*1e20 0.1+0.2 -2/3 100 -100.5 1/3 12345.678901234567];
fprintf(ff, '%15.8g\n', v);
fprintf(ff, '%.16g\n', v);
fclose(ff);

% name of the run, the files it writes (the MATLAB copy gets the prefix matlab_)
runs = { 'sv_save',      {'sv_initval.txt', 'sv_steady.txt'};
         'sv_noinit',    {'sv_noinit.txt'};
         'sv_load',      {'sv_loaded.txt'};
         'sv_fromjulia', {'sv_fromjulia.txt'};
         'ev_save',      {'ev_endval.txt', 'ev_steady.txt'};
         'ev_load',      {'ev_loaded.txt', 'ev_path'};
         'sw_save',      {'sw_saved.txt'};
         'sw_load',      {'sw_loaded.txt', 'sw_loaded_steady.txt'};
         'sw_fromjulia', {'sw_fromjulia.txt'};
         'pf',           {'pf_all', 'pf_sel', 'pf_all.mat', 'pf_sel.mat'};
         'ss',           {'ss_all', 'ss_sel', 'ss_sel.mat'};
         'ep',           {'ep_all', 'ep_sel', 'ep_sel.mat', 'ep_after_ss'};
         'ss_short',     {};
         'err_dynatype', {};
         'err_dynasave', {};
         'err_rplot',    {};
         'acc',          {'acc.txt'};
         'acc_err',      {};
         'acc_err2',     {} };
for r = 1:size(runs, 1)
    name = runs{r, 1};
    fx('clear'); global M_ oo_ options_ %#ok<REDEFGL>
    RPLOT_RUN = name; RPLOT_CALL = 0;
    if strcmp(name, 'sw_load'), copyfile(fullfile(outdir, 'matlab_sw_saved.txt'), '.'); end
    try
        evalc('dynare(name, ''noclearall'', ''nograph'');');
    catch ME
        msg = strrep(strrep(ME.message, newline, ' '), ',', ';');
        fprintf(RPLOT_INFO, '%s,0,error,%s\n', name, msg);
        fprintf('%s: ERROR %s\n', name, msg);
    end
    for f = runs{r, 2}
        g = f{1};
        if ~contains(g, '.'), h = [g '.txt']; else, h = g; end
        if exist(fullfile(pwd, g), 'file') == 2
            copyfile(g, fullfile(outdir, ['matlab_' h]));
        else
            fprintf(RPLOT_INFO, '%s,0,missing,%s\n', name, g);
            fprintf('%s: missing %s\n', name, g);
        end
    end
    if strcmp(name, 'acc')
        fx('row', RPLOT_FID, 'acc,0,0,0,Sigma_e', M_.Sigma_e(:));
        fx('row', RPLOT_FID, 'acc,0,0,0,var', oo_.var(:));
    end
end
fclose(RPLOT_FID); fclose(RPLOT_INFO);
delete('dyn_saveas.m');
fprintf('make_fixtures: done\n');
