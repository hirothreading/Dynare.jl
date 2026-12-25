function make_fixtures_mcmc_initial()
% Fixtures of the smoother after an MCMC with OccBin constraints, a unit root, the diffuse filter and
% smoothed_state_uncertainty (README.md, "After an MCMC: the random initial state"), from stock Dynare 7.2 and from Dynare 7.2
% with the N_1 line of missing_DiffuseKalmanSmootherH3_Z.m corrected (../_common/use_fixed_diffuse_smoother72.m). Run it
% through run_matlab_mcmc_initial.sh. No expected value is typed in here. A function: dynare runs the driver in the base
% workspace.
%
% Each case runs twice with the same seed; a copy of prior_posterior_statistics_core.m records each draw
% (record_initial_state72.m). Output (OUT_DIR), one file per case, fixtures_mcmc_initial_<case>.csv, ragged rows without header
% variant,draw,object,name,values: the rows of write_initial_state72.m ('initial' for both variants, 'results' for the
% corrected one; draws 1, 5 and 10 only for the last two cases), and with draw 0
%   mean_<field>, var_<field>,<name>  the posterior mean (and variance) of the smoothed variables and shocks (both variants) and
%                      the mean of the updated variables, of the state in period 0, of the variables 1 and 4 steps ahead and
%                      of the variances State_uncertainty (corrected one)
%   param (draws 1 to 10),<name>  the parameters (the same in both runs: asserted, as are the random numbers z)
%   min_eigenvalue,    of the variance of the state in period 0, each draw
%   series_moved,      the largest change of a smoothed variable by the correction, each draw (variant fixed)
stock_status = use_stock_dynare72();
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
use_fixed_diffuse_smoother72('off');
fixed_status = use_fixed_diffuse_smoother72('h3_n1');
statuses = sprintf('variant stock: %s; variant fixed: the same, %s', stock_status, fixed_status);
pkf = 'occbin_setup(likelihood_piecewise_kalman_filter);';
%        case    data    setup    draws whose results are stored
cases = {'full', 'full', pkf, 1:10; ...
         'late', 'late', pkf, 1:10; ...
         'ivfl', 'late', 'occbin_setup(likelihood_inversion_filter, smoother_piecewise_kalman_filter);', [1 5 10]; ...
         'ivf',  'late', 'occbin_setup(likelihood_inversion_filter, smoother_inversion_filter);', [1 5 10]};
for q = 1:size(cases, 1)
    [tag, data, setup] = cases{q, 1:3};
    what = sprintf('case %s: %s occopt_rw_%s.csv, nobs = 60, diffuse_filter, smoothed_state_uncertainty, seed 20261229, mh_replic = 50, sub_draws = 10.', tag, setup, data);
    f = fopen(fullfile(outdir, ['fixtures_mcmc_initial_' tag '.csv']), 'w');
    fx('header', f, ['The OccBin smoother after an MCMC with diffuse periods and random initial states, stock and corrected MATLAB (README.md); ' what ' Ragged rows without header: variant,draw,object,name,values'], 'make_fixtures_mcmc_initial.m', statuses);
    R = struct(); means = struct();
    for variant = {'stock', 'fixed'}
        v = variant{1};
        if strcmp(v, 'stock'), use_fixed_diffuse_smoother72('off'); else, use_fixed_diffuse_smoother72('h3_n1'); end
        use_replaced_dynare72('estimation/prior_posterior_statistics_core.m', record_initial_state72());
        mname = sprintf('mi_%s_%s', tag, v);
        fid = fopen([mname '.mod'], 'w');
        fprintf(fid, '@#include "nkm_rw.inc"\nset_dynare_seed(20261229);\n%s\nestimation(datafile=''occopt_rw_%s.csv'', nobs=60, mode_file=NKM_mh_mode_saved, mode_compute=0, mh_replic=50, sub_draws=10, nodiagnostic, plot_priors=0, nograph, smoother, consider_all_endogenous, filter_step_ahead=[1,4], smoothed_state_uncertainty, diffuse_filter);\n', setup, data);
        fclose(fid);
        [oo, M, options, names] = run_case(mname);
        r = getappdata(0, 'RIS'); R.(v) = r;
        assert(numel(r.draw) == 10 && all(cellfun(@(d) isfield(d, 'alphahat'), r.draw)), 'a draw failed');
        if strcmp(v, 'fixed')
            for b = 1:10, for i = 1:numel(names), fx('row', f, sprintf('fixed,%d,param,%s', b, names{i}), r.draw{b}.deep(i)); end, end
            write_initial_state72(f, v, r, M, {'initial', 'results'}, cases{q, 4});
        else
            write_initial_state72(f, v, r, M, {'initial'});
        end
        for field = {'SmoothedVariables', 'SmoothedShocks'}
            for st = {'Mean', 'Var'}
                S = oo.(field{1}).(st{1});
                for n = fieldnames(S)', fx('row', f, sprintf('%s,0,%s_%s,%s', v, lower(st{1}), field{1}, n{1}), S.(n{1})); end
            end
        end
        if strcmp(v, 'fixed') && ~strcmp(tag, 'ivf')
            for n = fieldnames(oo.UpdatedVariables.Mean)', fx('row', f, sprintf('fixed,0,mean_UpdatedVariables,%s', n{1}), oo.UpdatedVariables.Mean.(n{1})); end
            for n = fieldnames(oo.Smoother.Init_State.Mean)', fx('row', f, sprintf('fixed,0,mean_Init_State,%s', n{1}), oo.Smoother.Init_State.Mean.(n{1})); end
        end
        if isfield(oo, 'FilteredVariablesKStepAhead') && strcmp(v, 'fixed')
            K = oo.FilteredVariablesKStepAhead;
            for k = 1:size(K, 1), for i = 1:M.endo_nbr, fx('row', f, sprintf('fixed,0,mean_filtered%d,%s', options.filter_step_ahead(k), M.endo_names{i}), K(k, i, :)); end, end
        end
        if isfield(oo, 'Smoother') && isfield(oo.Smoother, 'State_uncertainty') && strcmp(v, 'fixed')
            V = oo.Smoother.State_uncertainty.Mean;
            for i = 1:M.endo_nbr, fx('row', f, sprintf('fixed,0,mean_State_uncertainty,%s', M.endo_names{i}), V(i, i, :)); end
        end
        has = ~isempty(r.draw{1}.V0);
        if has
            e = cellfun(@(d) min(eig(0.5*(d.V0 + d.V0'))), r.draw);
            fx('row', f, sprintf('%s,0,min_eigenvalue,', v), e);
            fprintf('RESULT %s: smallest eigenvalue of the variance in period 0 %.3g to %.3g, rank %d to %d, tries %d to %d\n', mname, min(e), max(e), ...
                min(cellfun(@(d) numel(d.S), r.draw)), max(cellfun(@(d) numel(d.S), r.draw)), min(cellfun(@(d) size(d.x0, 2), r.draw)), max(cellfun(@(d) size(d.x0, 2), r.draw)));
        end
        fprintf('RESULT %s: smoothed_state_uncertainty after the estimation: %d\n', mname, options.smoothed_state_uncertainty);
    end
    moved = zeros(1, 10);
    for b = 1:10
        s = R.stock.draw{b}; c = R.fixed.draw{b};
        assert(isequal(s.deep, c.deep) && isequal(s.z, c.z), 'the runs differ in their draws');
        moved(b) = max(abs(s.alphahat(:) - c.alphahat(:)));
    end
    fx('row', f, 'fixed,0,series_moved,', moved);
    fprintf('RESULT %s: largest change of a smoothed variable by the correction, per draw: %s\n', tag, sprintf('%.2g ', moved));
    fclose(f);
end
use_fixed_diffuse_smoother72('off');
fprintf('make_fixtures_mcmc_initial: done\n');
end

function [oo, M, options, names] = run_case(mname)
global M_ oo_ options_ bayestopt_ %#ok<GVMIS>
fx('clear');
setappdata(0, 'RIS', struct('draw', {{}}));
fprintf('\n#### %s\n', mname);
dynare(mname, 'noclearall', 'nograph');
global M_ oo_ options_ bayestopt_ %#ok<GVMIS,TLEV,REDEF>
oo = oo_; M = M_; options = options_; names = bayestopt_.name;
end
