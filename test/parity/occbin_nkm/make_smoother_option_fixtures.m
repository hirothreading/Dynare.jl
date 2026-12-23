% Fixtures for the smoother options of occbin_setup (smoother_periods, smoother_maxit, smoother_check_ahead_periods,
% smoother_curb_retrench, smoother_periodic_solution, smoother_debug, smoother_inversion_filter), see README.md,
% "Smoother options". Run through run_matlab.sh make_smoother_option_fixtures. Uses MATLAB Dynare 7.2 only.
%
% Nine variants (nkm_pkf_smoother_opt_<variant>.mod: nkm_pkf_smoother.mod with the option in occbin_setup(...), so
% the option goes through the preprocessor and occbin.setup) at three points: the mode-file point of
% NKM_mh_mode_saved, and draws 18 and 241 of fixtures_smoother_branches_points.csv (mode file written by this script
% and substituted in a copy of the .mod). Per case: the estimation command with the original routines and with the
% instrumented +occbin copy (flags, loop counter), asserted identical. Writes (OUT_DIR)
%   fixtures_smoother_options.csv           variant,point,field,name,period,value : flags, SmoothedVariables (c inom inomnot pi y yg), SmoothedShocks
%   fixtures_smoother_options_regimes.csv   variant,point,history,iteration,period,regime,regimestart
%   smoother_option_checks.txt              per case: flags, difference to the default variant
% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
global SMTRACE
outdir = getenv('OUT_DIR');
L = @(varargin) smoother_lib(varargin{:});
t_total = tic;
dynroot = fileparts(which('dynare'));
workdir = pwd;
stamp = sprintf('# Dynare %s, MATLAB %s, %s, %s\n# Dynare files: %s', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')), stock_status);
variants = {'default', 'maxit1', 'maxit3', 'checkahead5', 'curb', 'periodic', 'periods20', 'debug', 'pkf_ivfsm'};
settings = {'', 'smoother_maxit=1', 'smoother_maxit=3', 'smoother_check_ahead_periods=5', 'smoother_curb_retrench', ...
            'smoother_periodic_solution', 'smoother_periods=20', 'smoother_debug', 'smoother_inversion_filter'};
keepvars = {'c', 'inom', 'inomnot', 'pi', 'y', 'yg'};
r0 = L('run_model', 'nkm_pkf_smoother_opt_default');
names = r0.bayestopt.name(:);
mfp = readtable('nkm_mode_file_point.csv', 'TextType', 'string');
assert(isequal(string(names), mfp.name));
P = readtable('fixtures_smoother_branches_points.csv', 'CommentStyle', '#', 'TextType', 'string');
points = {'mode_file_point', NaN; '18', 18; '241', 241};
fid = fopen(fullfile(outdir, 'fixtures_smoother_options.csv'), 'w');
fprintf(fid, '# OccBin smoother options of occbin_setup, NKM, PKF smoother (nkm_pkf_smoother_opt_<variant>.mod), MATLAB Dynare 7.2, see README.md. Written by make_smoother_option_fixtures.m; do not edit.\n%s\n', stamp);
fprintf(fid, '# field flag: error_flag, warning_flag (oo_.occbin.smoother), loop_counter (variable iter of DSGE_smoother at its end; 1 = the loop did not run), is_periodic, conditional_ran, conditional_converged, fallback_ran, realtime_successful, realtime_converged, results_stored, n_binding_final, n_binding_realtime (0/1 or counts; absent for the inversion-filter smoother, which stores only the regime history).\n');
fprintf(fid, '# SmoothedVariables for %s and SmoothedShocks for all shocks (levels, estimation command). When the smoother does not succeed (no results written to oo_) only the flags and the regime histories (if any) are present.\n', strjoin(keepvars, ' '));
fprintf(fid, 'variant,point,field,name,period,value\n');
fr = fopen(fullfile(outdir, 'fixtures_smoother_options_regimes.csv'), 'w');
fprintf(fr, '# Regime histories of the OccBin smoother options fixtures (final = oo_.occbin.smoother.regime_history, realtime = realtime_regime_history, iter = a row of regime_history_iter; the inversion-filter smoother has the final history only). Written by make_smoother_option_fixtures.m; do not edit.\n%s\nvariant,point,history,iteration,period,regime,regimestart\n', stamp);
chk = {'# Checks of the smoother option fixtures. Written by make_smoother_option_fixtures.m; do not edit.', stamp, ...
       '# Per case: flags, then max abs difference of SmoothedVariables / SmoothedShocks to the default variant at the same point, and whether the final regime history equals the default one.', ''};
ref = struct();
for ip = 1:size(points, 1)
    pname = points{ip, 1};
    if isnan(points{ip, 2})
        x = mfp.value; suffix = '';
    else
        rows = P(P.draw == points{ip, 2}, :);
        x = zeros(numel(names), 1);
        for k = 1:numel(names), x(k) = rows.value(rows.name == names{k}); end
    end
    if ~isnan(points{ip, 2})
        xparam1 = x; parameter_names = names; hh = eye(numel(x)); fval = 0; %#ok<NASGU>
        mfile = sprintf('nkm_opt_pt%d', points{ip, 2});
        save([mfile '.mat'], 'xparam1', 'hh', 'parameter_names', 'fval');
    end
    for iv = 1:numel(variants)
        v = variants{iv};
        mname = ['nkm_pkf_smoother_opt_' v];
        if ~isnan(points{ip, 2})
            txt = fileread([mname '.mod']);
            assert(contains(txt, 'mode_file=NKM_mh_mode_saved'));
            mname = [mname '_pt' pname];
            fm = fopen([mname '.mod'], 'w'); fprintf(fm, '%s', strrep(txt, 'mode_file=NKM_mh_mode_saved', ['mode_file=' mfile])); fclose(fm);
        end
        key = ['pt_' regexprep(pname, '\W', '_')];
        try
            smoother_uninstrument(workdir);
            orig = L('run_model', mname);
            smoother_instrument(dynroot, workdir);
            SMTRACE = struct();
            inst = L('run_model', mname);
            T = SMTRACE;
            smoother_uninstrument(workdir);
            if strcmp(v, 'pkf_ivfsm')
                ok = isequaln(orig.oo.SmoothedVariables, inst.oo.SmoothedVariables) && isequaln(orig.oo.SmoothedShocks, inst.oo.SmoothedShocks);
            else
                ok = L('compare_oo', orig.oo, inst.oo);
            end
            assert(ok, 'instrumented run differs from the original');
        catch ME
            smoother_uninstrument(workdir);
            msg = strtrim(strrep(strrep(ME.message, newline, ' '), ',', ';'));
            fprintf(fid, '%s,%s,error,%s,0,NaN\n', v, pname, msg);
            chk{end+1} = sprintf('%s @ %s: ERROR %s', v, pname, msg); %#ok<AGROW>
            continue
        end
        oo = orig.oo; sm = oo.occbin.smoother;
        flags = {};
        if isfield(sm, 'error_flag'), flags(end+1, :) = {'error_flag', sm.error_flag(1)}; end %#ok<AGROW>
        if isfield(sm, 'warning_flag'), flags(end+1, :) = {'warning_flag', sm.warning_flag}; end %#ok<AGROW>
        if isfield(T, 'loop_end')
            flags = [flags; {'loop_counter', T.loop_end.iter; 'is_periodic', T.loop_end.is_periodic; ...
                'conditional_ran', double(isfield(T, 'conditional_ran')); ...
                'conditional_converged', double(isfield(T, 'conditional_converged') && T.conditional_converged); ...
                'fallback_ran', double(isfield(T, 'fallback_ran')); 'realtime_successful', T.pre.is_realtime_smoother_successful; ...
                'realtime_converged', T.pre.is_realtime_smoother_converged; 'results_stored', double(isfield(oo, 'SmoothedVariables'))}]; %#ok<AGROW>
        end
        if isfield(sm, 'regime_history')
            flags(end+1, :) = {'n_binding_final', numel(L('binding_periods', sm.regime_history))}; %#ok<AGROW>
        end
        if isfield(sm, 'realtime_regime_history')
            flags(end+1, :) = {'n_binding_realtime', numel(L('binding_periods', sm.realtime_regime_history))}; %#ok<AGROW>
        end
        for j = 1:size(flags, 1), fprintf(fid, '%s,%s,flag,%s,0,%d\n', v, pname, flags{j, 1}, flags{j, 2}); end
        has_res = isfield(oo, 'SmoothedVariables');   % absent when the smoother did not succeed (no results written to oo_)
        if has_res
            for q = 1:numel(keepvars)
                val = oo.SmoothedVariables.(keepvars{q});
                for t = 1:numel(val), fprintf(fid, '%s,%s,SmoothedVariables,%s,%d,%.17g\n', v, pname, keepvars{q}, t, val(t)); end
            end
            sn = fieldnames(oo.SmoothedShocks);
        else
            sn = {};
        end
        for q = 1:numel(sn)
            val = oo.SmoothedShocks.(sn{q});
            for t = 1:numel(val), fprintf(fid, '%s,%s,SmoothedShocks,%s,%d,%.17g\n', v, pname, sn{q}, t, val(t)); end
        end
        hs = {'regime_history', 'final'; 'realtime_regime_history', 'realtime'};
        for h = 1:2
            if isfield(sm, hs{h, 1})
                rh = sm.(hs{h, 1});
                for t = 1:numel(rh), fprintf(fr, '%s,%s,%s,1,%d,%s,%s\n', v, pname, hs{h, 2}, t, strtrim(sprintf('%d ', rh(t).regime)), strtrim(sprintf('%d ', rh(t).regimestart))); end
            end
        end
        if isfield(sm, 'regime_history_iter')
            for it = 1:size(sm.regime_history_iter, 1)
                for t = 1:size(sm.regime_history_iter, 2)
                    rr = sm.regime_history_iter(it, t);
                    fprintf(fr, '%s,%s,iter,%d,%d,%s,%s\n', v, pname, it, t, strtrim(sprintf('%d ', rr.regime)), strtrim(sprintf('%d ', rr.regimestart)));
                end
            end
        end
        % difference to the default variant at this point
        if strcmp(v, 'default'), ref.(key) = oo; end
        d0 = ref.(key);
        dv = NaN; ds = NaN;
        if has_res && isfield(d0, 'SmoothedVariables')
            dv = 0; ds = 0;
            for q = 1:numel(keepvars), dv = max(dv, max(abs(oo.SmoothedVariables.(keepvars{q}) - d0.SmoothedVariables.(keepvars{q})))); end
            for q = 1:numel(sn), ds = max(ds, max(abs(oo.SmoothedShocks.(sn{q}) - d0.SmoothedShocks.(sn{q})))); end
        end
        same_final = isfield(oo.occbin.smoother, 'regime_history') && isfield(d0.occbin.smoother, 'regime_history') && isequaln(oo.occbin.smoother.regime_history, d0.occbin.smoother.regime_history);
        fl = strjoin(arrayfun(@(j) sprintf('%s=%d', flags{j, 1}, flags{j, 2}), 1:size(flags, 1), 'UniformOutput', false), ' ');
        chk{end+1} = sprintf('%s @ %s: %s | diff to default: variables %.3g, shocks %.3g, final regimes equal %d', v, pname, fl, dv, ds, same_final); %#ok<AGROW>
    end
end
fclose(fid); fclose(fr);
chk{end+1} = '';
chk{end+1} = sprintf('Computing time of make_smoother_option_fixtures: %.0f s', toc(t_total));
fo = fopen(fullfile(outdir, 'smoother_option_checks.txt'), 'w'); fprintf(fo, '%s\n', strjoin(chk, newline)); fclose(fo);
fprintf('%s\n', strjoin(chk, newline));
fprintf('make_smoother_option_fixtures: done\n');
