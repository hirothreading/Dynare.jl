% MATLAB Dynare 7.2 reference fixtures for the theoretical moments of models with a unit root (README.md).
% For each model: whether stoch_simul runs or the error it raises, the decision rule (ghx, ghu), the
% theoretical moments it stores in oo_ (mean, var, autocorr, contemporaneous_correlation,
% variance_decomposition, conditional_variance_decomposition), and the Lyapunov solver's own input and
% output (lyapunov_symm on the transition matrix of the states, as th_autocovariances.m calls it). No
% OccBin, no MCMC: the stock-7.2 switch (../_common/use_stock_dynare72.m) is not needed. Run it through
% run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no expected value is typed in.
%
% Output (OUT_DIR): fixtures.csv (run,quantity,name,name2,value; %.17g; NaN and Inf as MATLAB prints them;
% the error message of a run that stops is in the row 'error', as text after the last comma, commas
% replaced by semicolons).
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ options_ oo_
f = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fprintf(f, '# Theoretical moments of models with a unit root (test/parity/unit_root_moments/README.md): written by make_fixtures.m\n');
fprintf(f, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(f, 'run,quantity,name,name2,value\n');
runs = {'ur_mcc', 'ur_mcc_o2', 'ur_mcc_prune', 'ur_mcc_hp', 'ur_mcc_bp', 'ur_mcc_sub', 'ur_mcc_sub_print', 'ur_mcc_mix', ...
        'ur_coint', 'ur_neg', 'ur_edge_in', 'ur_edge_out', 'ur_qz_in', 'ur_qz_out', ...
        'ur_two', 'ur_i2', 'ur_cplx', 'ur_scalar', 'ur_sgu2003'};
for ir = 1:numel(runs)
    name = runs{ir};
    evalin('base', 'clear global M_ oo_ options_');
    evalin('base', 'clear var_list_');
    global M_ options_ oo_ %#ok<REDEFGL>
    msg = '';
    lastwarn('');
    try
        dynare(name, 'noclearall', 'nograph');
    catch err
        msg = err.message;
    end
    [wmsg, wid] = lastwarn;
    % stoch_simul.m sets an empty qz_criterium to 1 + 1e-6 and restores options_ when it returns
    qz_criterium = options_.qz_criterium;
    if isempty(qz_criterium)
        qz_criterium = 1+1e-6;
    end
    fprintf(f, '%s,qz_criterium,,,%.17g\n', name, qz_criterium);
    fprintf(f, '%s,solved,,,%d\n', name, isempty(msg));
    if ~isempty(wid)
        fprintf(f, '%s,last_warning,%s,,%s\n', name, wid, strrep(strrep(wmsg, ',', ';'), newline, ' '));
    end
    if ~isempty(msg)
        fprintf(f, '%s,error,,,%s\n', name, strrep(strrep(msg, ',', ';'), newline, ' '));
        fprintf('POINT %s: error: %s\n', name, strrep(msg, newline, ' '));
        continue
    end
    % decision rule, rows in declaration order (auxiliary variables included), columns: the states in
    % decision-rule order, by number
    for i = 1:M_.endo_nbr
        k = oo_.dr.inv_order_var(i);
        for j = 1:M_.nspred
            fprintf(f, '%s,ghx,%s,%d,%.17g\n', name, M_.endo_names{i}, j, oo_.dr.ghx(k, j));
        end
        for j = 1:M_.exo_nbr
            fprintf(f, '%s,ghu,%s,%s,%.17g\n', name, M_.endo_names{i}, M_.exo_names{j}, oo_.dr.ghu(k, j));
        end
    end
    % the Lyapunov solver as th_autocovariances.m calls it (states in decision-rule order)
    [A, B] = kalman_transition_matrix(oo_.dr, M_.nstatic + (1:M_.nspred)', 1:M_.nspred);
    Bv = B*M_.Sigma_e*B';
    [x, u] = lyapunov_symm(A, Bv, options_.lyapunov_fixed_point_tol, qz_criterium, ...
                           options_.lyapunov_complex_threshold, [], options_.debug);
    fprintf(f, '%s,lyap_k,,,%d\n', name, size(u, 2));
    uu = u*u';
    for i = 1:size(A, 1)
        for j = 1:size(A, 1)
            fprintf(f, '%s,lyap_A,%d,%d,%.17g\n', name, i, j, A(i, j));
            fprintf(f, '%s,lyap_B,%d,%d,%.17g\n', name, i, j, Bv(i, j));
            fprintf(f, '%s,lyap_x,%d,%d,%.17g\n', name, i, j, x(i, j));
            if ~isempty(u)
                fprintf(f, '%s,lyap_uu,%d,%d,%.17g\n', name, i, j, uu(i, j));
            end
        end
    end
    if options_.order == 2 && ~options_.pruning
        % the order-2 mean correction of the states, as th_autocovariances.m computes it: the right-hand
        % side Ex and the solution of (eye - ghx(states, :)) \ Ex
        index_states = M_.nstatic + (1:M_.nspred)';
        Ex = (oo_.dr.ghs2(index_states) + oo_.dr.ghxx(index_states, :)*x(:) + oo_.dr.ghuu(index_states, :)*M_.Sigma_e(:))/2;
        lastwarn('');
        Ex2 = (eye(M_.nspred) - oo_.dr.ghx(index_states, :))\Ex;
        [wmsg2, wid2] = lastwarn;
        for i = 1:M_.nspred
            fprintf(f, '%s,ex_rhs,%d,,%.17g\n', name, i, Ex(i));
            fprintf(f, '%s,ex_sol,%d,,%.17g\n', name, i, Ex2(i));
        end
        fprintf(f, '%s,ex_warning,%s,,%s\n', name, wid2, strrep(strrep(wmsg2, ',', ';'), newline, ' '));
    end
    % the moments, rows and columns in the order of the variable list
    try
        var_list = evalin('base', 'var_list_');
    catch
        var_list = {};
    end
    if isempty(var_list)
        var_list = M_.endo_names(1:M_.orig_endo_nbr);
    end
    nvar = numel(var_list);
    for i = 1:nvar
        fprintf(f, '%s,var_list,%d,,%s\n', name, i, var_list{i});
    end
    for i = 1:nvar
        fprintf(f, '%s,mean,%s,,%.17g\n', name, var_list{i}, oo_.mean(i));
        for j = 1:nvar
            fprintf(f, '%s,var,%s,%s,%.17g\n', name, var_list{i}, var_list{j}, oo_.var(i, j));
        end
    end
    if isfield(oo_, 'contemporaneous_correlation')
        for i = 1:nvar
            for j = 1:nvar
                fprintf(f, '%s,corr,%s,%s,%.17g\n', name, var_list{i}, var_list{j}, oo_.contemporaneous_correlation(i, j));
            end
        end
    end
    if isfield(oo_, 'autocorr')
        for k = 1:numel(oo_.autocorr)
            for i = 1:nvar
                for j = 1:nvar
                    fprintf(f, '%s,autocorr,%s,%s:%d,%.17g\n', name, var_list{i}, var_list{j}, k, oo_.autocorr{k}(i, j));
                end
            end
        end
    end
    if isfield(oo_, 'variance_decomposition')
        vd = oo_.variance_decomposition;
        fprintf(f, '%s,vd_rows,,,%d\n', name, size(vd, 1));
        for i = 1:size(vd, 1)
            for s = 1:size(vd, 2)
                fprintf(f, '%s,vd,%d,%s,%.17g\n', name, i, M_.exo_names{s}, vd(i, s));
            end
        end
    end
    if isfield(oo_, 'conditional_variance_decomposition')
        C = oo_.conditional_variance_decomposition;   % variables x steps x shocks
        steps = options_.conditional_variance_decomposition;
        for i = 1:nvar
            for h = 1:numel(steps)
                for s = 1:M_.exo_nbr
                    fprintf(f, '%s,cvd,%s,%s:%d,%.17g\n', name, var_list{i}, M_.exo_names{s}, steps(h), C(i, h, s));
                end
            end
        end
    end
    if strcmp(name, 'ur_mcc')
        % the lyapunov options of estimation don't reach th_autocovariances.m (it calls lyapunov_symm
        % with method [], i.e. 0): the same moments with options_.lyapunov_fp = true
        ivar = zeros(nvar, 1);
        for i = 1:nvar
            ivar(i) = find(strcmp(var_list{i}, M_.endo_names));
        end
        opt = options_;
        opt.qz_criterium = qz_criterium;
        opt.lyapunov_fp = true;
        gfp = th_autocovariances(oo_.dr, ivar, M_, opt, 1);
        d = abs(gfp{1} - oo_.var);
        d(isnan(gfp{1}) & isnan(oo_.var)) = 0;
        fprintf(f, '%s,lyapunov_fp_gap,,,%.17g\n', name, max(d(:)));
    end
    fprintf('POINT %s: solved, %d unit roots in lyapunov_symm, NaN entries of oo_.var: %d\n', name, size(u, 2), sum(isnan(oo_.var(:))));
end
fclose(f);
disp('make_fixtures done');
