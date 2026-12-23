% MATLAB Dynare 7.2 reference fixtures for the stability radius of the first-order solver (README.md):
% which eigenvalues dyn_first_order_solver.m (mjdgges) counts as stable around options_.qz_criterium.
% For each model: whether stoch_simul solves it or which error it raises, oo_.dr.eigval, and oo_.dr.ghx
% and ghu (rows in declaration order). No OccBin, no MCMC: the stock-7.2 switch
% (../_common/use_stock_dynare72.m) is not needed. Run it through run_matlab.sh. Uses MATLAB Dynare 7.2
% routines only; no expected value is typed in.
%
% Output (OUT_DIR): fixtures.csv (run,quantity,name,name2,value; %.17g; the error message of a run
% that stops is in the row 'error', as text after the last comma, commas replaced by semicolons).
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ options_ oo_
f = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fprintf(f, '# Stability radius of the first-order solver (test/parity/qz_criterium/README.md): written by make_fixtures.m\n');
fprintf(f, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(f, 'run,quantity,name,name2,value\n');
runs = {'qz_low', 'qz_in', 'qz_out', 'qz_opt_in', 'qz_opt_out'};
for ir = 1:numel(runs)
    name = runs{ir};
    evalin('base', 'clear global M_ oo_ options_');
    global M_ options_ oo_ %#ok<REDEFGL>
    msg = '';
    try
        dynare(name, 'noclearall', 'nograph');
    catch err
        msg = err.message;
    end
    fprintf(f, '%s,rho,,,%.17g\n', name, M_.params(1));
    fprintf(f, '%s,qz_criterium,,,%.17g\n', name, options_.qz_criterium);
    fprintf(f, '%s,solved,,,%d\n', name, isempty(msg));
    if ~isempty(msg)
        fprintf(f, '%s,error,,,%s\n', name, strrep(strrep(msg, ',', ';'), newline, ' '));
        fprintf('POINT %s: error: %s\n', name, strrep(msg, newline, ' '));
        continue
    end
    ev = oo_.dr.eigval;
    for i = 1:numel(ev)
        fprintf(f, '%s,eigval_re,%d,,%.17g\n', name, i, real(ev(i)));
        fprintf(f, '%s,eigval_im,%d,,%.17g\n', name, i, imag(ev(i)));
    end
    state = M_.endo_names(oo_.dr.order_var(M_.nstatic + (1:M_.nspred)));
    for i = 1:M_.endo_nbr
        k = oo_.dr.inv_order_var(i);
        for j = 1:numel(state)
            fprintf(f, '%s,ghx,%s,%s,%.17g\n', name, M_.endo_names{i}, state{j}, oo_.dr.ghx(k, j));
        end
        for j = 1:M_.exo_nbr
            fprintf(f, '%s,ghu,%s,%s,%.17g\n', name, M_.endo_names{i}, M_.exo_names{j}, oo_.dr.ghu(k, j));
        end
    end
    fprintf('POINT %s: solved, |eigval| - 1 = %s\n', name, mat2str(abs(ev(:)') - 1, 6));
end
fclose(f);
disp('make_fixtures done');
