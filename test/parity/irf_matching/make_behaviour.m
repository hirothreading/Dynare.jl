% What MATLAB Dynare 7.2 does with inputs that Dynare.jl rejects or treats otherwise (README.md): writes matlab_behaviour.txt, the error message (or the
% result) of small variations of one linear model. Run it through run_matlab.sh make_behaviour. test_irf_matching.jl reads the messages.
stock_status = use_stock_dynare72();
fid = fopen(fullfile(getenv('OUT_DIR'), 'matlab_behaviour.txt'), 'w');
fx('header', fid, 'method_of_moments(mom_method = irf_matching): variations of one model, one line each: name | outcome', 'make_behaviour.m', stock_status);
estimated = 'estimated_params; rho, 0.8, 0, 0.99; stderr u, 1.5, 0, 10; end;';
irfs = 'matched_irfs; var c; varexo e; periods 1:3; values 0.4; var y; varexo e; periods 1:3; values 0.9; var c; varexo u; periods 1; values 1.4; end;';
command = 'method_of_moments(mom_method = irf_matching, mode_compute = 0, cova_compute = 0, nograph);';
option = @(s) strrep(command, 'nograph', ['nograph, ' s]);
cases = {
    'reference', estimated, irfs, command
    'order3', estimated, irfs, option('order = 3, pruning')
    'k_order_solver', estimated, irfs, option('k_order_solver')
    'order2_k_order_solver', estimated, irfs, option('order = 2, k_order_solver')
    'lsqnonlin', estimated, irfs, strrep(command, 'mode_compute = 0', 'mode_compute = 13')
    'hp_filter', estimated, irfs, option('hp_filter = 1600')
    'burnin', estimated, irfs, option('burnin = 10')
    'penalized_estimator', estimated, irfs, option('penalized_estimator')
    'no_matched_irfs', estimated, '', command
    'not_observed', estimated, strrep(irfs, 'var c; varexo u', 'var x; varexo u'), command
    'mixed_priors', strrep(estimated, 'stderr u, 1.5, 0, 10;', 'stderr u, 1.5, 0, 10, gamma_pdf, 1.5, 0.5;'), irfs, command
    'not_initialized', strrep(estimated, 'rho, 0.8, 0, 0.99;', 'rho, , 0, 0.99;'), irfs, command
    'outside_bounds', strrep(estimated, 'rho, 0.8, 0, 0.99;', 'rho, 0.995, 0, 0.99;'), irfs, command
    'few_moments', estimated, 'matched_irfs; var c; varexo e; periods 1; values 0.4; end;', command
    'duplicate_periods', estimated, 'matched_irfs; var c; varexo e; periods 1:3 2; values 0.4 0.7; var y; varexo e; periods 1:3; values 0.9; end;', command
    'duplicate_entries', estimated, [irfs ' matched_irfs; var c; varexo e; periods 2; values 0.7; end;'], command
    'values_length', estimated, strrep(irfs, 'periods 1:3; values 0.4', 'periods 1:3; values (xx)'), command
    'weights_length', estimated, strrep(irfs, 'periods 1:3; values 0.4', 'periods 1:3; values 0.4; weights (xx)'), command
    'negative_weight', estimated, strrep(irfs, 'values 0.4', 'values 0.4; weights -2'), command
    'zero_weight', estimated, strrep(irfs, 'values 0.4', 'values 0.4; weights 0'), command
    'weight_horizon', estimated, [irfs ' matched_irfs_weights; c(1), e, y(4), e, 0.1; end;'], command
    'weight_not_observed', estimated, [irfs ' matched_irfs_weights; c(1), e, x(1), e, 0.1; end;'], command
    'weight_not_matched', estimated, [irfs ' matched_irfs_weights; c(1), e, c(3), u, 0.1; end;'], command
    'bad_start', strrep(estimated, 'rho, 0.8, 0, 0.99;', 'rho, 1.2, 0, 2;'), irfs, command
    };
for k = 1:size(cases, 1)
    name = ['b_' cases{k, 1}];
    f = fopen([name '.mod'], 'w');
    fprintf(f, 'var y c x; varexo e u; parameters rho a;\nrho = 0.9; a = 0.5;\nmodel; y = rho*y(-1)+e; c = a*y+0.3*c(-1)+u; x = 0.2*y+0*c^2; end;\n');
    fprintf(f, 'initval; y = 0; c = 0; x = 0; end;\nshocks; var e = 1; var u; stderr 2; end;\nvarobs y c;\nxx = [0.3, 0.2];\n%s\n%s\n%s\n', cases{k, 2:4});
    fclose(f);
    clear global M_ oo_ options_ estim_params_ bayestopt_
    try
        text = evalc('dynare(name, ''noclearall'', ''nograph'')');
        r = load(fullfile(name, 'method_of_moments', [name '_mom_results.mat']), 'oo_');
        outcome = sprintf('runs: data = %s; W diagonal = %s; Q = %.17g; labels = %s', mat2str(r.oo_.mom.data_moments', 17), mat2str(full(diag(r.oo_.mom.weighting_info.W))', 17), ...
                          r.oo_.mom.Q, labels(text));
    catch e
        outcome = ['error: ' strtrim(regexprep(e.message, '\s+', ' '))];
    end
    fprintf(fid, '%s | %s\n', cases{k, 1}, outcome);
end
fclose(fid);
fprintf('make_behaviour: done\n');

function s = labels(text)
% the first column of the comparison table, and the data beside it
t = regexp(text, '(\w+ \w+ \(\d+\))\s+(-?[\d.]+)', 'tokens');
s = strjoin(cellfun(@(x) [x{1} ' ' x{2}], t, 'UniformOutput', false), '; ');
end
