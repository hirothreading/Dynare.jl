% What MATLAB Dynare 7.2 does with the commands of behaviour_cases.txt: its error message and where it stops, or that it runs, the fields of oo_ that it leaves, the graphs of the
% posterior IRFs and its messages on the posterior analyses (matlab_behaviour.txt; see README.md). Run it through run_matlab.sh.
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
fid = fopen(fullfile(outdir, 'matlab_behaviour.txt'), 'w');
fx('header', fid, 'What MATLAB does with the commands of behaviour_cases.txt.', 'make_behaviour.m', stock);
cases = po_lib('cases', 'behaviour_cases.txt');
global oo_ PO_TEXT %#ok<GVMIS>
for k = 1:size(cases, 1)
    [name, model, define, opt] = cases{k, :};
    fx('clear');
    % (the last value of an option given twice counts)
    mcmc = 'filter_algorithm=nlkf, mode_compute=0, cova_compute=0, mcmc_jumping_covariance=prior_variance, mh_nblocks=1, mh_jscale=0.05, nodiagnostic, nodisplay';
    if ~contains(opt, 'mh_replic'), mcmc = [mcmc ', mh_replic=30']; end %#ok<AGROW>
    po_lib('write', name, model, define, '-', '-', [mcmc ', ' opt], '-');
    fprintf(fid, '%s\n', name);
    try
        dynare(name, 'noclearall', 'nointeractive');
        diary('off');
        fprintf(fid, '  runs\n  oo_: %s\n', strjoin(sort(fieldnames(oo_))', ', '));
    catch e
        diary('off');
        fprintf(fid, '  error: %s\n', strrep(regexprep(e.message, '<[^>]*>', ''), newline, ' '));
        if ~isempty(e.stack), fprintf(fid, '  in %s, line %d\n', e.stack(1).name, e.stack(1).line); end
    end
    if isfield(oo_, 'PosteriorTheoreticalMoments') && isfield(oo_.PosteriorTheoreticalMoments, 'dsge')
        m = oo_.PosteriorTheoreticalMoments.dsge.covariance.Mean;
        for v = fieldnames(m)', fprintf(fid, '  mean of var(%s): %.17g\n', v{1}, m.(v{1}).(v{1})); end
    end
    lines = strtrim(splitlines(fileread([name '.log'])));   % Dynare's own diary
    lines = lines(startsWith(lines, {'Estimation::compute_moments_varendo: t', 'Estimation::compute_moments_varendo: (', 'Estimation::mcmc: sub_draws', 'PosteriorIRF', 'The value of option sub_draws'}));
    for l = unique(lines, 'stable')', fprintf(fid, '  message: %s\n', l{1}); end
    graphs = dir(fullfile(name, '**', '*Bayesian_IRF*'));
    if ~isempty(graphs), fprintf(fid, '  graphs: %s\n', strjoin(sort({graphs.name}), ', ')); end
    fprintf('CASE %s\n', name);
end
fclose(fid);
fprintf('make_behaviour: done\n');
