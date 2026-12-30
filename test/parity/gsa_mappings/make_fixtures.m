% MATLAB Dynare 7.2 reference fixtures for the mappings of the command sensitivity: restrictions on IRFs and moments, reduced form, fit (README.md). Run through run_matlab.sh, in a
% temporary folder. For each model, set of macro variables and blocks of cases.txt a .mod file is written with the commands of its cases and run by dynare(), with the stock files of Dynare 7.2;
% copies of some of them, with exact text replacements, record MATLAB's random numbers and what Dynare doesn't save, and have three named corrections (README.md). The scatter plots are not
% drawn. No expected value is typed in.
% Output (OUT_DIR), ragged rows without header:
%   inputs.csv    case,permutation,v,...
%   fixtures.csv  case,field,rows,columns,v,...  column by column; of the fields with a row for each draw the first ROWS only, with their sums over all the draws in <field>.sum
%   reports.txt   what each command prints, after a line '##### <case>'
%   timings.txt   not a fixture: the time of each command
% ONLY: some models or cases. NOGRAPH=1 (make_noise.m): without the figures, which MATLAB needs for some of the results.
stock = use_stock_dynare72();
global GSA_OUT %#ok<GVMIS>
outdir = getenv('OUT_DIR'); only = strsplit(getenv('ONLY'), ',');
ROWS = 40;
figures = 'nodisplay, graph_format=(none)'; if strcmp(getenv('NOGRAPH'), '1'), figures = 'nograph'; end
set(0, 'DefaultFigureVisible', 'off');
lines = strsplit(strtrim(fileread('cases.txt')), newline);
C = cell(0, 5);
for k = 1:numel(lines)
    if startsWith(lines{k}, '#'), continue, end
    c = strtrim(strsplit(lines{k}, '|', 'CollapseDelimiters', false));
    if isempty(only{1}) || any(strcmp(c{2}, only)) || any(strcmp(c{1}, only)), C(end+1, :) = c; end %#ok<SAGROW>
end
use_replaced_dynare72('+gsa/stability_mapping.m', {
    ['if opt_gsa.morris~=1' newline '                lpmat0(:,j) = randperm(Nsam)'], ['if opt_gsa.morris~=1' newline '                lpmat0(:,j) = gsa_mapping_record(''permutation'', randperm(Nsam))'];
    ['if opt_gsa.morris ~= 1' newline '                    lpmat0(:,j) = randperm(Nsam)'], ['if opt_gsa.morris ~= 1' newline '                    lpmat0(:,j) = gsa_mapping_record(''permutation'', randperm(Nsam))']});
use_replaced_dynare72('+gsa/monte_carlo_filtering_analysis.m', {
    'indmcf=find(proba<pvalue_ks);', 'indcorr1 = []; indcorr2 = []; indmcf=find(proba<pvalue_ks);';
    'if ~isempty(indmcf) && ~options_.nograph', ['gsa_mapping_record(''filter'', amcf_name, proba, dproba, indmcf, indcorr1, indcorr2, ibeha, inobeha);' newline 'if ~isempty(indmcf) && ~options_.nograph']});
% (a named correction: without options_.TeX the TeX names are empty and the stock file stops at the first of them)
use_replaced_dynare72('+gsa/reduced_form_mapping.m', {
    'anamendo_tex = options_gsa_.namendo_tex;', 'anamendo_tex = options_gsa_.namendo;';
    'anamlagendo_tex = options_gsa_.namlagendo_tex;', 'anamlagendo_tex = options_gsa_.namlagendo;';
    'anamexo_tex = options_gsa_.namexo_tex;', 'anamexo_tex = options_gsa_.namexo;';
    'nbr_par = length(indmcf);', 'nbr_par = length(indmcf); gsa_mapping_record(''extreme'', options_mcf.amcf_name, proba, indmcf);'});
% the other two: the forecasts at the mode file are transposed, not reshaped; lik_only doesn't ask for the scatter plot of the R2, which don't exist
smoother = '[~,~,~,ahat,~,~,aK] = DsgeSmoother(xparam1,gend,Y,data_index,missing_value,M_,oo_.dr,oo_.steady_state,oo_.exo_steady_state,oo_.exo_det_steady_state,options_,bayestopt_,estim_params_);';
forecast = [newline '            y0 = reshape( squeeze(aK(1,jxj,1:gend)),[gend length(jxj)]);'];
use_replaced_dynare72('+gsa/monte_carlo_filtering.m', {
    [smoother forecast], [smoother newline '            y0 = transpose(reshape(aK(1,jxj,1:gend),[length(jxj) gend]));'];
    'gsa.scatter_analysis(r2_MC, x,options_scatter, options_);', 'if ~options_.opt_gsa.lik_only, gsa.scatter_analysis(r2_MC, x,options_scatter, options_); end';
    'title_string=''RMSE over the MC sample:'';', 'gsa_mapping_record(''fit'', ixx, PP, PPV); title_string=''RMSE over the MC sample:'';'});
for f = {'scatter_mcf', 'scatter_plots'}
    fid = fopen(fullfile('+gsa', [f{1} '.m']), 'w'); fprintf(fid, 'function %s(varargin)\nend\n', f{1}); fclose(fid);
end
clear functions %#ok<CLFUNC>
rehash path
fi = fopen(fullfile(outdir, 'inputs.csv'), 'w'); fx = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fr = fopen(fullfile(outdir, 'reports.txt'), 'w'); ft = fopen(fullfile(outdir, 'timings.txt'), 'w');
header = sprintf('# MATLAB %s, %s, Dynare %s, %s', version, computer, dynare_version(), stock);
fprintf(fi, '%s\n', header); fprintf(fx, '%s\n', header); fprintf(ft, '%s\n', header);
keys = strcat(C(:, 2), '|', C(:, 3), '|', C(:, 4));
runs = unique(keys, 'stable');
for r = 1:numel(runs)
    mine = find(strcmp(keys, runs{r}))';
    text = '';
    for d = strsplit(C{mine(1), 3}, ' ')
        if ~isempty(d{1}), text = [text '@#define ' strrep(d{1}, '=', ' = ') newline]; end %#ok<AGROW>
    end
    text = [text fileread([C{mine(1), 2} '.mod']) newline]; %#ok<AGROW>
    if ~isempty(C{mine(1), 4}), text = [text fileread(C{mine(1), 4}) newline]; end %#ok<AGROW>
    for k = mine
        fresh = ~contains(C{k, 5}, 'load_stab') && ~contains(C{k, 5}, 'stab=0');
        text = sprintf('%sverbatim;\ngsa_mapping_store(''start'', ''%s'', M_, %d); gsa_clock = tic;\nend;\nsensitivity(%s, %s);\nverbatim;\nfprintf(''##### time %%.4f\\n'', toc(gsa_clock)); gsa_mapping_store(''end'', ''%s'', M_, 0); close all\nend;\n', ...
                       text, C{k, 1}, fresh, figures, C{k, 5}, C{k, 1});
    end
    GSA_OUT = struct('results', {{}}, 'inputs', {{}}, 'filters', {{}}, 'extreme', {{}}, 'fit', {{}});
    mod = sprintf('map_%s_%d', C{mine(1), 2}, r);
    fid = fopen([mod '.mod'], 'w'); fwrite(fid, text); fclose(fid);
    disp(['running ' runs{r}]);
    clear evaluate_likelihood   % keeps the data of the first model of a MATLAB session (persistent variables)
    try
        out = evalc(['dynare ' mod ' noclearall nolog']);
    catch ME
        disp(getReport(ME)); error('make_fixtures: %s failed', mod);
    end
    if numel(GSA_OUT.results) ~= numel(mine), disp(out); error('make_fixtures: %s: not all the commands ran', mod); end
    for k = 1:numel(mine)
        R = GSA_OUT.results{k}; S = R.S; name = R.name;
        part = extractBetween(out, ['##### ' name newline], [newline '##### end']);
        t = regexp(part{1}, '##### time ([\d.]+)', 'tokens', 'once');
        fprintf(ft, '%s: %d draws, %s s\n', name, size(S.lpmat, 1), t{1});
        report = regexprep(part{1}, '##### time [\d.]+', '');
        starts = [strfind(report, 'Sensitivity Analysis: Stability mapping:'), regexp(report, '\n\[\w+ vs '), strfind(report, 'Starting sensitivity analysis')];
        fprintf(fr, '##### %s\n%s\n', name, strtrim(report(min(starts):end)));
        for i = 1:size(R.inputs, 1), fprintf(fi, '%s,permutation', name); fprintf(fi, ',%d', R.inputs{i, 2}); fprintf(fi, '\n'); end
        F = {'istable', S.istable; 'irestriction', S.irestriction; 'iunstable', S.iunstable; 'ixun', S.ixun; 'infox', S.infox};
        L = cell(0, 2);
        if isfield(S, 'T') && ~isempty(S.T), F = [F; {'T.size', size(S.T); 'T.first', S.T(:, :, 1); 'T.sum', sum(S.T, 3)}]; end %#ok<AGROW>
        if contains(C{mine(k), 5}, 'rmse=1')
            for q = {'x', 'logpo2', 'likelihood', 'rmse_MC', 'r2_MC'}, if isfield(S, q{1}), L(end+1, :) = {q{1}, S.(q{1})}; end, end %#ok<AGROW>
            for q = {'rmse_mode', 'r2_mode'}, if isfield(S, q{1}), F(end+1, :) = {q{1}, S.(q{1})}; end, end %#ok<AGROW>
            if ~isempty(R.fit), F = [F; {'ixx', R.fit{1}; 'PP', R.fit{2}; 'PPV', R.fit{3}(:)}]; end %#ok<AGROW>
        end
        if ~isempty(R.C)
            for i = 1:numel(R.C.mat_irf), L(end+1, :) = {sprintf('mat_irf%d', i), R.C.mat_irf{i}(R.C.irestrictions, :)}; end %#ok<AGROW>
            for i = 1:numel(R.C.mat_moment), L(end+1, :) = {sprintf('mat_moment%d', i), R.C.mat_moment{i}(R.C.irestrictions, :)}; end %#ok<AGROW>
            for q = {'indx_irf', 'indx_moment'}
                if ~isempty(R.C.(q{1})), F(end+1, :) = {q{1}, double(R.C.(q{1})(R.C.irestrictions, :) ~= 0)}; else, F(end+1, :) = {q{1}, zeros(numel(R.C.irestrictions), 0)}; end %#ok<AGROW>
            end
        end
        for i = 1:size(L, 1), F = [F; {L{i, 1}, L{i, 2}(1:min(ROWS, end), :); [L{i, 1} '.sum'], sum(L{i, 2}, 1)}]; end %#ok<AGROW>
        for i = 1:size(R.filters, 1)
            f = R.filters(i, :);
            F = [F; {[f{1} '@pvalue'], f{2}; [f{1} '@statistic'], f{3}; [f{1} '@selected'], f{4}; [f{1} '@pairs1'], f{5}; [f{1} '@pairs2'], f{6}; [f{1} '@behaviour'], f{7}; [f{1} '@nonbehaviour'], f{8}}]; %#ok<AGROW>
        end
        for i = 1:size(R.extreme, 1), F = [F; {[R.extreme{i, 1} '@extreme_pvalue'], R.extreme{i, 2}; [R.extreme{i, 1} '@extreme'], R.extreme{i, 3}}]; end %#ok<AGROW>
        for i = 1:size(F, 1)
            fprintf(fx, '%s,%s,%d,%d', name, F{i, 1}, size(F{i, 2}, 1), size(F{i, 2}, 2)); fprintf(fx, ',%.17g', F{i, 2}); fprintf(fx, '\n');
        end
    end
end
fclose('all');
disp('make_fixtures: done')
