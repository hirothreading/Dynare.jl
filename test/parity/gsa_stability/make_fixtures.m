% MATLAB Dynare 7.2 reference fixtures for the samples and the stability mapping of the command sensitivity (README.md). Run through run_matlab.sh, in a temporary folder.
% For each model and set of macro variables of cases.txt a .mod file is written with the commands of its cases and run by dynare(), with the stock files of Dynare 7.2, two of
% which are copied with exact text replacements that record MATLAB's random numbers and results that Dynare doesn't save. No expected value is typed in.
% Output (OUT_DIR), ragged rows without header:
%   inputs.csv    case,permutation,v,... or case,normals,rows,columns,v,... (times 1e6): MATLAB's random numbers, in their order
%   fixtures.csv  case,field,rows,columns,v,...  column by column. Long samples: lpmat, lpmat0, egg and yys of the first ROWS draws only (all the draws count in the other fields)
%   reports.txt   what each command prints from the title of the report on, after a line '##### <case>'
%   timings.txt   not a fixture: the time of each command
stock = use_stock_dynare72();
global GSA_OUT %#ok<GVMIS>
outdir = getenv('OUT_DIR'); only = strsplit(getenv('ONLY'), ',');
ROWS = 60;
lines = strsplit(strtrim(fileread('cases.txt')), newline);
C = cell(0, 4);
for k = 1:numel(lines)
    if startsWith(lines{k}, '#'), continue, end
    c = strtrim(strsplit(lines{k}, '|', 'CollapseDelimiters', false));
    if isempty(only{1}) || any(strcmp(c{2}, only)), C(end+1, :) = c; end %#ok<SAGROW>
end
use_replaced_dynare72('+gsa/stability_mapping.m', {
    'lpmat(:,j)=lpmat(randperm(Nsam),j);', 'lpmat(:,j)=lpmat(gsa_record(''permutation'', randperm(Nsam)),j);';
    ['[lpmat] = NaN(Nsam,np);' newline '            for j=1:np' newline '                lpmat(:,j) = randperm(Nsam)'], ...
    ['[lpmat] = NaN(Nsam,np);' newline '            for j=1:np' newline '                lpmat(:,j) = gsa_record(''permutation'', randperm(Nsam))'];
    ['if opt_gsa.morris~=1' newline '                lpmat0(:,j) = randperm(Nsam)'], ['if opt_gsa.morris~=1' newline '                lpmat0(:,j) = gsa_record(''permutation'', randperm(Nsam))'];
    ['if opt_gsa.morris ~= 1' newline '                    lpmat0(:,j) = randperm(Nsam)'], ['if opt_gsa.morris ~= 1' newline '                    lpmat0(:,j) = gsa_record(''permutation'', randperm(Nsam))'];
    'lp=randn(Nsam*2,nshock+np)*d', 'lp=gsa_record(''normals'', randn(Nsam*2,nshock+np))*d'});
use_replaced_dynare72('+gsa/monte_carlo_filtering_analysis.m', {
    'indmcf=find(proba<pvalue_ks);', 'indcorr1 = []; indcorr2 = []; indmcf=find(proba<pvalue_ks);';
    'if ~isempty(indmcf) && ~options_.nograph', ['gsa_record(''filter'', amcf_name, proba, dproba, indmcf, indcorr1, indcorr2);' newline 'if ~isempty(indmcf) && ~options_.nograph']});
fi = fopen(fullfile(outdir, 'inputs.csv'), 'w'); fx = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fr = fopen(fullfile(outdir, 'reports.txt'), 'w'); ft = fopen(fullfile(outdir, 'timings.txt'), 'w');
header = sprintf('# MATLAB %s, %s, Dynare %s, %s', version, computer, dynare_version(), stock);
fprintf(fi, '%s\n', header); fprintf(fx, '%s\n', header); fprintf(ft, '%s\n', header);
runs = unique(strcat(C(:, 2), '|', C(:, 3)), 'stable');
for r = 1:numel(runs)
    mine = find(strcmp(strcat(C(:, 2), '|', C(:, 3)), runs{r}))';
    text = '';
    for d = strsplit(C{mine(1), 3}, ' ')
        if ~isempty(d{1}), text = [text '@#define ' strrep(d{1}, '=', ' = ') newline]; end %#ok<AGROW>
    end
    text = [text fileread([C{mine(1), 2} '.mod']) newline]; %#ok<AGROW>
    for k = mine
        options = strjoin([{'nograph'}, C(k, 4*ones(1, ~isempty(C{k, 4})))], ', ');
        text = sprintf('%sverbatim;\ngsa_store(''start'', ''%s'', M_); gsa_clock = tic;\nend;\nsensitivity(%s);\nverbatim;\nfprintf(''##### time %%.4f\\n'', toc(gsa_clock)); gsa_store(''end'', ''%s'', M_);\nend;\n', ...
                       text, C{k, 1}, options, C{k, 1});
    end
    GSA_OUT = struct('results', {{}}, 'inputs', {{}}, 'filters', {{}});
    mod = sprintf('run_%s_%d', C{mine(1), 2}, r);
    fid = fopen([mod '.mod'], 'w'); fwrite(fid, text); fclose(fid);
    out = evalc(['dynare ' mod ' noclearall nolog']);
    if numel(GSA_OUT.results) ~= numel(mine), disp(out); error('make_fixtures: %s: not all the commands ran', mod); end
    for k = 1:numel(mine)
        R = GSA_OUT.results{k}; S = R.S; name = R.name;
        part = extractBetween(out, ['##### ' name newline], [newline '##### end']);
        t = regexp(part{1}, '##### time ([\d.]+)', 'tokens', 'once');
        fprintf(ft, '%s: %d draws, %s s\n', name, size(S.lpmat, 1), t{1});
        report = regexprep(part{1}, '##### time [\d.]+', '');
        fprintf(fr, '##### %s\n%s\n', name, strtrim(report(strfind(report, 'Sensitivity Analysis: Stability mapping:'):end)));
        for i = 1:size(R.inputs, 1)
            if strcmp(R.inputs{i, 1}, 'normals'), fprintf(fi, '%s,normals,%d,%d', name, size(R.inputs{i, 2})); else, fprintf(fi, '%s,permutation', name); end
            fprintf(fi, ',%d', R.inputs{i, 2}); fprintf(fi, '\n');
        end
        n = min(ROWS, size(S.lpmat, 1));
        F = {'lpmat0', S.lpmat0(1:n, :); 'lpmat', S.lpmat(1:n, :); 'sample_mean', mean([S.lpmat0 S.lpmat], 1); 'sample_square', mean([S.lpmat0 S.lpmat].^2, 1);
             'istable', S.istable; 'irestriction', S.irestriction; 'iunstable', S.iunstable; 'ixun', S.ixun; 'iindeterm', S.iindeterm; 'iwrong', S.iwrong; 'infox', S.infox;
             'egg_abs', abs(S.egg(:, 1:n)); 'egg_real', real(S.egg(:, 1:n)); 'yys', S.yys(:, 1:n); 'x0', R.x0};
        for i = 1:size(R.filters, 1)
            f = R.filters(i, :);
            F = [F; {[f{1} '.pvalue'], f{2}; [f{1} '.statistic'], f{3}; [f{1} '.selected'], f{4}; [f{1} '.pairs1'], f{5}; [f{1} '.pairs2'], f{6}}]; %#ok<AGROW>
        end
        for i = 1:size(F, 1)
            fprintf(fx, '%s,%s,%d,%d', name, F{i, 1}, size(F{i, 2}, 1), size(F{i, 2}, 2)); fprintf(fx, ',%.17g', F{i, 2}); fprintf(fx, '\n');
        end
    end
end
fclose('all');
disp('make_fixtures: done')
