% What MATLAB Dynare 7.2 does with the commands of behaviour_cases.txt: its error message, or the folders and fields that it leaves
% (matlab_behaviour.txt; see README.md). Run it through run_matlab.sh.
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
fid = fopen(fullfile(outdir, 'matlab_behaviour.txt'), 'w');
fx('header', fid, 'What MATLAB does with the commands of behaviour_cases.txt.', 'make_behaviour.m', stock);
% the mode file sw_few_mode.mat, as the case sw_mode of cases.txt makes it
fm = fopen('sw_mode.mod', 'w');
fprintf(fm, '@#include "sw_few.inc"\nestimation(datafile=''usmodel_data.csv'', first_obs=71, nobs=60, mode_compute=4, mh_replic=0, plot_priors=0, nograph);\n');
fclose(fm);
dynare('sw_mode', 'noclearall', 'nointeractive')
copyfile(fullfile('sw_mode', 'Output', 'sw_mode_mode.mat'), 'sw_few_mode.mat');
lines = splitlines(fileread('behaviour_cases.txt'));
for k = 1:numel(lines)
    l = strtrim(lines{k});
    if isempty(l) || l(1) == '#', continue, end
    c = strtrim(strsplit(l, '|'));
    fx('clear');
    f = fopen([c{1} '.mod'], 'w');
    define = ''; if ~strcmp(c{3}, '-'), define = sprintf('@#define %s = 1\n', c{3}); end
    fprintf(f, '%s@#include "%s.inc"\nverbatim;\noptions_.parallel_info.use_pct.estimation.sampler = false;\nend;\n%s\n', define, c{2}, c{4});
    fclose(f);
    fprintf(fid, '%s\n', c{1});
    before = folders();
    try
        dynare(c{1}, 'noclearall', 'nointeractive')
        fprintf(fid, '  runs\n');
    catch e
        fprintf(fid, '  error: %s\n', strrep(regexprep(e.message, '<[^>]*>', ''), newline, ' '));
        if ~isempty(e.stack), fprintf(fid, '  in %s, line %d\n', e.stack(1).name, e.stack(1).line); end
    end
    global oo_ %#ok<TLEV,GVMIS>
    if ~isempty(oo_), fprintf(fid, '  oo_: %s\n', strjoin(sort(fieldnames(oo_))', ', ')); end
    fprintf(fid, '  new folders: %s\n', strjoin(setdiff(folders(), before), ', '));
end
fclose(fid);
fprintf('make_behaviour: done\n');

function f = folders()
d = dir; d = d([d.isdir]); f = {d.name}; f = f(~startsWith(f, '.') & ~startsWith(f, '+'));
end
