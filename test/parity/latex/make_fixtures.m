% MATLAB Dynare 7.2 reference files for the LaTeX output commands (README.md). Run through run_matlab.sh, in a temporary
% folder, on the stock Dynare 7.2 files. Each .mod file of this folder is run with dynare(); the .tex files of its latex
% folder and its TeX binder are copied, unchanged, to OUT_DIR/fixtures/<case>/. Nothing is typed in.
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
only = strsplit(getenv('ONLY'), ',');
cases = {'sw_latex', 'NKM_latex', 'nonames_latex', 'names_latex', 'priors_latex', 'trunc_latex'};
if ~isempty(only{1})
    cases = intersect(cases, only, 'stable');
end
here = pwd;
for c = 1:numel(cases)
    name = cases{c};
    fprintf('==== %s ====\n', name);
    cd(here);
    evalin('base', sprintf('dynare %s noclearall nograph', name));
    cd(here);
    target = fullfile(outdir, 'fixtures', name);
    if isfolder(target)
        delete(fullfile(target, '*.tex'));
    else
        mkdir(target);
    end
    files = dir(fullfile(name, 'latex', '*.tex'));
    for k = 1:numel(files)
        copyfile(fullfile(name, 'latex', files(k).name), fullfile(target, files(k).name), 'f');
    end
    binder = [name '_TeX_binder.tex'];
    if isfile(binder)
        copyfile(binder, fullfile(target, binder), 'f');
    end
end
info = fopen(fullfile(outdir, 'fixtures', 'INFO.txt'), 'w');
fprintf(info, 'Written by make_fixtures.m: Dynare %s, MATLAB %s, %s, %s\n', dynare_version, version, computer, stock);
fclose(info);
fprintf('done\n');
