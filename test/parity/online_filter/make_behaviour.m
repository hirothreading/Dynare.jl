% What MATLAB Dynare 7.2 does with the commands of behaviour_cases.txt: its error message and where it stops, or that it runs and the fields that it leaves
% (matlab_behaviour.txt; see README.md). Dynare's own files, without the recorder. Run it through run_matlab.sh.
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
fid = fopen(fullfile(outdir, 'matlab_behaviour.txt'), 'w');
fx('header', fid, 'What MATLAB does with the commands of behaviour_cases.txt.', 'make_behaviour.m', stock);
cases = online_lib('cases', 'behaviour_cases.txt');
for k = 1:size(cases, 1)
    name = cases{k, 1};
    fx('clear');
    online_lib('write', cases{k, :});
    fprintf(fid, '%s\n', name);
    lastwarn('');
    try
        text = evalc('dynare(name, ''noclearall'', ''nointeractive'')');
        fprintf(fid, '  runs\n');
        global oo_ options_ %#ok<TLEV,GVMIS>
        fprintf(fid, '  oo_: %s\n', strjoin(sort(fieldnames(oo_))', ', '));
        fprintf(fid, '  options_: mode_compute %d, mh_replic %d, cova_compute %d\n', options_.mode_compute, options_.mh_replic, options_.cova_compute);
    catch e
        fprintf(fid, '  error: %s\n', strrep(regexprep(e.message, '<[^>]*>', ''), newline, ' '));
        if ~isempty(e.stack), fprintf(fid, '  in %s, line %d\n', e.stack(1).name, e.stack(1).line); end
    end
    w = strrep(lastwarn, newline, ' ');
    if ~isempty(w) && ~startsWith(w, 'Some of the parameters have no value'), fprintf(fid, '  last warning: %s\n', w); end
    fprintf('CASE %s\n', name);
end
fclose(fid);
fprintf('make_behaviour: done\n');
