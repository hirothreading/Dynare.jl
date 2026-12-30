function gsa_store(when, name, M_)
% around each sensitivity command (make_fixtures.m): 'start' empties the records and the folder of the results, 'end' keeps what Dynare saved. No expected value is typed in.
global GSA_OUT %#ok<GVMIS>
folder = fullfile(M_.dname, 'gsa');
if strcmp(when, 'start')
    if isfolder(folder), rmdir(folder, 's'); end
    GSA_OUT.inputs = cell(0, 2); GSA_OUT.filters = cell(0, 6);
    fprintf('\n##### %s\n', name);
    return
end
fprintf('\n##### end\n');
f = dir(fullfile(folder, [M_.fname '_*.mat']));
S = load(fullfile(folder, f(1).name));
P = load(fullfile(folder, 'prior_ok.mat'));
R = struct('name', name, 'inputs', {GSA_OUT.inputs}, 'filters', {GSA_OUT.filters}, 'S', S, 'x0', P.xparam1, 'file', f(1).name);
GSA_OUT.results{end+1} = R;
end
