function gsa_mapping_store(when, name, M_, fresh)
% around each sensitivity command (make_fixtures.m): 'start' empties the records and, for a new sample, the folder of the results; 'end' keeps what Dynare saved. No expected value is typed in.
global GSA_OUT %#ok<GVMIS>
folder = fullfile(M_.dname, 'gsa');
if strcmp(when, 'start')
    if fresh && isfolder(folder), rmdir(folder, 's'); end
    GSA_OUT.inputs = cell(0, 2); GSA_OUT.filters = cell(0, 8); GSA_OUT.extreme = {}; GSA_OUT.fit = {};
    fprintf('\n##### %s\n', name);
    return
end
fprintf('\n##### end\n');
R = struct('name', name, 'inputs', {GSA_OUT.inputs}, 'filters', {GSA_OUT.filters}, 'extreme', {GSA_OUT.extreme}, 'fit', {GSA_OUT.fit}, 'S', [], 'C', []);
f = dir(fullfile(folder, [M_.fname '_prior.mat'])); if isempty(f), f = dir(fullfile(folder, [M_.fname '_mc.mat'])); end
R.S = load(fullfile(folder, f(1).name));
f = dir(fullfile(folder, [M_.fname '_*_restrictions.mat']));
if ~isempty(f), R.C = load(fullfile(folder, f(1).name)); end
GSA_OUT.results{end+1} = R;
end
