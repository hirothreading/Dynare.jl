function file = use_replaced_dynare72(relfile, replacements)
% Puts a copy of one file of the Dynare 7.2 install, changed by exact text replacements, into the
% current folder, and makes MATLAB call it: for fixture scripts that record a quantity Dynare
% doesn't store, or whose reference is Dynare 7.2 with a named correction of a bug. Hand-written; no
% expected value is typed in here. Never writes under the install.
%
%   file = use_replaced_dynare72('estimation/prior_posterior_statistics_core.m', {old, new; ...})
%
% relfile: relative to <install>/matlab; a package file ('+occbin/forecast.m') goes to ./+occbin/.
% Each old text must occur exactly once in the text it is applied to (the replacements are applied in
% order), otherwise an error. The stock text is used: the .orig-72 copy where the install carries a
% local patch. An empty list of replacements removes the copy. Call it after use_stock_dynare72, in
% the temporary folder of the run.
root = fileparts(which('dynare'));
here = pwd;
if strncmp(here, fileparts(root), numel(fileparts(root)))
    error('use_replaced_dynare72: the current folder is inside the Dynare install; run in a temporary folder');
end
[sub, name] = fileparts(relfile);
installed = fullfile(root, relfile);
source = installed;
if isfile([installed '.orig-72'])
    source = [installed '.orig-72'];
end
callname = name;
target_dir = here;
if sub(1) == '+'
    callname = [sub(2:end) '.' name];
    target_dir = fullfile(here, sub);
end
file = fullfile(target_dir, [name '.m']);
if isempty(replacements)
    if isfile(file), delete(file); end
else
    text = fileread(source);
    if contains(text, 'LOCAL PATCH')
        error('use_replaced_dynare72: %s carries a local patch and has no stock copy', relfile);
    end
    for k = 1:size(replacements, 1)
        n = numel(strfind(text, replacements{k, 1}));
        if n ~= 1
            error('use_replaced_dynare72: text %d occurs %d times in %s, not once: %s', k, n, relfile, replacements{k, 1});
        end
        text = strrep(text, replacements{k, 1}, replacements{k, 2});
    end
    if ~isfolder(target_dir), mkdir(target_dir); end
    fid = fopen(file, 'w'); fwrite(fid, text); fclose(fid);
end
clear functions; %#ok<CLFUNC>
rehash path;
w = which(callname);
if isempty(replacements)
    if ~strcmp(w, installed), error('use_replaced_dynare72: MATLAB will call %s, not %s', w, installed); end
elseif ~strcmp(w, file) && ~strcmp(strrep(w, '/private/tmp', '/tmp'), strrep(file, '/private/tmp', '/tmp'))
    error('use_replaced_dynare72: MATLAB will call %s, not the copy %s', w, file);
end
end
