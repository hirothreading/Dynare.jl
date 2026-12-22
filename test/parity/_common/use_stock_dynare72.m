function status = use_stock_dynare72(mode)
% Makes MATLAB run the stock Dynare 7.2 versions of the files that carry a local patch in the
% install (PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"), for the fixture scripts
% of the parity folders: the parity reference is stock Dynare 7.2 (the user's decision of
% 2026-12-22). Hand-written; no expected value is typed in here. Never writes under the install.
%
%   status = use_stock_dynare72()       or use_stock_dynare72('on')
%       For each patched file (+occbin/solver.m, estimation/dsge_likelihood.m,
%       estimation/posterior_sampler_core.m) whose stock copy <name>.orig-72 is beside it in the
%       install, copies that stock copy under its real name into the current folder (the
%       package file into ./+occbin/), which precedes every folder of the path, also the ones
%       dynare's own addpath calls put in front. It then puts the install's folders on the path
%       (dynare_config, as dynare does) and checks with which that MATLAB will call the copies.
%       Returns the text for a fixture header: 'stock files (the .orig-72 copies of ...)' or
%       'install not patched'. Errors if it can't guarantee that the stock code will run (an
%       installed file marked LOCAL PATCH without a stock copy, a copy that doesn't shadow it, a
%       current folder inside the install).
%   status = use_stock_dynare72('off')
%       Removes the copies from the current folder and checks that the installed files are the
%       ones MATLAB will call: returns 'with the local patches of <files>' or 'install not
%       patched'.
%
% Call it at the top of a fixture script run in a temporary folder (the scripts of the parity
% folders are run by their run_matlab.sh in one), before dynare. A script can call it with 'off'
% later to run the install as it is (patched), e.g. to compare both behaviours at the same point.

if nargin < 1
    mode = 'on';
end
files = {'+occbin', 'solver', 'occbin.solver';
         'estimation', 'dsge_likelihood', 'dsge_likelihood';
         'estimation', 'posterior_sampler_core', 'posterior_sampler_core'};
dynare_m = which('dynare');
if isempty(dynare_m)
    error('use_stock_dynare72: dynare is not on the MATLAB path');
end
root = fileparts(dynare_m);                 % <install>/matlab
here = pwd;
if strncmp(canonical(here), canonical(fileparts(root)), numel(canonical(fileparts(root))))
    error('use_stock_dynare72: the current folder %s is inside the Dynare install; run in a temporary folder', here);
end
% the install's folders on the path, in front, as dynare does (dynare_config.m)
dynare_config(root);
cd(here);   % dynare_config changes folder and comes back; make sure
copied = {};
patched = {};
for k = 1:size(files, 1)
    [sub, name, callname] = files{k, :};
    installed = fullfile(root, sub, [name '.m']);
    stock = [installed '.orig-72'];
    local_dir = here;
    if sub(1) == '+'
        local_dir = fullfile(here, sub);
    end
    local_file = fullfile(local_dir, [name '.m']);
    if ~isfile(installed)
        error('use_stock_dynare72: %s not found', installed);
    end
    is_patched = contains(fileread(installed), 'LOCAL PATCH');
    if strcmp(mode, 'off')
        if isfile(local_file)
            delete(local_file);
        end
        if sub(1) == '+' && isfolder(local_dir) && numel(dir(local_dir)) <= 2
            rmdir(local_dir);
        end
        clear_function(callname);
        if ~strcmp(canonical(which(callname)), canonical(installed))
            error('use_stock_dynare72: MATLAB will call %s, not the installed %s', which(callname), installed);
        end
        if is_patched
            patched{end+1} = [sub '/' name '.m']; %#ok<AGROW>
        end
        continue
    end
    if ~strcmp(mode, 'on')
        error('use_stock_dynare72: unknown mode %s (on or off)', mode);
    end
    if isfile(stock)
        if contains(fileread(stock), 'LOCAL PATCH')
            error('use_stock_dynare72: the stock copy %s is itself marked LOCAL PATCH', stock);
        end
        if ~isfolder(local_dir)
            mkdir(local_dir);
        end
        copyfile(stock, local_file, 'f');
        clear_function(callname);
        if ~strcmp(canonical(which(callname)), canonical(local_file))
            error('use_stock_dynare72: MATLAB would call %s, not the stock copy %s', which(callname), local_file);
        end
        copied{end+1} = [sub '/' name '.m']; %#ok<AGROW>
    elseif is_patched
        error('use_stock_dynare72: %s is marked LOCAL PATCH and has no stock copy %s', installed, stock);
    else
        % not patched: the installed file is the stock one; it must be the one MATLAB calls
        if isfile(local_file)
            error('use_stock_dynare72: %s would shadow the installed %s', local_file, installed);
        end
        if ~strcmp(canonical(which(callname)), canonical(installed))
            error('use_stock_dynare72: MATLAB will call %s, not the installed %s', which(callname), installed);
        end
    end
end
if strcmp(mode, 'off')
    if isempty(patched)
        status = 'install not patched';
    else
        status = ['with the local patches of ' strjoin(patched, ', ')];
    end
elseif isempty(copied)
    status = 'install not patched';
else
    status = ['stock files (the .orig-72 copies of ' strjoin(copied, ', ') ' run from the current folder)'];
end
end

function clear_function(callname) %#ok<INUSD>
% forget the compiled version and the persistent variables of the function, and re-read the folders
clear functions; %#ok<CLFUNC> the package function occbin.solver can't be cleared by name
rehash path;
end

function c = canonical(p)
% the absolute path with symbolic links resolved (/private/tmp vs /tmp on macOS)
c = p;
if isempty(p)
    return
end
try
    c = char(java.io.File(p).getCanonicalPath());
catch
    c = p;
end
end
