function smoother_uninstrument(workdir)
% Removes the instrumented +occbin copy made by smoother_instrument, so MATLAB uses Dynare's again.
target = fullfile(workdir, '+occbin');
% keep the stock copy of +occbin/solver.m that ../_common/use_stock_dynare72.m put there (if any)
stock_solver = '';
if isfile(fullfile(target, 'solver.m'))
    stock_solver = fileread(fullfile(target, 'solver.m'));
    if contains(stock_solver, 'LOCAL PATCH'), stock_solver = ''; end   % a copy of the patched install file: not kept
end
if exist(target, 'dir'), rmdir(target, 's'); end
if ~isempty(stock_solver)
    mkdir(target);
    fid = fopen(fullfile(target, 'solver.m'), 'w'); fwrite(fid, stock_solver); fclose(fid);
end
clear functions
rehash path
assert(~contains(which('occbin.DSGE_smoother'), workdir), 'instrumented copy still on the path');
if ~isempty(stock_solver)
    assert(contains(which('occbin.solver'), workdir), 'the stock occbin.solver is not the one MATLAB calls');
end
end
