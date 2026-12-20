function smoother_uninstrument(workdir)
% Removes the instrumented +occbin copy made by smoother_instrument, so MATLAB uses Dynare's again.
target = fullfile(workdir, '+occbin');
if exist(target, 'dir'), rmdir(target, 's'); end
clear functions
rehash path
assert(~contains(which('occbin.DSGE_smoother'), workdir), 'instrumented copy still on the path');
end
