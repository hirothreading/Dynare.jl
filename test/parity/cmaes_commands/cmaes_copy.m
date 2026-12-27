function cmaes_copy(on)
% on = 1: writes a copy of Dynare's cmaes.m into the current folder with added lines that store values (cmaes_recorder.m); on = 2: the
% draws are also replaced by recorded ones (make_noise.m); on = 0: removes the copy. The same lines as in ../cmaes/make_fixtures.m.
    if isfile('cmaes.m'), delete('cmaes.m'); end
    clear functions
    rehash
    installed = which('cmaes');
    assert(contains(installed, fullfile('matlab', 'optimization')), 'cmaes.m is not the installed one');
    if on == 0, return, end
    src = fileread(installed);
    lines = [newline 'cmaes_recorder(''draw'', B*arz(:,k));' newline];
    if on == 2, lines = [newline 'arz(:,k) = cmaes_recorder(''replay'', arz(:,k), B);' lines]; end
    src = after(src, 'arz(:,k) = randn(N,1); % (re)sample', lines);
    src = after(src, 'out.stopflag = stopflag;', [newline ...
        'if bnd.isactive, log_weights = bnd.weights; else, log_weights = zeros(N,1); end' newline ...
        'cmaes_recorder(''generation'', [counteval countevalNaN sigma fitness.raw(1) fitness.sel(1) out.solutions.bestever.f xmean'' diagC'' log_weights'']);' newline]);
    src = after(src, 'savetime = myeval(opts.LogTime);', [newline ...
        'cmaes_recorder(''start'', struct(''x0'', xstart, ''LBounds'', opts.LBounds, ''UBounds'', opts.UBounds, ''H0'', insigma, ''TolX'', stopTolX, ''TolFun'', stopTolFun, ' ...
        '''MaxIter'', stopMaxIter, ''MaxFunEvals'', stopMaxFunEvals, ''display'', [flgdisplay verbosemodulo]));' newline]);
    fid = fopen('cmaes.m', 'w'); fwrite(fid, src); fclose(fid);
    clear functions
    rehash
    assert(startsWith(which('cmaes'), pwd), 'the copy of cmaes.m is not used');
end

function src = after(src, anchor, lines)
    assert(numel(strfind(src, anchor)) == 1, 'anchor not found once in cmaes.m: %s', anchor);
    src = strrep(src, anchor, [anchor lines]);
end
