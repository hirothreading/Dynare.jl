function fixed_minimal()
% Makes MATLAB run a copy of +identification/get_minimal_state_representation.m in which the derivatives are those of the states of the minimal system:
% the rows of the orthogonal matrix U are cut like the matrices A, B and C, for the controllability staircase, then for the observability staircase. The
% (The file of ../identification.) The stock file takes the first rows of the first staircase, which are the uncontrollable states (README.md). The rest of the file is unchanged.
src = fileread(fullfile(fileparts(which('dynare')), '+identification', 'get_minimal_state_representation.m'));
src = edit_once(src, ['cm = cm(:,nu+1:ns);' newline '    ns = ns - nu;'], ['cm = cm(:,nu+1:ns);' newline '    U = U(nu+1:ns,:);' newline '    ns = ns - nu;']);
src = edit_once(src, '[am,bm,cm,~,k] = ObservabilityStaircaseRosenbrock(am,bm,cm,tol);', '[am,bm,cm,U2,k] = ObservabilityStaircaseRosenbrock(am,bm,cm,tol);');
src = edit_once(src, ['cm = cm(:,nu+1:ns);' newline '    end'], ['cm = cm(:,nu+1:ns);' newline '        U = U2(nu+1:ns,:)*U;' newline '    end']);
if ~isfolder('+identification'), mkdir('+identification'); end
fid = fopen(fullfile('+identification', 'get_minimal_state_representation.m'), 'w');
fwrite(fid, src);
fclose(fid);
clear functions %#ok<CLFUNC>
rehash path
assert(startsWith(which('identification.get_minimal_state_representation'), pwd), 'fixed_minimal: the copy is not used');
end

function s = edit_once(s, old, new)
assert(numel(strfind(s, old)) == 1, 'fixed_minimal: %s: not found once', old);
s = strrep(s, old, new);
end
