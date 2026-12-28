function ident_clean(M_)
% deletes the saved results of the identification command before, so that a command that saves nothing is noticed (make_fixtures.m)
f = fullfile(M_.dname, 'identification', [M_.fname '_identif.mat']);
if isfile(f), delete(f); end
end
