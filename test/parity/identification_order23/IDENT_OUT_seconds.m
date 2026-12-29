function IDENT_OUT_seconds(name, s)
% how long the command of a case took (make_fixtures.m)
global IDENT_OUT %#ok<GVMIS>
IDENT_OUT.seconds.(name) = s;
end
