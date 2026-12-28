// The model of pydynare's tests/models/shock_paths_setup/sp_endval (SOURCE.md). The values of initval are not a steady state.
var y c k;
varexo e g;
parameters alph bet del;
alph = 0.33; bet = 0.99; del = 0.025;
model;
c = bet*c(+1)*(alph*k^(alph-1) + 1 - del);
k = y - c + (1-del)*k(-1) + g;
y = k(-1)^alph*exp(e);
end;
initval;
k = 30; c = 2; y = 3; e = 0.01; g = 0.02;
end;
@#ifdef STEADY
steady;
@#endif
