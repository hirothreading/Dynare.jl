// Identification strength from simulated autocorrelations (useautocorr=1). The two observed variables are measured in other units with
// SCALE=10: the autocorrelations, and the strength of rho and a, do not depend on the units.
@#ifndef SCALE
@#define SCALE = 1
@#endif
var y c;
varobs y c;
varexo e u;
parameters rho a;
rho = 0.8; a = 0.3;
model(linear);
y = rho*y(-1) + e;
c = a*c(-1) + u;
end;
shocks;
var e; stderr @{SCALE};
var u; stderr @{SCALE};
end;
steady;
identification(useautocorr=1, ar=2, periods=300, replic=2000, nograph);
verbatim;
r = load([M_.dname '/identification/' M_.fname '_identif.mat']);
s = r.ide_hess_point.ide_strength_dMOMENTS;
fprintf('CHECK SCALE=@{SCALE}: strength of stderr e %.4f, stderr u %.4f, rho %.4f, a %.4f\n', s);
end;
