// Smets and Wouters (2007) (test/parity/sw2007/sw2007_common.inc) at the initial values of its estimated_params block, written
// here as assignments. Tests of params_derivs (README.md)
@#include "../sw2007/sw2007_common.inc"
crhoa = .9676; crhob = .2703; crhog = .9930; crhoqs = .5724; crhoms = .3; crhopinf = .8692;
crhow = .9546; cmap = .7652; cmaw = .8936; csadjcost = 6.3325; csigma = 1.2312; chabb = 0.7205;
cprobw = 0.7937; csigl = 2.8401; cprobp = 0.7813; cindw = 0.4425; cindp = 0.3291; czcap = 0.2648;
cfc = 1.4672; crpi = 1.7985; crr = 0.8258; cry = 0.0893; crdy = 0.2239; constepinf = 0.7;
constebeta = 0.7420; constelab = 1.2918; ctrend = 0.3982; cgy = 0.05; calfa = 0.24;
shocks;
var ea; stderr 0.4618;
var eb; stderr 0.1818513;
var eg; stderr 0.6090;
var eqs; stderr 0.46017;
var em; stderr 0.2397;
var epinf; stderr 0.1455;
var ew; stderr 0.2089;
end;
