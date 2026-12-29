// Smets and Wouters (2007) with nonlinear growth rates (sw_growth.inc), a measurement error on each observed variable, and five estimated parameters.
// LINEAR: the model of ../sw2007, linear.
@#ifdef LINEAR
@#include "sw2007_common.inc"
@#else
@#include "sw_growth.inc"
@#endif
shocks;
var dy; stderr 0.1;
var dc; stderr 0.1;
var dinve; stderr 0.2;
var labobs; stderr 0.1;
var pinfobs; stderr 0.05;
var dw; stderr 0.1;
var robs; stderr 0.05;
end;
estimated_params_remove;
stderr ea; stderr eb; stderr eg; stderr eqs; stderr epinf; stderr ew;
crhoa; crhob; crhog; crhoqs; crhoms; crhopinf; crhow; cmap; cmaw; csadjcost; csigma; cprobw; csigl; cindw; cindp; czcap; cfc;
cry; crdy; constepinf; constebeta; constelab; ctrend; cgy; calfa;
end;
