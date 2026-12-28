// Smets and Wouters (2007) (../sw2007/sw2007_common.inc) with five estimated parameters: stderr em, chabb, cprobp, crpi and crr.
@#include "sw2007_common.inc"

estimated_params_remove;
stderr ea; stderr eb; stderr eg; stderr eqs; stderr epinf; stderr ew;
crhoa; crhob; crhog; crhoqs; crhoms; crhopinf; crhow; cmap; cmaw; csadjcost; csigma; cprobw; csigl; cindw; cindp; czcap; cfc;
cry; crdy; constepinf; constebeta; constelab; ctrend; cgy; calfa;
@#ifdef FOUR
chabb;
@#endif
@#ifdef TWO
stderr em; chabb; cprobp;
@#endif
end;
