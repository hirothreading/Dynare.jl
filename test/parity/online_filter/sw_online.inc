// ../particle_filters/sw.inc (Smets and Wouters, 2007, with growth rates that are not linear, or the linear model with LINEAR) with larger measurement errors: see nkm_online.inc.
@#include "sw.inc"
shocks;
var dy; stderr 1;
var dc; stderr 1;
var dinve; stderr 2;
var labobs; stderr 1;
var pinfobs; stderr 0.5;
var dw; stderr 1;
var robs; stderr 0.5;
end;
