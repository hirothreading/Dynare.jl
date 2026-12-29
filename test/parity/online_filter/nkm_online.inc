// ../particle_filters/nkm.inc (the NKM without its constraint) with larger measurement errors: with those of nkm.inc nearly all the weight goes to one or two of the few particles of this
// test after one observation.
@#include "nkm.inc"
shocks;
var yg; stderr 0.01;
var pi; stderr 0.005;
var inom; stderr 0.005;
end;
