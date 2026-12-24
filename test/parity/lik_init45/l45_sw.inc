// Smets and Wouters (2007) (../sw2007/sw2007_common.inc), with calibrated measurement errors if ME is defined (README.md).
@#include "sw2007_common.inc"
@#ifdef ME
shocks;
var dy; stderr 0.2;
var dc; stderr 0.2;
var dinve; stderr 0.4;
var labobs; stderr 0.2;
var pinfobs; stderr 0.05;
var dw; stderr 0.1;
var robs; stderr 0.05;
end;
@#endif
