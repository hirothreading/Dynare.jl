// Smets and Wouters (2007) (../priors_shocks/ps_model.inc) with measurement errors on the 7 observables:
// the shocks block of ../priors_shocks/ps_me.mod, then a second shocks block WITHOUT overwrite (control case).
@#include "ps_model.inc"

varobs dy dc dinve labobs pinfobs dw robs;

@#include "so_sw_block1.inc"

shocks;
@#include "so_sw_block2.inc"
end;

@#include "so_sw_estimated_params.inc"
