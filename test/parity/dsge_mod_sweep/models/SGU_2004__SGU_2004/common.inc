// Reduced copy of test/models/DSGE_mod/SGU_2004/SGU_2004.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var c k a;

varexo epsilon;

predetermined_variables k;

parameters 	SIG DELTA ALFA BETTA RHO;

BETTA=0.95;

DELTA=1;

ALFA=0.3;

RHO=0;

SIG=2;

model;
0 = exp(c) + exp(k(+1)) - (1-DELTA) * exp(k) - exp(a) * exp(k)^ALFA;
0 = exp(c)^(-SIG) - BETTA * exp(c(+1))^(-SIG) * (exp(a(+1)) * ALFA * exp(k(+1))^(ALFA-1) + 1 - DELTA);
0 = a - RHO * a(-1)-epsilon;
end;

steady_state_model;
k = log(((1/BETTA+DELTA-1)/ALFA)^(1/(ALFA-1))); 
c = log(exp(k)^(ALFA)-DELTA*exp(k)); 
a = 0; 
end;

shocks;
var epsilon; stderr 1; 
end;
