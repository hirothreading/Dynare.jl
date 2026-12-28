// rplot, dynatype and dynasave after a perfect foresight simulation: all three rplottype, dsample,
// a list and no list, exogenous variables
@#include "rbc.inc"

shocks;
var e; periods 1:3; values 0.01;
var u; periods 5; values 0.05;
end;

perfect_foresight_setup(periods=40);
perfect_foresight_solver;

rplot y c;
dynatype(pf_all);
dynatype(pf_sel) y e k u;
dynasave(pf_all);
dynasave(pf_sel) k u;

dsample 3 20;
rplot c a e;
options_.rplottype = 1;
rplot y k;
options_.rplottype = 2;
rplot y c k a e;
