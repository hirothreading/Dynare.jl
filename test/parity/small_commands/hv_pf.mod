// perfect foresight with historical initial values for the two lags; initval gives the terminal condition
@#include "small2_common.inc"
histval;
x(0) = -1;
x(-1) = 0.2;
end;
shocks;
var e;
periods 1:2;
values 0.1;
end;
perfect_foresight_setup(periods=8);
perfect_foresight_solver;
