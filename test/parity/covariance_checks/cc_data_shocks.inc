// The calibration that simulates cc_data.csv (make_fixtures.m): consistent, positive definite.
shocks;
var e; stderr 0.1;
var u; stderr 0.1;
var v; stderr 0.1;
corr e, u = 0.3;
end;
