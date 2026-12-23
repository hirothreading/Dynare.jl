// The shocks block of ../priors_shocks/ps_me.mod: calibrated standard deviations, a correlation and a
// covariance of measurement errors, a correlation of measurement errors whose variance of labobs is 0.
shocks;
var ea;
stderr 0.4618;
var eb;
stderr 1.8513;
var eg;
stderr 0.6090;
var eqs;
stderr 0.6017;
var em;
stderr 0.2397;
var epinf;
stderr 0.1455;
var ew;
stderr 0.2089;
var dy; stderr 0.2;
var dc; stderr 0.3;
var dinve; stderr 0.3;
var dw; stderr 0.2;
var pinfobs; stderr 0.05;
var robs; stderr 0.05;
corr dy, dc = 0.4;
var dinve, dw = 0.01;
corr dy, labobs = 0.5;
end;
