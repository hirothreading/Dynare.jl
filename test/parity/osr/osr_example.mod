/* Example of an optimal simple rule: the model of Dynare's test suite, tests/optimal_policy/OSR/
 * osr_example_objective_correctness.mod (Copyright (C) Dynare Team, GPL-3 or later), without its commands: optim_weights,
 * osr_params, osr, ... of each case are in cases.txt and are added at the end of this file. Switches:
 *   ROOT     root of dummy_var (default 0.9; 1: a unit root)
 *   ROOT2    adds dummy2, another variable that nothing depends on, with this root
 *   NL       1: model instead of model(linear)
 *   NOTCUR   1: adds z and w; z doesn't appear at the current period
 *   KIND     1: backward-looking model; 2: no shock
 */
@#ifndef ROOT
@#define ROOT=0.9
@#endif
@#ifndef NL
@#define NL=0
@#endif
@#ifndef NOTCUR
@#define NOTCUR=0
@#endif
@#ifndef KIND
@#define KIND=0
@#endif
var y inflation r dummy_var;
@#ifdef ROOT2
var dummy2;
@#endif
@#if NOTCUR
var z w;
@#endif
@#if KIND != 2
varexo y_ inf_;
@#endif
parameters delta sigma alpha kappa gammax0 gammac0 gamma_y_ gamma_inf_;
delta =  0.44;
kappa =  0.18;
alpha =  0.48;
sigma = -0.06;
gammax0 = 0.2;
gammac0 = 1.5;
gamma_y_ = 8;
gamma_inf_ = 3;
@#if NL
model;
@#else
model(linear);
@#endif
@#if KIND == 1
y = delta*y(-1) + sigma*(r - inflation(-1)) + y_;
inflation = alpha*inflation(-1) + kappa*y + inf_;
dummy_var = @{ROOT}*dummy_var(-1) + 0.01*y;
r = gammax0*y(-1) + gammac0*inflation(-1) + gamma_y_*y_ + gamma_inf_*inf_;
@#elseif KIND == 2
y  = delta * y(-1)  + (1-delta)*y(+1)+sigma *(r - inflation(+1));
inflation  =   alpha * inflation(-1) + (1-alpha) * inflation(+1) + kappa*y;
dummy_var=@{ROOT}*dummy_var(-1)+0.01*y;
r = gammax0*y(-1)+gammac0*inflation(-1);
@#else
y  = delta * y(-1)  + (1-delta)*y(+1)+sigma *(r - inflation(+1)) + y_;
inflation  =   alpha * inflation(-1) + (1-alpha) * inflation(+1) + kappa*y + inf_;
dummy_var=@{ROOT}*dummy_var(-1)+0.01*y;
r = gammax0*y(-1)+gammac0*inflation(-1)+gamma_y_*y_+gamma_inf_*inf_;
@#endif
@#ifdef ROOT2
dummy2 = @{ROOT2}*dummy2(-1)+0.02*inflation;
@#endif
@#if NOTCUR
z(+1) = w;
w(+1) = 3*w - 3*z(-1) + 0.1*y;
@#endif
end;
@#if KIND != 2
shocks;
var y_; stderr 0.63;
var inf_; stderr 0.4;
end;
@#endif
