// Linear models with a policy instrument r, for ramsey_model, discretionary_policy and osr: KIND 1 purely forward,
// 2 purely backward, 3 static, 4 mixed. RULE = 1 closes the model with a rule. Tests of no_lags (README.md)
@#ifndef RULE
  @#define RULE = 0
@#endif
var y pi r;
varexo e u;
parameters beta kappa sigma gp gy;
beta = 0.99; kappa = 0.3; sigma = 1.5; gp = 1.5; gy = 0.2;
model(linear);
@#if KIND == 1
  y = y(+1) - (r - pi(+1))/sigma + e;
  pi = beta*pi(+1) + kappa*y + u;
@#elseif KIND == 2
  y = 0.8*y(-1) - 0.5*r + e;
  pi = 0.7*pi(-1) + kappa*y + u;
@#elseif KIND == 3
  y = -r/sigma + 0.2*pi + e;
  pi = kappa*y + u;
@#else
  y = 0.6*y(+1) + 0.4*y(-1) - (r - pi(+1))/sigma + e;
  pi = 0.7*beta*pi(+1) + 0.3*pi(-1) + kappa*y + u;
@#endif
@#if RULE
  r = gp*pi + gy*y;
@#endif
end;
