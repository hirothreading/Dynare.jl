// Reduced copy of test/models/DSGE_mod/Hansen_1985/Hansen_1985.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var c $c$ (long_name='consumption')
    w $w$ (long_name='real wage')
    r $r$ (long_name='real interest rate')
    y $y$ (long_name='output')
    h $h$ (long_name='hours')
    k $k$ (long_name='capital stock')
    invest $i$ (long_name='investment')
    lambda $\lambda$ (long_name='TFP')
    productivity ${\frac{y}{h}}$ (long_name='Productivity');

varexo eps_a;

parameters beta $\beta$ (long_name='discount factor')
    delta $\delta$ (long_name='depreciation rate')
    theta $\theta$ (long_name='capital share')
    gamma $\gamma$ (long_name='AR coefficient TFP')
    A $A$ (long_name='labor disutility parameter')
    h_0 ${h_0}$ (long_name='full time workers in steady state')
    sigma_eps $\sigma_e$ (long_name='TFP shock volatility')
    B $B$ (long_name='composite labor disutility parameter')
    ;

beta = 0.99;

delta = 0.025;

theta = 0.36;

gamma = 0.95;

A = 2;

sigma_eps=0.00712;

h_0=0.53;

model;

1/c = beta*((1/c(+1))*(r(+1) +(1-delta)));

    (1-theta)*(y/h) = B*c;

c = y +(1-delta)*k(-1) - k;

k= (1-delta)*k(-1) + invest;

y = lambda*k(-1)^(theta)*h^(1-theta);

r = theta*(y/k(-1));

w = (1-theta)*(y/h);

log(lambda)=gamma*log(lambda(-1))+eps_a;

productivity= y/h;
end;

steady_state_model;

B=-A*(log(1-h_0))/h_0; 
lambda = 1;
    h = (1-theta)*(1/beta -(1-delta))/(B*(1/beta -(1-delta)-theta*delta));
k = h*((1/beta -(1-delta))/(theta*lambda))^(1/(theta-1));
invest = delta*k;
y = lambda*k^(theta)*h^(1-theta);
c = y-delta*k;
r =  1/beta - (1-delta);
w = (1-theta)*(y/h);
productivity = y/h;
end;

shocks;
var eps_a; stderr sigma_eps;
end;
