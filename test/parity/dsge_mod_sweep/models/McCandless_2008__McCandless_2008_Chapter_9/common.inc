// Reduced copy of test/models/DSGE_mod/McCandless_2008/McCandless_2008_Chapter_9.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var w           $W$         (long_name='real wage')
    r           $r$         (long_name='real return on capital')
    c           $C$         (long_name='real consumption')
    k           $K$         (long_name='capital stock')
    h           $H$         (long_name='hours worked')
    m           $M$         (long_name='money stock')
    p           $P$         (long_name='price level')
    g           $g$         (long_name='growth rate of money stock')
    lambda      $\lambda$   (long_name='TFP')
    y           $y$         (long_name='real output')
    ;

varexo eps_lambda       ${\varepsilon^\lambda}$    (long_name='TFP shock')
       eps_g            ${\varepsilon^g}$          (long_name='Money growth shock')
       ;

parameters beta         ${\beta}$    (long_name='discount factor')
           delta        ${\delta}$   (long_name='depreciation rate')
           theta        ${\theta}$   (long_name='capital share production')
           A            ${A}$        (long_name='labor disutility parameter')
           h_0          ${h_0}$      (long_name='steady state hours worked')
           B            ${B}$        (long_name='composite labor disutility parameter')
           gamma        ${\gamma}$   (long_name='autocorrelation TFP')
           pi           ${\pi}$      (long_name='autocorrelation money growth')
           g_bar        ${\bar g}$   (long_name='steady state growth rate of money')
           D            ${D}$        (long_name='coefficient log balances')
           ;

predetermined_variables k;

beta = 0.99;

delta = 0.025;

theta = 0.36;

A = 1.72;

h_0 = 0.583;

gamma = 0.95;

pi = 0.48;

g_bar = 1;

D = 0.01;

model;

[name='Budget constraint, (9.1)']
c+k(+1)+m/p = w*h+r*k+(1-delta)*k+m(-1)/p + (g-1)*m(-1)/p;
[name='Euler equation, (9.2)']
1/c = beta*p/(c(+1)*p(+1)) + D*p/m;
[name='FOC hours worked, (9.3)']
1/c = -B/w;
[name='FOC capital, (9.4)']
1/c = beta/c(+1)*(r(+1)+1-delta);
[name='Definition money growth, before (9.5)']
m = g*m(-1);
[name='Production function, below (9.5)']
y = lambda*k^theta*h^(1-theta);
[name='Firm FOC labor, below (9.5)']
w = (1-theta)*lambda*k^theta*h^(-theta);
[name='Firm FOC capital, below (9.5)']
r = theta*lambda*(k/h)^(theta-1);
[name='Law of motion money stock, below (9.5)']
log(g) = (1-pi)*log(g_bar) + pi*log(g(-1))+eps_g;
[name='Law of motion technology shock,  below (9.5)']
log(lambda) = gamma*log(lambda(-1)) + eps_lambda;
end;

steady_state_model;

B = A*log(1-h_0)/h_0;
r = 1/beta -1 + delta;
w = (1-theta)*(r/theta)^(theta/(theta-1));
c = -w/B;
mp = D*g_bar*c/(g_bar-beta);
k = c/((r*(1-theta)/(w*theta))^(1-theta)-delta);
h = r*(1-theta)/(w*theta)*k;
y = k*(r*(1-theta)/(w*theta))^(1-theta);
g = 1;
lambda = 1;
p = 1; 
m=p*D*g*c/(g-beta);
end;

shocks;
var eps_g;
stderr 0.01;
end;
