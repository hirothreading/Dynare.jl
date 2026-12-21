// Reduced copy of test/models/DSGE_mod/Sims_2012/Sims_2012_RBC.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var c lambda $\lambda$ w n R y mu_a mu_y invest k z1 z2 z3;

varexo epsilon u;

predetermined_variables k;

parameters  alpha $\alpha$ 
    beta $\beta$ 
    theta $\theta$
    delta $\delta$
    xi $\xi$
    delta_I ${\Delta_I}$    
    rho $\rho$
    phi_pi $\phi_\pi$
    phi_y $\phi_y$
    pi_star $pi^*$
    delta_y ${\Delta_y}$
    g_a $g_a$
    sigma_eps $\sigma_eps$
    sigma_u $\sigma_u$;

beta=0.99;

delta=0.02;

pi_star=0.005;

alpha=1/3;

xi=1;

sigma_eps=0.01;

sigma_u=0.005;

theta=0;

rho=0.8;

phi_pi=1.5;

phi_y=1.5;

g_a=0.0025;

delta_y=exp(g_a)^(1/(1-alpha));

delta_I=delta_y;

model;
[name='Resource Constraint']
c+invest=exp(y);
[name='LOM capital']
exp(k(+1))=invest+(1-delta)*exp(k)/mu_y;
[name='Lagrange multiplier']
lambda=1/c;
[name='FOC labor']
theta*n^xi=lambda*w;


[name='Euler equation capital']
lambda=beta/mu_y(+1)*lambda(+1)*(R(+1)+(1-delta));
[name='Output']
exp(y)=(exp(k)/mu_y)^alpha*n^(1-alpha);
[name='FOC labor']
w=(1-alpha)*exp(y)/n;
[name='FOC Interest']
R=alpha*exp(y)/(exp(k)/mu_y);


[name='Technology growth']
mu_a=g_a+epsilon+z1(-1); 
[name='Output growth factor']
mu_y=exp(mu_a)^(1/(1-alpha));
[name='Auxiliary variable 1']
z1=z2(-1);
[name='Auxiliary variable 2']
z2=z3(-1);
[name='Auxiliary variable 3']
z3=u;
end;

shocks;
var epsilon; stderr sigma_eps;
var u; stderr sigma_u;
end;

steady_state_model;
mu_a=g_a;
mu_y=exp(mu_a)^(1/(1-alpha));
n=1/3; 
k_bar=((1/(beta/mu_y)-(1-delta))/(alpha))^(1/(alpha-1))*n*mu_y;
w=(1-alpha)*(k_bar/mu_y/n)^alpha;
R=alpha*(k_bar/mu_y/n)^(alpha-1);
invest=(1-(1-delta)/mu_y)*k_bar;
pi=pi_star;
y_bar=(k_bar/mu_y)^alpha*n^(1-alpha);
c=y_bar-invest;
lambda=1/c;
interest=1/(beta/mu_y)*(1+pi)-1;
theta=lambda*w/n^xi;
k=log(k_bar);
y=log(y_bar);
end;
