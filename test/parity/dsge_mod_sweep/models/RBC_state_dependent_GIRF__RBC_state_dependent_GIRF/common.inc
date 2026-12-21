// Reduced copy of test/models/DSGE_mod/RBC_state_dependent_GIRF/RBC_state_dependent_GIRF.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var y c k l z ghat r w invest;

varexo eps_z eps_g;

parameters beta psi sigma delta alpha rho gammax rhog gshare l_ss k_ss i_ss y_ss g_ss c_ss n x k_y i_y;

sigma=5;

alpha = 0.33;

i_y=0.25;

k_y=10.4;

x=0.0055;

n=0.0027;

rho     = 0.97;

rhog    = 0.98;

gshare  = 0.2038;

model; 
  [name='FOC Labor (log utility)']
  psi*exp(c)^sigma*1/(1-exp(l)) = (1-alpha)*exp(z)*(exp(k(-1))/exp(l))^alpha;
  [name='Euler Equation']
  exp(c)^(-sigma) = beta/gammax*exp(c(+1))^(-sigma)*(alpha*exp(z(+1))*(exp(k)/exp(l(+1)))^(alpha-1)+(1-delta));
  [name='Resource constraint']
  gammax*exp(k) = exp(y)-exp(c)+(1-delta)*exp(k(-1))-g_ss*exp(ghat);
  [name='Production function']
  exp(y) = exp(z)*exp(k(-1))^alpha*exp(l)^(1-alpha);
  [name='LOM TFP']
  z = rho*z(-1)+eps_z;
  [name='LOM government spending']
  ghat = rhog*ghat(-1)+eps_g;
  [name='real wage']
  exp(w) = (1-alpha)*exp(y)/exp(l);
  [name='annualized interest rate']
  r =4* alpha*exp(y)/exp(k(-1)); 
  [name='Definition investment']
  exp(invest)=exp(y)-exp(c)-g_ss*exp(ghat);
end;

steady_state_model;
    gammax=(1+n)*(1+x);
    delta=i_y/k_y-x-n-n*x;
    beta=(1+x)*(1+n)/(alpha/k_y+(1-delta));
    l_ss=0.33;
    k_ss = ((1/beta*(1+n)*(1+x)-(1-delta))/alpha)^(1/(alpha-1))*l_ss; 
    i_ss = (x+n+delta+n*x)*k_ss;
    y_ss=k_ss^alpha*l_ss^(1-alpha);
    g_ss=gshare*y_ss;
    c_ss = (1-gshare)*k_ss^(alpha)*l_ss^(1-alpha)-i_ss;
    psi=(1-alpha)*(k_ss/l_ss)^alpha*(1-l_ss)/c_ss^sigma;
    invest=log(i_ss);
    w = log((1-alpha)*y_ss/l_ss);
    r = 4*alpha*y_ss/k_ss;
    y = log(y_ss);
    k = log(k_ss);
    c = log(c_ss);
    l = log(l_ss);
    z = 0; 
    ghat =0;
end;

shocks;
    var eps_z=0.0068^2;
    var eps_g=0.0105^2;
end;
