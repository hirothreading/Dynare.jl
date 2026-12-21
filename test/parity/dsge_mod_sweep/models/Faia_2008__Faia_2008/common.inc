// Reduced copy of test/models/DSGE_mod/Faia_2008/Faia_2008.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var lambda  ${\Lambda}$     (long_name='Lagrange multiplier')
    c       ${c}$           (long_name='Consumption')
    R       ${R}$           (long_name='Nominal interest rate')
    pi      ${\pi}$         (long_name='Inflation rate')
    theta   ${\theta}$      (long_name='market tightness')
    v       ${v}$           (long_name='vacancies')
    u       ${u}$           (long_name='Unemployment rate')
    m       ${m}$           (long_name='matches')
    q       ${q}$           (long_name='Meeting rate between firms and workers') 
    n       ${n}$           (long_name='employment')
    y_gross ${y^{gross}}$   (long_name='gross output')
    y_net   ${y^{net}}$     (long_name='gross output')
    mu      ${\mu}$         (long_name='Lagrange multiplier')
    z       ${z}$           (long_name='log TFP')
    mc      ${mc}$          (long_name='marginal costs')
    w       ${w}$           (long_name='real wage')
    g       ${g}$           (long_name='government spending')
    z_G     ${g}$           (long_name='government spending shock')
    log_y_net   ${\log y}$      (long_name='log output')
    log_v       ${\log v}$      (long_name='log vacancies')
    log_w       ${\log w}$      (long_name='log wages')
    log_u       ${\log u}$      (long_name='log unemployment')
    log_theta   ${\log \theta}$      (long_name='log tightness')
    log_pi      ${\log \pi}$    (long_name='log tightness')
    ;

varexo epsilon_G    ${\varepsilon_G}$   (long_name='Government spending shock')
    epsilon_z       ${\varepsilon_Z}$   (long_name='Technology shock')
    ;

PARAMETERS 
    epsilon     ${\varepsilon}$         (long_name='substitution elasticity')
    Psi         ${\psi}$                (long_name='Price adjustment costs')      
    betta       ${\beta}$               (long_name='discount factor')      
    xi          ${\xi}$                 (long_name='exponent matching function')     
    varsigma    ${\varsigma}$           (long_name='bargaining power') 
    rho         ${\rho}$                (long_name='separation rate') 
    m_param     ${m^{par}}$             (long_name='scaling parameter in matching function (5)')
    b_w_target  ${\frac{b}{\bar w}}$    (long_name='target value of steady state b/w')
    b           $b$                     (long_name='real unemployment benefits') 
    kappa       ${\kappa}$              (long_name='vacancy posting cost') 
    lambda_par  ${\lambda}$             (long_name='wage rigidity')
    g_share     ${\frac{\bar G}{\bar Y}}$          (long_name='steady state government spending share') 
    G_SS        ${\bar G}$              (long_name='steady state government spending') 
    rho_G       ${\rho_G}$              (long_name='persistence government spending')
    rho_Z       ${\rho_Z}$              (long_name='persistence TFP')
    siggma      ${\sigma}$              (long_name='risk aversion')
    phi_R       ${\phi_R}$              (long_name='interest rate smoothing')
    phi_pi      ${\phi_\pi}$            (long_name='inflation feedback')
    phi_y       ${\phi_y}$              (long_name='output feedback')
    phi_u       ${\phi_u}$              (long_name='unemployment feedback')
    ;

betta=0.99;

siggma=2;

epsilon=6;

Psi=50;

xi=0.4;

rho=0.08;

varsigma=0.5;

b_w_target=0.5;

lambda_par=0.6;

g_share=0.25;

rho_Z=0.95;

rho_G=0.9;

phi_R=0.9;

phi_pi=5;

phi_y=0;

phi_u=0;

model;
[name='Definition marginal utility (3)']
lambda=c^-siggma;
[name='Euler Equation, eq. (4)']
1/R=betta*(lambda(+1)/lambda)/pi(+1);
[name='Definition labor market tightness, below (5)']
theta=v/u;
[name='Matching function, (5)']
m=m_param*(u^xi)*(v^(1-xi));
[name='Meeting rate between firms and workers, below (5)']
q=m/v;
[name='Aggregation of production function, eq. (6)']
y_gross=exp(z)*n;
[name='TFP process below eq. (6)']
z=rho_Z*z(-1)+epsilon_z;
[name='LOM employment, eq. (7)']
n=(1-rho)*(n(-1)+v(-1)*q(-1));
[name='Definition unemployment, eq. (8)']
u=1-n;
[name='FOC labor input, eq. (13)']
mu=mc*exp(z)-w+betta*lambda(+1)/lambda*(1-rho)*mu(+1);
[name='FOC vacancy postings, eq. (14)']
kappa/q=betta*(lambda(+1)/lambda)*(1-rho)*mu(+1);
[name='FOC price setting, eq. (15)']
1-Psi*(pi-1)*pi+betta*(lambda(+1)/lambda)*(Psi*(pi(+1)-1)*pi(+1)*y_gross(+1)/y_gross)=(1-mc)*epsilon;
[name='Nash wage schedule, Eq. (24)']
w=lambda_par*(varsigma*(mc*exp(z)+theta*kappa)+(1-varsigma)*b)+(1-lambda_par)*steady_state(w);
[name='Market clearing condition,']
y_net=c+g;
y_net=y_gross-kappa*v-y_gross*(Psi/2)*(pi-1)^2;
    [name='Taylor rule, eq. (25)']
    log(R/steady_state(R))=phi_R*log(R(-1)/steady_state(R))+(1-phi_R)*(phi_pi*log(pi/1)+phi_y*log(y_net/y_net(-1))+phi_u*log(u/steady_state(u)));
[name='Level of government spending']
g=G_SS*exp(z_G);
[name='LOM government spending']
z_G=rho_G*z_G(-1)+epsilon_G;
log_y_net=log(y_net);
log_v=log(v);
log_w=log(w);
log_u=log(u);
log_theta=log(theta);
log_pi=log(pi);
end;

initval;
R=1/betta;
end;

steady_state_model;
    R=1/betta;
pi=R*betta;             
z=0; 
z_G=0;
mc=(epsilon-1+Psi*(pi-1)*pi*(1-betta))/epsilon; 
q=0.7;                  
theta=0.6/q;            
m_param=q*theta^xi;     
u=1/(1+q*theta*(1-rho)/rho);
n=1-u;
v=rho*n/((1-rho)*q);
m=m_param*(u^xi)*(v^(1-xi));
w=((1-(1-varsigma)*b_w_target)/(q*betta*(1-rho)*varsigma*theta)+1/(1-betta*(1-rho)))^(-1)*mc*(varsigma/(q*betta*(1-rho)*varsigma*theta)+1/(1-betta*(1-rho)));
mu=(mc-w)/(1-betta*(1-rho));
kappa=mu*(q*betta*(1-rho));

y_gross=n;
y_net=y_gross-kappa*v;
G_SS=g_share*y_net;
g=G_SS;
c=y_net-g;
lambda=c^-siggma;
b=b_w_target*w;
log_y_net=log(y_net);
log_v=log(v);
log_w=log(w);
log_u=log(u);
log_theta=log(theta);
log_pi=log(pi);
end;

shocks; 
var epsilon_z; 
stderr 0.008;   
var epsilon_G; 
stderr 0.008;   
end;

shocks; 
var epsilon_z; 
stderr 1;   
var epsilon_G; 
stderr 1;   
end;
