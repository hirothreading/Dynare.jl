// Reduced copy of test/models/DSGE_mod/Ascari_Sbordone_2014/Ascari_Sbordone_2014.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var y       $y$     (long_name='output')
    i       $i$     (long_name='interest rate')
    pi      $\pi$   (long_name='inflation')
    N       $N$     (long_name='hours worked')
    w       $w$     (long_name='real wage')
    p_star  ${p^*}$ (long_name='target price')
    psi     $\psi$  (long_name='recursive auxiliary variable 1 price setting')
    phi     $\phi$ 	(long_name='recursive auxiliary variable 2 price setting')
    A       $A$     (long_name='TFP')
    MC_real $MC$ 	(long_name='real marginal costs')
    real_interest $r$   (long_name='real interest rate')
    zeta    $\zeta$ (long_name='preference shock')
    s       $s$     (long_name='price dispersion term')
    v       $\nu$   (long_name='monetary policy shock')
    A_tilde ${\tilde A}$    (long_name='effective aggregate productivity')
    Utility $U$     (long_name='lifetime utility, recursively defined')
    Average_markup 
    Marginal_markup 
    price_adjustment_gap;

varexo e_v      ${\varepsilon_\nu}$ (long_name='monetary policy shock')
        e_a     ${\varepsilon_A}$   (long_name='TFP shock')
        e_zeta  ${\varepsilon_\zeta}$ (long_name='preference shock')
        ;

parameters trend_inflation 
    beta    $\beta$     (long_name='discount factor')
    alpha   $\alpha$ 	(long_name='capital share')
    phi_par $\varphi$   (long_name='Frisch elasticity')
    theta   $\theta$    (long_name='Calvo parameter')
    sigma   $\sigma$    (long_name='Risk aversion')
    epsilon $\varepsilon$   (long_name='Elasticity of substitution')
    Pi_bar  ${\bar \pi}$    (long_name='gross quarterly steady state inflation')
    rho_v   ${\rho_\nu}$    (long_name='autocorrelation of monetary shock')
    rho_a   ${\rho_a}$      (long_name='autocorrelation of technology shock')
    rho_zeta ${\rho_\zeta}$ (long_name='autocorrelation of preference shock')
    phi_pi  ${\phi_\pi}$    (long_name='Taylor rule feedback inflation')
    phi_y   ${\phi_y}$      (long_name='Taylor rule output')
    Y_bar   ${\bar Y}$      (long_name='steady state output, set in steady state model block')
    var_rho ${\varrho}$     (long_name='degree of indexing')
    i_bar   ${\bar i}$      (long_name='steady state interest rate, set in steady state model block')
    d_n     ${d_n}$         (long_name='labor disutility parameter')
    rho_i   ${\rho_i}$      (long_name='interest rate smoothing parameter')
    ;

// inline MATLAB variables of the original file, declared as parameters by make_models.py
parameters beta_ss alpha_ss theta_ss epsilon_ss sigma_ss phi_par_ss var_rho_ss trend_inflation_ss p_star_ss s_ss N_ss y_ss A_ss phi_ss psi_ss w_ss;

beta_ss = 0.99;

alpha_ss = 0;

theta_ss = 0.75;

epsilon_ss = 10;

sigma_ss = 1;

phi_par_ss = 1;

var_rho_ss = 0;

trend_inflation_ss = 0;

Pi_bar = (1+0/100)^(1/4);

p_star_ss = ((1-theta_ss*Pi_bar^((epsilon_ss-1)*(1-var_rho_ss)))/(1-theta_ss))^(1/(1-epsilon_ss));

s_ss = (1-theta_ss)/(1-theta_ss*Pi_bar^((epsilon_ss*(1-var_rho_ss))/(1-alpha_ss)))*p_star_ss^(-epsilon_ss/(1^-alpha_ss));

N_ss = 1/3;

y_ss = (N_ss/s_ss)^(1-alpha_ss);

A_ss = 1;

phi_ss = y_ss^(1-sigma_ss)/(1-theta_ss*beta_ss*Pi_bar^((epsilon_ss-1)*(1-var_rho_ss)));

psi_ss = p_star_ss^(1+epsilon_ss*alpha_ss/(1-alpha_ss))*phi_ss/(epsilon_ss/((epsilon_ss-1)*(1-alpha_ss)));

w_ss = psi_ss*(1-theta_ss*beta_ss*Pi_bar^((epsilon_ss*(1-var_rho_ss))/(1-alpha_ss)))/(A_ss^(-1/(1-alpha_ss))*y_ss^(1/(1-alpha_ss)-sigma_ss));

d_n=w_ss/(N_ss^phi_par_ss*y_ss^sigma_ss);

trend_inflation=0;

beta = 0.99;

alpha = 0;

theta = 0.75;

epsilon = 10;

sigma = 1;

rho_v = 0;

rho_a = 0;

rho_zeta = 0;

phi_par = 1;

phi_pi = 2;

phi_y = 0.5/4;

rho_i=0.8;

var_rho = 0;

model;
[name='1. Euler equation']
1/(exp(y)^(sigma)) = beta*(1+exp(i))/(exp(pi(+1))*(exp(y(+1))^(sigma)));
[name='2. Labor FOC']
exp(w) = d_n*exp(zeta)*(exp(N)^phi_par)*(exp(y)^sigma);
[name='3. Optimal price']
exp(p_star) = ((1-theta*(exp(pi(-1))^((1-epsilon)*var_rho))*(exp(pi)^(epsilon-1)))/(1-theta))^(1/(1-epsilon));
[name='4. FOC price setting']
(exp(p_star))^(1+((epsilon*alpha)/(1-alpha))) = (epsilon/((epsilon-1)*(1-alpha)))*exp(psi)/exp(phi);
[name='5. Recursive LOM price setting for psi']
exp(psi) = exp(w)*((exp(A))^(-1/(1-alpha)))*(exp(y)^((1/(1-alpha))-sigma))
            +theta*beta*(exp(pi))^((-var_rho*epsilon)/(1-alpha))*exp(pi(+1))^(epsilon/(1-alpha))*exp(psi(+1));
[name='6. Recursive LOM price setting for phi']
exp(phi) = exp(y)^(1-sigma)+theta*beta*exp(pi)^(var_rho*(1-epsilon))*exp(pi(+1))^(epsilon-1)*exp(phi(+1));
[name='7. Aggregate production function']
exp(N)=exp(s)*(exp(y)/exp(A))^(1/(1-alpha));
[name='8. LOM price dispersion']
exp(s) = (1-theta)*exp(p_star)^(-epsilon/(1-alpha))
        +theta*exp(pi(-1))^((-epsilon*var_rho)/(1-alpha))*exp(pi)^(epsilon/(1-alpha))*exp(s(-1));
[name='9. Monetary policy rule; reflects FN69']
(1+exp(i))/(1+i_bar)=((1+exp(i(-1)))/(1+i_bar))^rho_i*((exp(pi)/Pi_bar)^(phi_pi)*(exp(y)/Y_bar)^(phi_y))^(1-rho_i)*exp(v);
[name='10. Definition real marginal costs']
exp(MC_real)=1/(1-alpha)*exp(w)*exp(A)^(1/(alpha-1))*exp(y)^(alpha/(1-alpha));
[name='11. Definition real interest rate']
exp(real_interest)=(1+exp(i))/(exp(pi(+1)));
[name='12. Define utility, do not log it as it can be negative; this is the log case']
    Utility=y-d_n*exp(zeta)*exp(N)^(1+phi_par)/(1+phi_par)+beta*Utility(+1);
[name='13. Monetary shock']
v = rho_v*v(-1) + e_v;
[name='14. Technology shock']
A = rho_a*A(-1) + e_a;
[name='15. Preference shock']
zeta = rho_zeta*zeta(-1) + e_zeta;
exp(A_tilde)=exp(A)/exp(s);
exp(Average_markup)=1/exp(MC_real);
exp(Marginal_markup)=exp(p_star)/exp(MC_real);
exp(price_adjustment_gap)=1/exp(p_star);
end;

steady_state_model;
Pi_bar = (1+trend_inflation/100)^(1/4); 
v = 0;
A = 1;
zeta=0;
pi=Pi_bar;
i=1/beta*Pi_bar-1;
i_bar=i;
p_star=((1-theta*Pi_bar^((epsilon-1)*(1-var_rho)))/(1-theta))^(1/(1-epsilon));
s=(1-theta)/(1-theta*Pi_bar^((epsilon*(1-var_rho))/(1-alpha)))*p_star^(-epsilon/(1^-alpha));
y=(p_star^(1+(epsilon*alpha)/(1-alpha))*(epsilon/((epsilon-1)*(1-alpha))*((1-beta*theta*Pi_bar^((epsilon-1)*(1-var_rho)))/(1-beta*theta*Pi_bar^(epsilon*(1-var_rho)/(1-alpha))))*d_n*s^phi_par)^(-1))
    ^(((phi_par+1)/(1-alpha)-(1-sigma))^(-1));
N=s*y^(1/(1-alpha));
Y_bar=y;
phi=y^(1-sigma)/(1-theta*beta*Pi_bar^((epsilon-1)*(1-var_rho)));
psi=p_star^(1+epsilon*alpha/(1-alpha))*phi/(epsilon/((epsilon-1)*(1-alpha)));
w=(psi-theta*beta*pi^((-var_rho*epsilon)/(1-alpha))*pi^(epsilon/(1-alpha))*psi)/(A^(-1/(1-alpha))*y^((1/(1-alpha))-sigma));
MC_real=1/(1-alpha)*w*A^(1/(alpha-1))*y^(alpha/(1-alpha));
Average_markup=1/MC_real;
Marginal_markup=p_star/MC_real;
real_interest=(1+i)/pi;
price_adjustment_gap=1/p_star;
A_tilde=A/s;
    Utility=(1-beta)^(-1)*(log(y)-d_n*N^(1+phi_par)/(1+phi_par));
A=log(A);
i=log(i);
p_star=log(p_star);
pi=log(pi);
s=log(s);
y=log(y);
phi=log(phi);
psi=log(psi);
w=log(w);
N=log(N);
MC_real=log(MC_real);
real_interest=log(real_interest);
A_tilde=log(A_tilde);
Average_markup=log(Average_markup);
Marginal_markup=log(Marginal_markup);
price_adjustment_gap=log(price_adjustment_gap);
end;

shocks;          
var e_v; stderr 1;   
var e_a; stderr 0;
var e_zeta; stderr 0;
end;
