// Reduced copy of test/models/DSGE_mod/GarciaCicco_et_al_2010/GarciaCicco_et_al_2010.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var c       $c$ 
    k       $k$ 
    a       $a$ 
    h       $h$ 
    d       $d$ 
    y       $y$ 
    invest  $i$  
    tb      $tb$ 
    mu_c    ${MU_C}$ 
    tb_y    ${\frac{TB}{Y}}$ 
    g_y     ${\Delta Y}$
    g_c     ${\Delta C}$
    g_invest ${\Delta I}$
    g       ${g}$
    r       ${r}$
    mu      ${\mu}$
    nu      ${\nu}$
    s       ${s}$
;

predetermined_variables k d;

parameters beta     ${\beta}$ 
        gamma       ${\gamma}$ 
        delta       ${\delta}$
        alpha       ${\alpha}$
        psi         ${\psi}$
        omega       ${\omega}$
        theta       ${\theta}$
        phi         ${\phi}$
        dbar        ${\bar d}$
        gbar        ${\bar g}$
        rho_a       ${\rho_a}$
        rho_g       ${\rho_g}$
        rho_nu      ${\rho_\nu}$
        rho_mu      ${\rho_\mu}$
        rho_s       ${\rho_s}$
        s_share     ${sshare}$
        S           ${S}$
;

varexo eps_a ${\varepsilon_a}$
        eps_g ${\varepsilon_g}$ 
        eps_nu ${\varepsilon_\nu}$
        eps_mu ${\varepsilon_\mu}$
        eps_s ${\varepsilon_s}$
;

gbar  = 1.009890776104921;

rho_g = 0.323027844166870;

rho_a = 0.864571930755821;

phi   = 4.810804146604144;

rho_nu =    0.850328786147732;

rho_s  = 0.205034667802314;

rho_mu = 0.906802888826967;

gamma = 2;

delta = 1.03^4-1;

alpha = 0.32;

omega = 1.6;

theta = 1.4*omega;

beta = 0.98^4;

dbar = 0.007;

psi = 2.867166241970346;

s_share = 0.10;

model;
#RSTAR = 1/beta * gbar^gamma; 

r = RSTAR + psi*(exp(d-dbar) - 1)+exp(mu-1)-1;

mu_c = nu * (c - theta/omega*h^omega)^(-gamma);

    y= log(tb) + c + s + invest + phi/2 * (k(+1)/k*g -gbar)^2*k;

log(tb)= d - d(+1)*g/r;

y= a*k^alpha*(g*h)^(1-alpha);

invest= k(+1)*g - (1-delta) *k;

mu_c= beta/g^gamma*r*mu_c(+1);

theta*h^(omega-1)=(1-alpha)*a*g^(1-alpha)*(k/h)^alpha;

mu_c*(1+phi*(k(+1)/k*g-gbar))= beta/g^gamma*mu_c(+1)*(1-delta+alpha*a(+1)*(g(+1)*h(+1)/k(+1))^(1-alpha) +phi*k(+2)/k(+1)*g(+1)*(k(+2)/k(+1)*g(+1)-gbar) - phi/2*(k(+2)/k(+1)*g(+1)-gbar)^2);

log(tb_y) = log(tb)/y; 

g_y= y/y(-1)*g(-1);

g_c = c/c(-1)*g(-1);

g_invest = invest/invest(-1)*g(-1);

log(a)=rho_a * log(a(-1))+eps_a; 

log(g/gbar)=rho_g*log(g(-1)/gbar)+eps_g; 

log(nu) =rho_nu * log(nu(-1))+eps_nu;

log(mu)= rho_mu * log(mu(-1))+eps_mu;
    
    log(s/S)= rho_s * log(s(-1)/S) + eps_s;
end;

steady_state_model;
    r   = 1/beta*gbar^gamma; 
    d   = dbar; 
    k_over_gh =((gbar^gamma/beta-1+delta)/alpha)^(1/(alpha-1)); 
    h   = ((1-alpha)*gbar*k_over_gh^alpha/theta)^(1/(omega-1)); 
    k   = k_over_gh*gbar*h; 
    invest = (gbar-1+delta)*k; 
    y   = k^alpha*(h*gbar)^(1-alpha); 
        s = y*s_share;
        S = s;
    c   = (gbar/r-1)*d +y-s-invest; 
    tb  = y - c - s - invest; 
    tb_y = tb /y;
    mu_c = (c - theta/omega*h^omega)^(-gamma); 
    a   = 1; 
    g   = gbar; 
    g_c = g;
    g_invest = g;
    g_y = g;
    nu  = 1;
    mu  = 1;
    tb  = exp(tb);
    tb_y= exp(tb_y);
end;

shocks;
    var eps_a; stderr 0.033055089525252;
    var eps_g; stderr 0.010561526060797;
    var eps_nu; stderr  0.539099453618175;
    var eps_s; stderr   0.018834174505537;
    var eps_mu; stderr  0.057195449717680;
end;
