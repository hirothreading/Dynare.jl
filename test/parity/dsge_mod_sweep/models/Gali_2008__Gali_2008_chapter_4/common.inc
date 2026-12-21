// Reduced copy of test/models/DSGE_mod/Gali_2008/Gali_2008_chapter_4.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var pi          ${\pi}$                 (long_name='inflation')
    y_gap       ${\tilde y}$            (long_name='output gap')
    y_nat       ${y^{nat}}$             (long_name='natural output')      
    y           ${y}$                   (long_name='output')
    yhat        ${\hat y}$              (long_name='output deviation from steady state')
    r_nat       ${r^{nat}}$             (long_name='natural interest rate')
    r_real      ${r^r}$                 (long_name='real interest rate')     
    i           ${i}$                   (long_name='nominal interest rate')
    n           ${n}$                   (long_name='hours worked')
    m_real      ${m-p}$                 (long_name='real money stock')
    m_growth_ann ${\Delta m}$           (long_name='money growth annualized')
        money_growth  ${\Delta m_q}$      (long_name='money growth')
        zeta          ${\zeta}$           (long_name='level of money demand shock')
		Delta_zeta    ${\Delta \zeta}$    (long_name='Difference of money demand shock')
    a           ${a}$                   (long_name='AR(1) technology shock process')
    r_real_ann  ${r^{r,ann}}$           (long_name='annualized real interest rate')
    i_ann       ${i^{ann}}$             (long_name='annualized nominal interest rate')
    r_nat_ann   ${r^{nat,ann}}$         (long_name='annualized natural interest rate')
    pi_ann      ${\pi^{ann}}$           (long_name='annualized inflation rate')
    z           ${z}$                   (long_name='AR(1) preference shock process')
;

varexo  eps_a       ${\varepsilon_a}$       (long_name='technology shock')
            eps_zeta       ${\varepsilon_\zeta}$   (long_name='money demand shock innovation')
        eps_z       ${\varepsilon_z}$   (long_name='preference shock innovation')
       ;

parameters alppha       ${\alppha}$     (long_name='capital share')
    betta               ${\beta}$       (long_name='discount factor')
    rho_a               ${\rho_a}$      (long_name='autocorrelation technology shock')
        rho_zeta        ${\rho_{\zeta}}$ (long_name='autocorrelation monetary demand shock')
		sigma_zeta      ${\sigma_{\zeta}}$ (long_name='inverse EIS monetary demand shock')
    rho_z               ${\rho_{z}}$    (long_name='autocorrelation monetary demand shock')
    siggma              ${\sigma}$      (long_name='inverse EIS')
    varphi              ${\varphi}$     (long_name='inverse Frisch elasticity')
    phi_pi              ${\phi_{\pi}}$  (long_name='inflation feedback Taylor Rule')
    phi_y               ${\phi_{y}}$    (long_name='output feedback Taylor Rule')
    eta                 ${\eta}$        (long_name='semi-elasticity of money demand')
    epsilon             ${\epsilon}$    (long_name='demand elasticity')
    theta               ${\theta}$      (long_name='Calvo parameter')
	rho                 ${\rho}$        (long_name='interest rate parameter')
    ;

siggma = 1;

varphi=1;

phi_pi = 1.5;

phi_y  = 0.125;

theta=2/3;

rho_zeta=0.6;

sigma_zeta=0.63;

rho_z=0.5;

rho_a  = 0.9;

betta = 0.99;

eta  = 4;

alppha=1/3;

epsilon=6;

rho = -log(betta);

model(linear); 

#Omega=(1-alppha)/(1-alppha+alppha*epsilon);        
#psi_n_ya=(1+varphi)/(siggma*(1-alppha)+varphi+alppha);   
#lambda=(1-theta)*(1-betta*theta)/theta*Omega;      
#kappa=lambda*(siggma+(varphi+alppha)/(1-alppha));     
[name='New Keynesian Phillips Curve eq. (22)']
pi=betta*pi(+1)+kappa*y_gap;
[name='Dynamic IS Curve eq. (23)']
y_gap=-1/siggma*(i-pi(+1)-r_nat)+y_gap(+1);
[name='Definition natural rate of interest eq. (24)']
r_nat=-siggma*psi_n_ya*(1-rho_a)*a+(1-rho_z)*z;
[name='Definition real interest rate']
r_real=i-pi(+1);
[name='Definition natural output, eq. (20)']
y_nat=psi_n_ya*a;
[name='Definition output gap']
y_gap=y-y_nat;
[name='TFP shock']
a=rho_a*a(-1)+eps_a;
[name='Production function (eq. 14)']
y=a+(1-alppha)*n;
[name='Preference shock, p. 54']
z     = rho_z*z(-1) + eps_z;
[name='Money growth (derived from eq. (4))']
m_growth_ann=4*(y-y(-1)-eta*(i-i(-1))+pi);
    [name='Real money demand, (p. 114)']
    m_real=y-eta*i - zeta;
    [name='definition nominal money growth']
    money_growth=m_real-m_real(-1)+pi;
    [name='0 exogenous money growth (p. 114)']
    money_growth=0;
    [name='Definition of first difference of money demand shock']
	Delta_zeta = zeta -zeta(-1);
    [name='exogenous process for money demand shock']
	Delta_zeta = rho_zeta*Delta_zeta(-1)+sigma_zeta*eps_zeta;
[name='Annualized nominal interest rate']
i_ann=4*i;
[name='Annualized real interest rate']
r_real_ann=4*r_real;
[name='Annualized natural interest rate']
r_nat_ann=4*r_nat;
[name='Annualized inflation']
pi_ann=4*pi;
[name='Output deviation from steady state']
yhat=y-steady_state(y);
end;

shocks;
        var eps_a  = 1^2; 
        var eps_zeta  = 1^2;        
    end;
