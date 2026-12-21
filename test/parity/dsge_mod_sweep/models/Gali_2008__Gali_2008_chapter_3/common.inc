// Reduced copy of test/models/DSGE_mod/Gali_2008/Gali_2008_chapter_3.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var pi ${\pi}$ (long_name='inflation')
    y_gap ${\tilde y}$ (long_name='output gap')
    y_nat ${y^{nat}}$ (long_name='natural output')      
    y ${y}$ (long_name='output')
    r_nat ${r^{nat}}$ (long_name='natural interest rate')
    r_real ${r^r}$ (long_name='//real interest rate')     
    i ${i}$ (long_name='nominal interest rate')
    n ${n}$ (long_name='hours worked')
    m_real ${m-p}$ (long_name='real money stock')
    m_growth_ann ${\Delta m}$ (long_name='money growth annualized')
        nu ${\nu}$ (long_name='AR(1) monetary policy shock process')    
    a  ${a}$ (long_name='AR(1) technology shock process')
    r_real_ann ${r^{r,ann}}$ (long_name='annualized real interest rate')
    i_ann ${i^{ann}}$ (long_name='annualized nominal interest rate')
    r_nat_ann ${r^{nat,ann}}$ (long_name='annualized natural interest rate')
    pi_ann ${\pi^{ann}}$ (long_name='annualized inflation rate')
    ;

varexo eps_a ${\varepsilon_a}$   (long_name='technology shock')
                eps_nu ${\varepsilon_\nu}$   (long_name='monetary policy shock')
       ;

parameters alppha ${\alppha}$ (long_name='capital share')
    betta ${\beta}$ (long_name='discount factor')
    rho_a ${\rho_a}$ (long_name='autocorrelation technology shock')
        rho_nu ${\rho_{\nu}}$ (long_name='autocorrelation monetary policy shock')
    siggma ${\sigma}$ (long_name='log utility')
    phi ${\phi}$ (long_name='unitary Frisch elasticity')
    phi_pi ${\phi_{\pi}}$ (long_name='inflation feedback Taylor Rule')
    phi_y ${\phi_{y}}$ (long_name='output feedback Taylor Rule')
    eta ${\eta}$ (long_name='semi-elasticity of money demand')
    epsilon ${\epsilon}$ (long_name='demand elasticity')
    theta ${\theta}$ (long_name='Calvo parameter')
    ;

siggma = 1;

phi=1;

phi_pi = 1.5;

phi_y  = .5/4;

theta=2/3;

rho_nu =0.5;

rho_a  = 0.9;

betta = 0.99;

eta  =4;

alppha=1/3;

epsilon=6;

model(linear); 

#Omega=(1-alppha)/(1-alppha+alppha*epsilon);  
#psi_n_ya=(1+phi)/(siggma*(1-alppha)+phi+alppha); 
#lambda=(1-theta)*(1-betta*theta)/theta*Omega; 
#kappa=lambda*(siggma+(phi+alppha)/(1-alppha));  

pi=betta*pi(+1)+kappa*y_gap;

y_gap=-1/siggma*(i-pi(+1)-r_nat)+y_gap(+1);

i=phi_pi*pi+phi_y*y_gap+nu;

r_nat=siggma*psi_n_ya*(a(+1)-a);

r_real=i-pi(+1);

y_nat=psi_n_ya*a;

y_gap=y-y_nat;

    nu=rho_nu*nu(-1)+eps_nu;

a=rho_a*a(-1)+eps_a;

y=a+(1-alppha)*n;

m_growth_ann=4*(y-y(-1)-eta*(i-i(-1))+pi);

m_real=y-eta*i;

i_ann=4*i;

r_real_ann=4*r_real;

r_nat_ann=4*r_nat;

pi_ann=4*pi;
end;

shocks;
        var eps_nu = 0.25^2; 
end;
