// Reduced copy of test/models/DSGE_mod/Gali_2015/Gali_2015_chapter_5_discretion_ZLB.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var pi          ${\pi}$         (long_name='inflation')
    x           ${x}$           (long_name='welfare-relevant output gap')
    i           ${i}$           (long_name='nominal interest rate')
    r_nat_ann   ${r^{nat,ann}}$ (long_name='annualized natural interest rate')
    pi_ann      ${\pi^{ann}}$   (long_name='annualized inflation rate')
    p           ${p}$           (long_name='price level')
    xi_2        ${\xi_2}$       (long_name='Langrange multiplier')
    i_ann       ${i^{ann}}$     (long_name='annualized nominal interest rate')  
    i_taylor    ${i^{Taylor}}$  (long_name='nominal interest rate Taylor rule')  
    ;

varexo r_nat ${r^n}$   (long_name='natural rate of interest')
        ZLB_indicator   ${ZLB\_IND}$ (long_name='ZLB Indicator');

parameters alppha   ${\alppha}$         (long_name='capital share')
        betta       ${\beta}$           (long_name='discount factor')
        siggma      ${\sigma}$          (long_name='log utility')
        varphi      ${\varphi}$         (long_name='unitary Frisch elasticity')
        epsilon     ${\epsilon}$        (long_name='demand elasticity')
        theta       ${\theta}$          (long_name='Calvo parameter')
        phi_pi      ${\phi_\pi}$        (long_name='Taylor rule inflation feedback')
    ;

siggma = 1;

varphi=5;

theta=3/4;

betta  = 0.99;

alppha = 1/4;

epsilon= 9;

phi_pi=1.5;

model; 
#Omega=(1-alppha)/(1-alppha+alppha*epsilon);         
#lambda=(1-theta)*(1-betta*theta)/theta*Omega;       
#kappa=lambda*(siggma+(varphi+alppha)/(1-alppha));   
#vartheta=kappa/epsilon;                             
[name='New Keynesian Phillips Curve eq. (29)']
pi=betta*pi(+1)+kappa*x;
[name='Dynamic IS Curve eq. (30)']
x=x(+1)-1/siggma*(i*ZLB_indicator+(1-ZLB_indicator)*i_taylor-pi(+1)-r_nat);
[name='FOC, eq. (33)']
vartheta*x=-kappa*pi-xi_2;
[name='FOC w.r.t. to i',mcp='i>0']
xi_2*1/siggma=0;
[name='Taylor rule']
i_taylor=1+phi_pi*pi;
[name='Annualized natural interest rate']
r_nat_ann=4*r_nat;
[name='Annualized inflation']
pi_ann=4*pi;
[name='Definition price level']
pi=p-p(-1);
[name='Annualized nominal interest rate']
i_ann=4*max(i*ZLB_indicator+(1-ZLB_indicator)*i_taylor,0);
end;

initval;
r_nat=1;
i=1;
i_taylor=1;
i_ann=4*i;
r_nat_ann=4*r_nat;
ZLB_indicator=0;
end;
