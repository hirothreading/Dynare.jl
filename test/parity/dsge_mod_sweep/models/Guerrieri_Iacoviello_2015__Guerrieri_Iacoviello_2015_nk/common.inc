// Reduced copy of test/models/DSGE_mod/Guerrieri_Iacoviello_2015/Guerrieri_Iacoviello_2015_nk.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var
  bet        ${\beta}$              (long_name='time-varying discount factor')
  c          ${C}$                  (long_name='consumption')
  y          ${Y}$                  (long_name='output')
  l          ${L}$                  (long_name='labor')
  w          ${w}$                  (long_name='wage')
  mc         ${mc}$                 (long_name='marginal cost')  
  r          ${R}$                  (long_name='nominal interest rate')
  g          ${G}$                  (long_name='government spending')
  pie        ${\Pi}$                (long_name='inflation')
  pie_star   ${\Pi^*}$              (long_name='reset price')
  x1         ${x1}$                 (long_name='aux. sum 1 recursive price setting')
  x2         ${x2}$                 (long_name='aux. sum 1 recursive price setting')
  v          ${v}$                  (long_name='price dispersion')
  pie_an     ${\pi^{ann}}$          (long_name='annualized inflation (in percentage point deviation from steady-state)')
  r_an       ${R^{ann}}$            (long_name='annualized nominal interest rate (in level percent deviation from ZLB)')
  yhat       ${\hat{y}}$            (long_name='output (in percentage deviation from steady-state)')
;

varexo
  epsi       ${\epsilon}$           (long_name='discount factor shock')
;

parameters
  BETA       ${\beta}$              (long_name='steady-state discount factor')
  THETA      ${\theta}$             (long_name='Calvo parameter')
  PHI_Y      ${\phi_y}$             (long_name='response to output, Mon. Pol. Rule')
  PHI_PI     ${\phi_\pi}$           (long_name='response to inflation, Mon. Pol. Rule')
  RHO        ${\rho}$               (long_name='persistence of discount rate shock')
  EPSILON    ${\varepsilon}$        (long_name='elasticity of substitution across goods')
  G_Y        ${s_g}$                (long_name='steady-state ratio of G/Y')
  PI         ${\Pi}$                (long_name='steady-state inflation')
  PHI        ${\phi}$               (long_name='labor supply elasticity')
  PSI        ${\psi}$               (long_name='utility weight leisure (endogenous)')
  ZLB        ${ZLB}$                (long_name='value of zero lower bound')
;

BETA    = 0.994;

THETA   = 0.90;

PHI_Y   = 0.25;

PHI_PI  = 2.5;

RHO     = 0.8;

EPSILON = 6;

G_Y     = 0.20;

PI      = 1.005;

PHI     = 1;

ZLB     = 1;

model;
[name='(A.2): consumption Euler equation']
c^(-1) = bet*c(+1)^(-1)*r/pie(+1);
[name='(A.3): marginal costs / labor demand']
mc = w;
[name='(A.4): labor supply']
w = PSI*l^PHI*c;
[name='(A.5): optimal price setting']
EPSILON*x1 = (EPSILON-1)*x2;
[name='(A.6): optimal price setting auxiliary recursion 1']
x1 = mc*y/c + THETA*bet*pie(+1)^EPSILON*x1(+1);
[name='(A.7): optimal price setting auxiliary recursion 2']
x2/pie_star = y/c + THETA*bet*pie(+1)^(EPSILON-1)*x2(+1)/pie_star(+1);
[name='(A.8): monetary policy rule',relax='zlb']
r = steady_state(r)*(pie/PI)^PHI_PI*(y/steady_state(y))^PHI_Y;
[name='(A.8): monetary policy rule',bind='zlb']
r = ZLB;
[name='(A.10): government spending']
g = G_Y*y;
[name='(A.11): law of motion for optimal reset price']
1 = THETA*pie^(EPSILON-1) + (1-THETA)*pie_star^(1-EPSILON);
[name='(A.12): law of motion for price dispersion']
v = THETA*pie^EPSILON*v(-1) + (1-THETA)*pie_star^(-EPSILON);
[name='(A.13): aggregate demand']
y = c + g;
[name='(A.14): aggregate supply']
y = l/v;
[name='(A.15): law of motion discount factor']
log(bet) = (1-RHO)*log(BETA) + RHO*log(bet(-1)) + epsi;
[name='reporting: annualized nominal interest rate (in level percent deviation from ZLB)']
r_an = 400*(r-ZLB);
[name='reporting: reporting: annualized inflation (in percentage point deviation from steady-state)']
pie_an = 400*(pie-steady_state(pie));
[name='reporting: output (in percentage deviation from steady-state)']
yhat = 100*(y/steady_state(y)-1);
end;

steady_state_model;
bet = BETA;
pie = PI;
pie_star = ((1-THETA*pie^(EPSILON-1))/(1-THETA))^(1/(1-EPSILON));
mc = (EPSILON-1)/EPSILON * pie_star * (1-bet*THETA*pie^EPSILON) / (1-bet*THETA*pie^(EPSILON-1)) ;
v = (1-THETA)*pie_star^(-EPSILON)/(1-THETA*pie^EPSILON);
r = pie/BETA;
w = mc;
y_c = 1/(1-G_Y);
x2 = pie_star*y_c / (1-THETA*bet*pie^(EPSILON-1));
x1 = (EPSILON-1)/EPSILON*x2;

y = 1;
l = v*y;
c = (1-G_Y)*y;
g = G_Y*y;
PSI = w/(l^PHI*c); 
r_an = 400*(r-ZLB);
pie_an = 0;
yhat = 0;
end;
