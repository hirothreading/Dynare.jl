// Reduced copy of test/models/DSGE_mod/Guerrieri_Iacoviello_2015/Guerrieri_Iacoviello_2015_rbc.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var
  a        $A$            (long_name='technology')
  c        $C$            (long_name='consumption')
  iv       $I$            (long_name='investment')
  k        $K$            (long_name='capital')
  lam      $\lambda$      (long_name='Lagrange multiplier on investment constraint')  
  chat     ${\hat{c}}$    (long_name='consumption (percent dev from ss)')
  ivhat    ${\hat{i}}$    (long_name='investment (percent dev from ss)')
  khat     ${\hat{k}}$    (long_name='capital (percent dev from ss)')  
;

varexo
  epsi     $\epsi$        (long_name='negative TFP shock')
;

parameters
  ALPHA    $\alpha$       (long_name='bias towards capital in production')
  DELTA    $\delta$       (long_name='depreciation rate')
  BETA     $\beta$        (long_name='discount factor')
  GAMMA    $\gamma$       (long_name='risk aversion')
  RHO      $\rho$         (long_name='persistence technology')
  PHI      $\phi$         (long_name='fraction parameter for lower bound on investment')
;

ALPHA = 0.33;

DELTA = 0.1;

BETA  = 0.96;

GAMMA = 2;

RHO   = 0.9;

PHI   = 0.975;

model;
[name='consumption Euler equation, eq. (11), eq. (A.1)']
c^(-GAMMA) - lam = BETA*( c(+1)^(-GAMMA)*(1-DELTA+ALPHA*a(+1)*k^(ALPHA-1)) -(1-DELTA)*lam(+1) ); 
[name='resource constraint, eq. (7)']
c + iv = a*k(-1)^(ALPHA);
[name='capital accumulation, eq. (8)']
k = (1-DELTA)*k(-1) + iv;
[name='law of motion for technology, eq. (10)']
log(a) = RHO*log(a(-1)) + epsi;
[name='reporting: investment percent deviation from steady-state']
ivhat = 100*(iv/steady_state(iv)-1);
[name='reporting: consumption percent deviation from steady-state']
chat = 100*(c/steady_state(c)-1);
[name='reporting: capital percent deviation from steady-state']
khat = 100*(k/steady_state(k)-1);
[name='investment constraint',relax='irr']
lam = 0;
[name='investment constraint',bind='irr']
iv = PHI*steady_state(iv);
end;

steady_state_model;
a   = 1;
k   = ((1/BETA-1+DELTA)/ALPHA)^(1/(ALPHA-1));
c   = -DELTA*k + k^ALPHA;
iv  = DELTA*k;
lam = 0;
khat  = 0;
ivhat = 0;
chat  = 0;
end;
