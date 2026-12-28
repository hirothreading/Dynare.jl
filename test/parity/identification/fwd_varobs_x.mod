// Dynare 7.2's tests/identification/forward_looking/forward_looking_varobs_x.mod up to its first identification command; what was changed: SOURCE.md
% Forward-looking example model from Koop, Pesaran, Smith (2013, JBES)
% created by Willi Mutschler
% =========================================================================
% Copyright © 2020-2022 Dynare Team
%
% This file is part of Dynare. GPL-3 or later.
% =========================================================================
var
  r  ${r}$    (long_name='interest rate')
  x  ${x}$    (long_name='output-gap')
  p  ${\pi}$  (long_name='inflation')
;
varexo
  e_M  ${\varepsilon^M}$  (long_name='monetary policy shock')
  e_D  ${\varepsilon^D}$  (long_name='demand shock')
  e_S  ${\varepsilon^S}$  (long_name='supply shock')
;
parameters
  PSI    ${\psi}$    (long_name='inflation elasticity Taylor rule')
  TAU    ${\tau}$    (long_name='intertemporal elasticity of subsitution')
  BETA   ${\beta}$   (long_name='discount factor')
  KAPPA  ${\kappa}$  (long_name='slope Phillips curve')
;
PSI = 1.1;
TAU = 2;
BETA = 0.9;
KAPPA = 0.6;
model;
[name='Taylor rule']
r = PSI*p + e_M;
[name='New Keynesian IS curve']
x = x(+1) - 1/TAU*(r-p(+1)) + e_D;
[name='New Keynesian Phillips curve']
p = BETA*p(+1) + KAPPA*x + e_S;
end;
shocks;
  var e_M = 1;
  var e_D = 1;
  var e_S = 1;
end;
PSI=1.1;
TAU=2;
BETA=0.9;
KAPPA=0.6;
steady;
estimated_params;
PSI,   1.1, NORMAL_PDF, 1.1, 0.01;
TAU,   2, NORMAL_PDF, 2, 0.01;
BETA,  0.9, NORMAL_PDF, 0.9, 0.01;
KAPPA, 0.6, NORMAL_PDF, 0.6, 0.01;
end;
% with this calibration and just a single observable the identification tests run into several edge case
% due to the fact that the order condition for dMoments fails and
% the minimal system cannot be computed
varobs x;
