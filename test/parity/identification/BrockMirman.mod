// Dynare 7.2's tests/identification/BrockMirman/BrockMirman.mod up to its first identification command; what was changed: SOURCE.md
% Stochastic growth model of Brock and Mirman (1972) with technology shock
% created by Willi Mutschler
% =========================================================================
% Copyright © 2019-2020 Dynare Team
%
% This file is part of Dynare. GPL-3 or later.
% =========================================================================
var
    C        ${C}$ (long_name='consumption')
    K        ${K}$ (long_name='capital')
    A        ${Z}$ (long_name='total factor productivity')
;
varobs C;
varexo
    eps_A    ${\varepsilon_A}$ (long_name='TFP shock')
;
parameters
    alph    ${\alpha}$   (long_name='capital share')
    betta   ${\beta}$    (long_name='discount factor')
    rhoA    ${\rho_A}$   (long_name='persistence TFP')
    sigA    ${\sigma_A}$ (long_name='standard deviation TFP shock')
;
alph  = 0.35;
betta = 0.99;
rhoA  = 0.9;
sigA  = 0.6;
model;
[name='Euler equation']
C^(-1)=alph*betta*C(+1)^(-1)*A(+1)*K^(alph-1);
[name='capital law of motion']
K=A*K(-1)^alph-C;
[name='exogenous TFP process']
log(A)=rhoA*log(A(-1))+sigA*eps_A;
end;
shocks;
    var eps_A = 1;
end;
steady_state_model;
    A = 1;                           % technology level
    K = (alph*betta*A)^(1/(1-alph)); % capital level
    C = A*K^alph-K;                  % consumption level
end;
steady; % compute steady state given the starting values
