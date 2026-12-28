/*
 * Test functionality of model_info on a more complex model with many leads and lags/states.
 * Prevents regression where loop over states did lead to index overflow of block indices.
 */
/*
 * Copyright © 2010-2026 Dynare Team
 *
 * This file is part of Dynare.
 *
 * Dynare is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Dynare is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with Dynare.  If not, see <https://www.gnu.org/licenses/>.
 */
var C_H L_H N_H A_H K_H Z_H X_H LAMBDA_H S_H NX_H Y_H;
varexo E_H;
parameters beta_H alpha_H eta_H mu_H gamma_H theta_H nu_H sigma_H delta_H phi_H psi_H rho_H_H;
var C_F L_F N_F A_F K_F Z_F X_F LAMBDA_F S_F NX_F Y_F;
varexo E_F;
parameters beta_F alpha_F eta_F mu_F gamma_F theta_F nu_F sigma_F delta_F phi_F psi_F rho_F_F;
// Lagrange multiplier of aggregate constraint
var LGM;
parameters rho_H_F rho_F_H;
model(block);
Y_H = ((LAMBDA_H*K_H(-4)^theta_H*N_H^(1-theta_H))^(-nu_H) + sigma_H*Z_H(-1)^(-nu_H))^(-1/nu_H);
K_H = (1-delta_H)*K_H(-1) + S_H;
X_H =
          + phi_H*S_H(-3)
          + phi_H*S_H(-2)
          + phi_H*S_H(-1)
          + phi_H*S_H(0)
;
A_H = (1-eta_H)*A_H(-1) + N_H;
L_H = 1 - alpha_H*N_H - (1-alpha_H)*eta_H*A_H(-1);
// Utility multiplied by gamma
# U_H = (C_H^mu_H*L_H^(1-mu_H))^gamma_H;
// FOC with respect to consumption
psi_H*mu_H/C_H*U_H = LGM;
// FOC with respect to labor
// NOTE: this condition is only valid for alpha = 1
psi_H*(1-mu_H)/L_H*U_H*(-alpha_H) = - LGM * (1-theta_H)/N_H*(LAMBDA_H*K_H(-4)^theta_H*N_H^(1-theta_H))^(-nu_H)*Y_H^(1+nu_H);
// FOC with respect to capital
 +beta_H^0*LGM(+0)*phi_H
 +beta_H^1*LGM(+1)*phi_H
 +beta_H^2*LGM(+2)*phi_H
 +beta_H^3*LGM(+3)*phi_H
 -beta_H^1*LGM(+1)*phi_H*(1-delta_H)
 -beta_H^2*LGM(+2)*phi_H*(1-delta_H)
 -beta_H^3*LGM(+3)*phi_H*(1-delta_H)
 -beta_H^4*LGM(+4)*phi_H*(1-delta_H)
 = beta_H^4*LGM(+4)*theta_H/K_H*(LAMBDA_H(+4)*K_H^theta_H*N_H(+4)^(1-theta_H))^(-nu_H)*Y_H(+4)^(1+nu_H);
// FOC with respect to stock of inventories
 LGM=beta_H*LGM(+1)*(1+sigma_H*Z_H^(-nu_H-1)*Y_H(+1)^(1+nu_H));
// Shock process
 (LAMBDA_H-1) = rho_H_H*(LAMBDA_H(-1)-1) + rho_H_F*(LAMBDA_F(-1)-1) + E_H;
NX_H = (Y_H - (C_H + X_H + Z_H - Z_H(-1)))/Y_H;
Y_F = ((LAMBDA_F*K_F(-4)^theta_F*N_F^(1-theta_F))^(-nu_F) + sigma_F*Z_F(-1)^(-nu_F))^(-1/nu_F);
K_F = (1-delta_F)*K_F(-1) + S_F;
X_F =
          + phi_F*S_F(-3)
          + phi_F*S_F(-2)
          + phi_F*S_F(-1)
          + phi_F*S_F(0)
;
A_F = (1-eta_F)*A_F(-1) + N_F;
L_F = 1 - alpha_F*N_F - (1-alpha_F)*eta_F*A_F(-1);
// Utility multiplied by gamma
# U_F = (C_F^mu_F*L_F^(1-mu_F))^gamma_F;
// FOC with respect to consumption
psi_F*mu_F/C_F*U_F = LGM;
// FOC with respect to labor
// NOTE: this condition is only valid for alpha = 1
psi_F*(1-mu_F)/L_F*U_F*(-alpha_F) = - LGM * (1-theta_F)/N_F*(LAMBDA_F*K_F(-4)^theta_F*N_F^(1-theta_F))^(-nu_F)*Y_F^(1+nu_F);
// FOC with respect to capital
 +beta_F^0*LGM(+0)*phi_F
 +beta_F^1*LGM(+1)*phi_F
 +beta_F^2*LGM(+2)*phi_F
 +beta_F^3*LGM(+3)*phi_F
 -beta_F^1*LGM(+1)*phi_F*(1-delta_F)
 -beta_F^2*LGM(+2)*phi_F*(1-delta_F)
 -beta_F^3*LGM(+3)*phi_F*(1-delta_F)
 -beta_F^4*LGM(+4)*phi_F*(1-delta_F)
 = beta_F^4*LGM(+4)*theta_F/K_F*(LAMBDA_F(+4)*K_F^theta_F*N_F(+4)^(1-theta_F))^(-nu_F)*Y_F(+4)^(1+nu_F);
// FOC with respect to stock of inventories
 LGM=beta_F*LGM(+1)*(1+sigma_F*Z_F^(-nu_F-1)*Y_F(+1)^(1+nu_F));
// Shock process
 (LAMBDA_F-1) = rho_F_F*(LAMBDA_F(-1)-1) + rho_F_H*(LAMBDA_H(-1)-1) + E_F;
NX_F = (Y_F - (C_F + X_F + Z_F - Z_F(-1)))/Y_F;
// World ressource constraint
  +C_H + X_H + Z_H - Z_H(-1)
  +C_F + X_F + Z_F - Z_F(-1)
    =
  +Y_H
  +Y_F
    ;
end;
beta_H = 0.99;
mu_H = 0.34;
gamma_H = -1.0;
alpha_H = 1;
eta_H = 0.5; // Irrelevant when alpha=1
theta_H = 0.36;
nu_H = 3;
sigma_H = 0.01;
delta_H = 0.025;
phi_H = 1/4;
psi_H = 0.5;
beta_F = 0.99;
mu_F = 0.34;
gamma_F = -1.0;
alpha_F = 1;
eta_F = 0.5; // Irrelevant when alpha=1
theta_F = 0.36;
nu_F = 3;
sigma_F = 0.01;
delta_F = 0.025;
phi_F = 1/4;
psi_F = 0.5;
rho_H_H = 0.906;
rho_F_F = 0.906;
rho_H_F = 0.088;
rho_F_H = 0.088;
initval;
LAMBDA_H = 1;
NX_H = 0;
Z_H = 1;
A_H = 1;
L_H = 0.5;
N_H = 0.5;
Y_H = 1;
K_H = 1;
C_H = 1;
S_H = 1;
X_H = 1;
E_H = 0;
LAMBDA_F = 1;
NX_F = 0;
Z_F = 1;
A_F = 1;
L_F = 0.5;
N_F = 0.5;
Y_F = 1;
K_F = 1;
C_F = 1;
S_F = 1;
X_F = 1;
E_F = 0;
LGM = 1;
end;
shocks;
var E_H; stderr 0.00852;
var E_F; stderr 0.00852;
corr E_H, E_F = 0.258;
end;
