// Every prior shape with default and non-default third and fourth parameters (README.md).
// name, initial value, lower bound, upper bound, shape, mean, standard deviation, p3, p4
@#include "pb_model.inc"

estimated_params;
stderr e, , , , INV_GAMMA_PDF, 0.5, 0.2, 0.1;
stderr u, , 0.2, 3, INV_GAMMA2_PDF, 0.5, 0.2, 0.1;
stderr v, , , , GAMMA_PDF, 0.5, 0.2, 0.1;
corr e, u, 0.1, , , BETA_PDF, 0, 0.3, -1, 1;
corr e, v, , , , NORMAL_PDF, 0, 0.3;
corr u, v, , -3, 0.9, UNIFORM_PDF, , , -2, 2;
b1, , , , BETA_PDF, 0.6, 0.1;
b2, , -0.5, 0.95, BETA_PDF, 0.2, 0.3, -1, 1;
b3, , , , BETA_PDF, 1.5, 0.2, 1, 3;
b4, , , , BETA_PDF, 0.5, 0.1, , 2;
b5, , , , BETA_PDF, 0.5, 0.45;
b6, , , , BETA_PDF, 0.2, 0.2;
b7, , , , BETA_PDF, 0, 1/sqrt(3), -1, 1;
g1, , , , GAMMA_PDF, 0.5, 0.1;
g2, , 1.2, 4, GAMMA_PDF, 2, 0.5, 1;
g3, , , , GAMMA_PDF, 0.5, 0.2, -1;
g4, , , , GAMMA_PDF, 2, 0.5, 1, 5;
g5, , , , GAMMA_PDF, 0.5, 0.7;
g6, , , , GAMMA_PDF, 1.5, 0.7, 1;
g7, , , , GAMMA_PDF, 0.5, 0.5;
n1, , , , NORMAL_PDF, 0, 1;
n2, , , , NORMAL_PDF, 0.5, 0.4, 0, 1;
n3, , , , NORMAL_PDF, 1, 0.5, 0;
n4, , , , NORMAL_PDF, 1, 0.5, , 1.5;
i1, , , , INV_GAMMA_PDF, 0.1, 2;
i2, , , , INV_GAMMA_PDF, 0.1, inf;
i3, , , , INV_GAMMA_PDF, 0.5, 0.2, 0.1;
i4, , , , INV_GAMMA_PDF, 0.5, 0.2, -0.5;
i5, , , , INV_GAMMA_PDF, 1, 0.04;
i6, , , , INV_GAMMA_PDF, 1.5, 0.04, 0.5;
i7, , , , INV_GAMMA_PDF, 0.5, 0.2, 0.1, 4;
i8, , , , INV_GAMMA_PDF, 1, 0.01;
i9, , , , INV_GAMMA_PDF, 0.5, inf, 0.2;
u1, , , , UNIFORM_PDF, 0.5, 0.1;
u2, , , , UNIFORM_PDF, , , -1, 2;
u3, , , , UNIFORM_PDF, 0.5, 0.1, 0;
j1, , , , INV_GAMMA2_PDF, 0.5, 0.2;
j2, , , , INV_GAMMA2_PDF, 0.5, 0.2, 0.1;
j3, , , , INV_GAMMA2_PDF, 0.5, 0.2, -0.5;
j4, , , , INV_GAMMA2_PDF, 0.5, inf, 0.1, 3;
w1, , , , WEIBULL_PDF, 1, 0.5;
w2, , , , WEIBULL_PDF, 2, 0.5, 1;
w3, , , , WEIBULL_PDF, 1, 1;
w4, , , , WEIBULL_PDF, 0.5, 0.7;
w5, , , , WEIBULL_PDF, 2, 0.5, 1, 4;
w6, , , , WEIBULL_PDF, 2, 1, 1;
end;

estimated_params_init;
corr v, e, 0.2;
stderr e, 0.4;
end;

estimated_params_bounds;
corr e, v, -3, 0.5;
stderr v, 0, 2;
end;
