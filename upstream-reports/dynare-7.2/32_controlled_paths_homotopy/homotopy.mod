// perfect_foresight_controlled_paths beside a shock on another variable, with a homotopy that stops at 80% of the shocks.
// CASE=1: default first step (the first step that succeeds is the last one); CASE=2: smaller steps; CASE=3: no homotopy.
@#ifndef CASE
@#define CASE = 1
@#endif
var c k y;
varexo x e_y;
parameters alph gam delt bet aa;
alph = 0.5; gam = 0.5; delt = 0.02; bet = 0.05; aa = 0.5;
model;
c + k - aa*x*k(-1)^alph - (1-delt)*k(-1);
c^(-gam) - (1+bet)^(-1)*(aa*alph*x(+1)*k^(alph-1) + 1 - delt)*c(+1)^(-gam);
y = k(-1)*0.1 + e_y;
end;
initval;
x = 1; e_y = 0;
k = ((delt+bet)/(1.0*aa*alph))^(1/(alph-1));
c = aa*k^alph - delt*k;
y = k*0.1;
end;
steady;
perfect_foresight_controlled_paths;
exogenize c; periods 2; values 1.6; endogenize x;
end;
shocks;
var e_y; periods 2; values 0.3;
end;
perfect_foresight_setup(periods=20);
@#if CASE == 1
perfect_foresight_solver(homotopy_max_completion_share=0.8, homotopy_linearization_fallback);
@#endif
@#if CASE == 2
perfect_foresight_solver(homotopy_max_completion_share=0.8, homotopy_linearization_fallback, homotopy_initial_step_size=0.4);
@#endif
@#if CASE == 3
perfect_foresight_solver;
@#endif
verbatim;
i = strcmp(M_.exo_names, 'e_y'); j = strcmp(M_.endo_names, 'y');
fprintf('CHECK CASE @{CASE}: status %d; e_y in period 2: %.6f; y in period 2: %.6f; c in period 2: %.6f\n', ...
        oo_.deterministic_simulation.status, oo_.exo_simul(3, i), oo_.endo_simul(j, 3), oo_.endo_simul(strcmp(M_.endo_names, 'c'), 3));
end;
