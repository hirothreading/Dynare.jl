// Two shock_paths blocks learnt in the same period, one with an integer for learnt_in and one with a date.
//   CASE=1: learnt_in=3 and learnt_in=2002Y;  CASE=2: learnt_in=3 for both.
@#ifndef CASE
@#define CASE = 1
@#endif
var y;
varexo x g;
model;
y = 0.5*y(-1) + 0.2*y(+1) + x + g;
end;
initval;
y = 0; x = 0; g = 0;
end;
steady;
shock_paths(learnt_in=3);
var x; periods 4; values 0.1;
end;
@#if CASE == 1
shock_paths(learnt_in=2002Y);
@#else
shock_paths(learnt_in=3);
@#endif
var g; periods 5; values 0.2;
end;
perfect_foresight_with_expectation_errors_setup(periods=10, first_simulation_period=2000Y);
perfect_foresight_with_expectation_errors_solver;
verbatim;
fprintf('CHECK CASE @{CASE}: status %d; x in period 4: %g; g in period 5: %g\n', oo_.deterministic_simulation.status, oo_.exo_simul(5, 1), oo_.exo_simul(6, 2));
end;
