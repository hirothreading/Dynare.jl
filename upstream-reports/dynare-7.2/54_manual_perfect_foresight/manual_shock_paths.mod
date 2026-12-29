// What self.g and learnt_in(p).x give in a shock_paths block. CASE=1: perfect foresight; CASE=2: expectation errors;
// CASE=3: perfect_foresight_controlled_paths with stack_solve_algo=8, which the manual doesn't list.
@#ifndef CASE
@#define CASE = 1
@#endif
var y;
varexo x g;
model;
y = 0.5*y(-1) + 0.2*y(+1) + x + g;
end;
initval;
y = 1; x = 0.1; g = 0.2;
end;
steady;
@#if CASE == 1
shock_paths;
var x; periods 2; values self.g;
var g; periods 2; values 0.7;
end;
perfect_foresight_setup(periods=10);
perfect_foresight_solver;
verbatim;
fprintf('CHECK CASE 1: x in period 2, set to self.g, where a later stanza sets g to 0.7: %.4f\n', oo_.exo_simul(3, 1));
end;
@#elseif CASE == 2
shock_paths(learnt_in=2);
var x; periods 5; values 0.5;
end;
shock_paths(learnt_in=4);
var x; periods 6; values learnt_in(3).x(-1);
end;
perfect_foresight_with_expectation_errors_setup(periods=10);
perfect_foresight_with_expectation_errors_solver;
verbatim;
fprintf('CHECK CASE 2: x in period 6, set to learnt_in(3).x(-1), where no block has learnt_in=3: %.4f (the block with learnt_in=2 sets x to 0.5 in period 5)\n', oo_.exo_simul(7, 1));
end;
@#else
perfect_foresight_controlled_paths;
exogenize y; periods 2; values 1.5; endogenize x;
end;
perfect_foresight_setup(periods=10);
perfect_foresight_solver(stack_solve_algo=8);
verbatim;
fprintf('CHECK CASE 3: controlled path with stack_solve_algo = 8: status %d, y in period 2: %.4f\n', oo_.deterministic_simulation.status, oo_.endo_simul(1, 3));
end;
@#endif
