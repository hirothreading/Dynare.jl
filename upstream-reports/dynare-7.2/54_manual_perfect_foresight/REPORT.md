# Manual, perfect foresight: `shock_paths` and `perfect_foresight_controlled_paths` accept more than the manual says

## Summary
1. `self.VARIABLE` in `shock_paths`: the manual says that it can refer to the variable being defined (in a previous period) or to "a variable defined in a previous stanza". A reference to a *later* stanza is accepted without a message and gives the value from before the block.
2. `learnt_in(P).VARIABLE`: the manual says that it refers to the block with that `learnt_in`. If there is none it gives the information that agents have in period `P`, without a message.
3. `perfect_foresight_controlled_paths`: the manual lists `stack_solve_algo` 0, 1, 2, 3, 6 and 7. The code accepts 8, 9 and 10 too. The manual doesn't say that the block is refused with `lmmcp` and for purely backward, purely forward and static models.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare manual_shock_paths -DCASE=1` (to 3):

```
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
```

Output (the prefix `CHECK` of each line is left out):

```
== manual_shock_paths -DCASE=1
CASE 1: x in period 2, set to self.g, where a later stanza sets g to 0.7: 0.2000
== manual_shock_paths -DCASE=2
CASE 2: x in period 6, set to learnt_in(3).x(-1), where no block has learnt_in=3: 0.5000 (the block with learnt_in=2 sets x to 0.5 in period 5)
== manual_shock_paths -DCASE=3
CASE 3: controlled path with stack_solve_algo = 8: status 1, y in period 2: 1.5000
```

## Analysis
The first two follow from the way the block is evaluated: the preprocessor writes one function per block, which fills an array of the paths in the order of the stanzas; the array starts from the paths of the period before. Third: `matlab/perfect-foresight-models/perfect_foresight_solver_core.m`, lines 107-121.

## Suggested fix
A sentence in the manual for each. For the first, an error of the preprocessor would be safer: a reference to a later stanza is probably a mistake of the user.
