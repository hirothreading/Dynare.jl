// A linear model with a controlled path that no solution can give: the shock x, left free in exchange, has no effect on the variable a.
var y a;
varexo e x;
model(linear);
y = 0.5*y(-1) + 0.2*y(+1) + x;
a = 0.9*a(-1) + e;
end;
perfect_foresight_controlled_paths;
exogenize a; periods 3; values 0.5; endogenize x;
end;
perfect_foresight_setup(periods=20);
perfect_foresight_solver;
verbatim;
s = oo_.deterministic_simulation;
fprintf('CHECK status = %d, largest residual reported = %.3g\n', s.status, s.error);
fprintf('CHECK a in periods 1 to 5: %.4f %.4f %.4f %.4f %.4f; e is zero in all periods: %d\n', oo_.endo_simul(2, 2:6), all(oo_.exo_simul(:, 1) == 0));
end;
