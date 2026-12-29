// The JSON of the preprocessor for the leads and lags of prev.x(k) and learnt_in(p).x(k) in a shock_paths block.
var y;
varexo x;
model;
y = 0.5*y(-1) + 0.2*y(+1) + x;
end;
initval;
y = 0; x = 0;
end;
steady;
shock_paths(learnt_in=1);
var x; periods 1:4; values 0.1;
end;
shock_paths(learnt_in=2);
var x; periods 3, 4, 5; values prev.x(-1) + 0.01, learnt_in(1).x(+2)*2, self.x(-1);
end;
perfect_foresight_with_expectation_errors_setup(periods=10);
perfect_foresight_with_expectation_errors_solver;
