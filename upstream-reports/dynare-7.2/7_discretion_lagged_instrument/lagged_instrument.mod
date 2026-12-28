// One equation, two instruments (r and s); only s, the second one, appears with a lag.
// -DIDLE=1 adds an unrelated equation, which changes nothing in the problem.
@#ifndef IDLE
@#define IDLE=0
@#endif
var r x s
@#if IDLE
    v
@#endif
;
varexo ex;
model(linear);
x = 0.5*x(+1) + 0.4*x(-1) - 0.7*r - 0.3*s - 0.35*s(-1) + ex;
@#if IDLE
v = 0.5*v(-1) + 0.1*ex;
@#endif
end;
shocks;
var ex; stderr 1;
end;
planner_objective x^2 + 0.2*r^2 + 0.5*s^2;
discretionary_policy(instruments=(r, s), irf=0, planner_discount=0.98, discretionary_tol=1e-12, nograph, noprint);

verbatim;
states = M_.endo_names(oo_.dr.order_var(M_.nstatic+(1:M_.nspred)));
states = states(~strcmp(states, 'v'));
for name = {'r', 's', 'x'}
    i = oo_.dr.inv_order_var(strcmp(name{1}, M_.endo_names));
    for k = 1:numel(states)
        j = find(strcmp(states{k}, M_.endo_names(oo_.dr.order_var(M_.nstatic+(1:M_.nspred)))));
        fprintf('CHECK %s on %s(-1): %10.6f\n', name{1}, states{k}, oo_.dr.ghx(i, j));
    end
    fprintf('CHECK %s on ex   : %10.6f\n', name{1}, oo_.dr.ghu(i, 1));
end
end;
