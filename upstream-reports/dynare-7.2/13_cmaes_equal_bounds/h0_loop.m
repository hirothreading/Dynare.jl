% The loop of dynare_minimize_objective.m (case 9, lines 473-477) on these bounds, with a limit on its steps
bounds = [1.1 3; 0.5 0.5];
H0 = (bounds(:,2)-bounds(:,1))*0.2;
H0(~isfinite(H0)) = 0.01;
steps = 0;
while max(H0)/min(H0)>1e6 && steps < 1e6
    H0(H0==max(H0))=0.9*H0(H0==max(H0));
    steps = steps+1;
end
fprintf('CHECK after %d steps: H0 = [%g %g], max(H0)/min(H0) = %g\n', steps, H0(1), H0(2), max(H0)/min(H0));
