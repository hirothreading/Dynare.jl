// A model whose unit root belongs to the forward-looking variable (make_fixtures_leftovers.m, part codes): counted as
// unstable (lik_init = 1, qz_criterium = 1 - 1e-6) it satisfies the Blanchard-Kahn and rank conditions.
var c ylev;
varexo e;
parameters rho;
rho = 0.8;
model;
    c = c(+1) + ylev;
    ylev = rho*ylev(-1) + 0.005*e;
end;
steady_state_model;
    c = 0;
    ylev = 0;
end;
shocks;
    var e = 1;
end;
varobs ylev;
estimated_params;
    rho,,,,BETA_PDF,0.8,0.1;
end;
