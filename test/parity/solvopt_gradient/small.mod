// The small linear model of ../mom_analytic/make_behaviour.m (its variation 'solvopt_analytic'), two estimated parameters. small_data.csv: ../mom_analytic/behaviour_data.csv
var y c x; varexo e u v; parameters rho a;
rho = 0.9; a = 0.5;
model(linear); y = rho*y(-1)+e; c = a*y+0.3*c(-1)+u+v+a+rho; x = 0.2*y; end;
shocks; var e = 1; var u; stderr 0.3; var v; stderr 0.2; end;
varobs y c;
steady_state_model; y = 0; x = 0; c = (a+rho)/(1-0.3); end;
estimated_params; rho, 0.8, -0.95, 0.99; stderr e, 0.8, 0, 10; end;
matched_moments; y*y; c*c; y*c(-1); c; end;
method_of_moments(mom_method = GMM, datafile = 'small_data.csv', mode_compute = 4, weighting_matrix = ['IDENTITY_MATRIX'], analytic_jacobian, analytic_standard_errors, nograph);
