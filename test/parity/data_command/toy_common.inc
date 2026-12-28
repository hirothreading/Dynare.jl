// An AR(1) of the output growth of ../occbin_nkm/nkm_data.csv, for the option and error cases of the data command
// (cases.txt; see README.md).
var yg;
varexo e;
parameters rho;
rho = 0.5;
model;
yg = 1 - rho + rho*yg(-1) + e;
end;
steady_state_model;
yg = 1;
end;
shocks;
var e; stderr 0.01;
end;
varobs yg;
estimated_params;
rho, beta_pdf, 0.5, 0.1;
end;
