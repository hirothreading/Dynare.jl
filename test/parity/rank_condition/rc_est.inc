// estimation of rc_toy.mod from a point where the rank condition fails
varobs y z;
estimated_params;
b, 0.5, -2, 2, uniform_pdf, , , -2, 2;
rho, 1.1, 0, 2, uniform_pdf, , , 0, 2;
end;
estimation(datafile = 'rc_data.csv', mode_compute = 0, mh_replic = 0, nograph);
