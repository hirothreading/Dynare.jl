% Writes nkm_point.mat, the mode file of the cases nkm_mode*: not a mode, but the calibration of the parameters with the Hessian of a correlated normal distribution around it,
% whose standard deviations are some of those of the priors (an input of both programs, no expected value). Run once through run_matlab.sh make_point.
parameter_names = {'varphip'; 'phipi'; 'phiy'; 'h'; 'rhos'; 'rhoi'; 'sigz'; 'sigs'; 'sigi'};
xparam1 = [100; 1.3; 0.4; 0.75; 0.8; 0.7; 0.005; 0.005; 0.002];
s = [20; 0.3; 0.15; 0.08; 0.08; 0.1; 0.001; 0.001; 0.0005];
R = 0.3*ones(9) + 0.7*eye(9); R(2, 3) = -0.4; R(3, 2) = -0.4;
hh = inv(diag(s)*R*diag(s)); hh = (hh + hh')/2; %#ok<MINV>
save(fullfile(getenv('OUT_DIR'), 'nkm_point.mat'), 'xparam1', 'hh', 'parameter_names');
disp('make_point: done')
