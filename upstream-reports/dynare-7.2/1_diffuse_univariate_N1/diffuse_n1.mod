// State_uncertainty of the univariate diffuse smoother (kalman_algo = 4) against the exact variances.
// y is stationary, z has a unit root. z is first observed in period 3: periods 1 to 3 are diffuse,
// and Finf = 0 for every observation of y in them.
var y z;
varexo e w;
parameters rho;
rho = 0.6;
model(linear);
y = rho*y(-1) + e;
z = z(-1) + 0.5*y + w;
end;
steady_state_model;
y = 0;
z = 0;
end;
shocks;
var e; stderr 1;
var w; stderr 1;
end;
varobs y z;

Yobs = [1 -0.5 0.8 NaN 1.2 0.4; NaN NaN 3 2.5 NaN 4];     % rows y, z; columns periods
fid = fopen('diffuse_data.csv', 'w');
fprintf(fid, 'y,z\n'); fprintf(fid, '%g,%g\n', Yobs);
fclose(fid);
stoch_simul(order=1, irf=0, nograph);
calib_smoother(datafile='diffuse_data.csv', diffuse_filter, kalman_algo=4, smoothed_state_uncertainty);

verbatim;
% Independent check, without any recursion: all states are linear in the Gaussian vector
% u = (y_0, e_1..e_n, w_1..w_n) and in z_0, which has a flat prior: states = C*u + D*z_0.
n = size(Yobs, 2); r = 0.6; m = 2*n + 1;
V = blkdiag(1/(1 - r^2), eye(2*n));
C = zeros(2*n, m); cy = [1 zeros(1, 2*n)]; cz = zeros(1, m);
for t = 1:n
    cy = r*cy; cy(1 + t) = 1;               % y_t as a combination of u
    cz = cz + 0.5*cy; cz(1 + n + t) = 1;    % z_t - z_0 as a combination of u
    C([t, n + t], :) = [cy; cz];
end
D = [zeros(n, 1); ones(n, 1)]; o = [Yobs(1, :)'; Yobs(2, :)'];
k = ~isnan(o);                              % the observed elements
S = C(k, :)*V*C(k, :)';
G = C*V*C(k, :)'/S;
Vz0 = 1/(D(k)'*(S\D(k)));                   % variance and mean of z_0 given the data
b = Vz0*(D(k)'*(S\o(k)));
xs = G*(o(k) - D(k)*b) + D*b;               % exact conditional mean and variance of the states
Vs = C*V*C' - G*C(k, :)*V*C' + (D - G*D(k))*Vz0*(D - G*D(k))';
U = oo_.Smoother.State_uncertainty;
fprintf("CHECK kalman_algo = %d\n", options_.kalman_algo);
fprintf("CHECK        var(y_t | sample)     var(z_t | sample)     cov(y_t,z_t | sample)\n");
fprintf("CHECK   t    Dynare     exact      Dynare     exact      Dynare     exact\n");
for t = 1:n
    fprintf("CHECK %3d %9.4f %9.4f   %9.4f %9.4f   %9.4f %9.4f\n", t, round([U(1,1,t), Vs(t,t), U(2,2,t), Vs(n+t,n+t), U(1,2,t), Vs(t,n+t)], 10) + 0);
end
gap = 0;
for t = 1:n, gap = max(gap, max(max(abs(U(:,:,t) - Vs([t n+t],[t n+t]))))); end
fprintf("CHECK largest gap: State_uncertainty %.1e, smoothed variables %.1e\n", gap, max(abs([oo_.SmoothedVariables.y; oo_.SmoothedVariables.z] - xs)));
end;
