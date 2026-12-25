// The multivariate diffuse smoother (kalman_algo = 3) against the exact conditional means and variances.
// y is stationary and observed with an error, z has a unit root, x is the lag of z. Nothing is observed
// in period 1, only y in periods 2 and 3 (Finf = 0), only z in period 4: periods 1 to 4 are diffuse.
var y z x;
varexo e w;
parameters rho;
rho = 0.6;
model(linear);
y = rho*y(-1) + e;
z = z(-1) + 0.5*y + w;
x = z(-1);
end;
steady_state_model;
y = 0;
z = 0;
x = 0;
end;
shocks;
var e; stderr 1;
var w; stderr 1;
var y; stderr 0.5;          // measurement error
end;
varobs y z;

Yobs = [NaN 1 -0.5 NaN 0.8 1.2 NaN 0.4; NaN NaN NaN 3 2.5 NaN 4 3.6];     % rows y, z; columns periods
fid = fopen('diffuse_data.csv', 'w');
fprintf(fid, 'y,z\n'); fprintf(fid, '%g,%g\n', Yobs);
fclose(fid);
stoch_simul(order=1, irf=0, nograph);
calib_smoother(datafile='diffuse_data.csv', diffuse_filter, kalman_algo=3, smoothed_state_uncertainty);

verbatim;
% Independent check, without any recursion: all states are linear in the Gaussian vector
% u = (y_0, e_1..e_n, w_1..w_n) and in z_0, which has a flat prior: states = C*u + D*z_0,
% in the order y_1..y_n, z_1..z_n, x_1..x_n.
n = size(Yobs, 2); r = 0.6; m = 2*n + 1;
V = blkdiag(1/(1 - r^2), eye(2*n));
C = zeros(3*n, m); cy = [1 zeros(1, 2*n)]; cz = zeros(1, m);
for t = 1:n
    C(2*n + t, :) = cz;                     % x_t - z_0 = z_{t-1} - z_0
    cy = r*cy; cy(1 + t) = 1;               % y_t as a combination of u
    cz = cz + 0.5*cy; cz(1 + n + t) = 1;    % z_t - z_0
    C([t, n + t], :) = [cy; cz];
end
D = [zeros(n, 1); ones(2*n, 1)];
o = [Yobs(1, :)'; Yobs(2, :)'; NaN(n, 1)];  % the observations
H = diag([0.25*ones(n, 1); zeros(2*n, 1)]); % the variances of their errors
xu = NaN(3*n, 1);
for t = 1:n                                 % information up to t; the last pass is the whole sample
    k = ~isnan(o) & repmat((1:n)' <= t, 3, 1);
    S = C(k, :)*V*C(k, :)' + H(k, k);
    G = C*V*C(k, :)'/S;
    Vz0 = pinv(D(k)'*(S\D(k)));             % 0 while z has not been observed: only y is used then
    b = Vz0*(D(k)'*(S\o(k)));
    xs = G*(o(k) - D(k)*b) + D*b;
    Vs = C*V*C' - G*C(k, :)*V*C' + (D - G*D(k))*Vz0*(D - G*D(k))';
    xu(t) = xs(t);
    if any(k(n+1:end)), xu([n + t, 2*n + t]) = xs([n + t, 2*n + t]); end
end
xs = reshape(xs, n, 3); xu = reshape(xu, n, 3); vs = reshape(diag(Vs), n, 3);
names = {'y', 'z', 'x'}; sm = zeros(n, 3); up = zeros(n, 3); vd = zeros(n, 3);
for i = 1:3
    sm(:, i) = oo_.SmoothedVariables.(names{i});
    up(:, i) = oo_.UpdatedVariables.(names{i});
    vd(:, i) = squeeze(oo_.Smoother.State_uncertainty(i, i, :));
end
objects = {'smoothed', sm, xs; 'updated', up, xu; 'variance of smoothed', vd, vs};
fprintf('CHECK kalman_algo = %d\n', options_.kalman_algo);
for j = 1:3
    fprintf('CHECK %s\n', objects{j, 1});
    fprintf('CHECK   t  y: Dynare     exact  z: Dynare     exact  x: Dynare     exact\n');
    A = [objects{j, 2}(:, 1), objects{j, 3}(:, 1), objects{j, 2}(:, 2), objects{j, 3}(:, 2), objects{j, 2}(:, 3), objects{j, 3}(:, 3)];
    fprintf('CHECK %3d  %9.4f %9.4f  %9.4f %9.4f  %9.4f %9.4f\n', [1:n; round(A', 10) + 0]);
end
fprintf('CHECK largest gap: smoothed %.1e, updated %.1e, variances %.1e\n', max(abs(sm(:) - xs(:))), max(abs(up(:) - xu(:))), max(abs(vd(:) - vs(:))));
end;
