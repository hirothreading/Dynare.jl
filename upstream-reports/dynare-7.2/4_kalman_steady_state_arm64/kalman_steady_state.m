function P = kalman_steady_state(A, QQ, B, H)
% Stand-in for the mex file, for a check only: iterates the Riccati equation to its fixed point.
% Same arguments: A = T', QQ = R*Q*R', B = Z', H the variance of the measurement errors (default 0).
if nargin < 4, H = zeros(size(B, 2)); end
P = QQ;
for it = 1:100000
    Pn = A'*P*A - A'*P*B/(B'*P*B + H)*B'*P*A + QQ;
    Pn = (Pn + Pn')/2;
    if max(abs(Pn(:) - P(:))) < 1e-15*max(1, max(abs(P(:)))), P = Pn; return, end
    P = Pn;
end
error('kalman_steady_state: no convergence')
end
