function C = inverse_form(H, X, tol_rank)
% X*inv(H)*X' for the positive semi-definite information matrix H, as identification.analysis computes it. Where H (normalized by its diagonal) is singular within the rounding
% errors (or tol_rank, if it is a number), the diagonal matrix of the variances only (the off-diagonal elements are not used), infinite for a row that depends on a direction of the null space; the stock
% file divides by the singular matrix then. A named correction of recorded_identification.m; no expected value is typed in.
d = sqrt(diag(H));
[V, D] = eig(full((H + H')/2)./(d*d'), 'vector');
tol = numel(d)*eps(max(D));
if isnumeric(tol_rank), tol = max(tol, tol_rank); end
null = D <= tol;
if ~any(null) || isempty(d)
    C = X*(H\X');
    return
end
Y = full(X)./d';
v = sum((Y*V(:, ~null)).^2./D(~null)', 2);
v(sum((Y*V(:, null)).^2, 2) > eps*sum(Y.^2, 2)) = Inf;
C = diag(v);
end
