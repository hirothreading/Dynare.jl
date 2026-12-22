function exp_semantics_sparse()
S = sparse([1 2], [1 2], [1+1i, 2]); T = S(:, 2); fprintf('sparse: isreal(S(:,2)) %d\n', isreal(T));
S2 = sparse([1 2], [1 2], [0*(-0.5)^0.5, 2]); fprintf('sparse built from 0*complex: isreal %d\n', isreal(S2));
v = [0*(-0.5)^0.5; 2; (-0.5)^0.5]; S3 = sparse([1 2 3], [1 2 3], v); fprintf('sparse with one complex: isreal %d; S3(1:2,1:2) isreal %d\n', isreal(S3), isreal(S3(1:2,1:2)));
end
