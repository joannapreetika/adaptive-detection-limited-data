function [x, X] = gen_data(R, K, M, alpha, p)
% GEN_DATA  M vectorised trials.
%   x : N x M      test-cell vectors, x = alpha*p + n,  n ~ CN(0,R)
%   X : N x K x M  target-free training snapshots ~ CN(0,R)
%   alpha: scalar or 1 x M complex amplitude (0 for H0).
N = size(R,1);
L = chol(R, 'lower');
x = L*((randn(N,M) + 1j*randn(N,M))/sqrt(2)) + p.*reshape(alpha,1,[]);
Z = (randn(N,K*M) + 1j*randn(N,K*M))/sqrt(2);
X = reshape(L*Z, N, K, M);
end
