function eta = calib(R, N, K, Pfa, Strans, M)
% CALIB  Monte-Carlo thresholds [AMF Kelly Rao] at the requested Pfa.
%   Strans (optional): function handle applied to S (e.g. @(S) S + K*lam*eye(N)).
%   M (optional): number of H0 trials, default 200/Pfa (rel. sd of Pfa ~ 7%).
if nargin < 5 || isempty(Strans), Strans = @(S) S; end
if nargin < 6 || isempty(M), M = ceil(200/Pfa); end
p = steer(N, 0);  chunk = 2e4;  T = zeros(M, 3);
for s = 1:chunk:M
    m = min(chunk, M-s+1);
    [x, X] = gen_data(R, K, m, 0, p);
    S = Strans(pagemtimes(X, 'none', X, 'ctranspose'));
    T(s:s+m-1, :) = detect(x, S, p);
end
Ts = sort(T, 1);
eta = Ts(ceil((1-Pfa)*M), :);
end
