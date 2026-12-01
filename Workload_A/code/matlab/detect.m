function T = detect(x, S, p)
% DETECT  [AMF, Kelly, Rao] for every trial.  x: N x M, S: N x N x M (or N x N), p: N x 1
%   S is the UNNORMALISED training scatter X*X' (or any transform of it, e.g. S + lambda*I).
%   tA   = |p' S^-1 x|^2 / (p' S^-1 p),   beta = x' S^-1 x
%   AMF  = tA,  Kelly = tA/(1+beta),  Rao = tA/((1+beta)(1+beta-tA))
[N, M] = size(x);
if size(S,3) == 1
    sol = S \ [p, x];                       % N x (1+M)
    Sip = repmat(sol(:,1), 1, M);  Six = sol(:,2:end);
else
    rhs = cat(2, repmat(p,1,1,M), reshape(x,N,1,M));   % N x 2 x M
    sol = pagemldivide(S, rhs);             % R2022a+; else loop over m with S(:,:,m)\rhs(:,:,m)
    Sip = reshape(sol(:,1,:), N, M);  Six = reshape(sol(:,2,:), N, M);
end
pSp  = real(p'*Sip);
pSx  = p'*Six;
beta = real(sum(conj(x).*Six, 1));
tA   = abs(pSx).^2 ./ pSp;
T = [tA; tA./(1+beta); tA./((1+beta).*(1+beta-tA))].';   % M x 3
end
